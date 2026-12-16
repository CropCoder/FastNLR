//! DNA → GFF3 → 结果对比的联合流水线编排。
//!
//! GFF3 扫描失败时保留已完成的 DNA 结果并回退为 DNA-only 成功；写盘失败、
//! 比较失败和用户取消保持为显式错误。
//! Author: Jiwen Zhao (https://github.com/CropCoder)

use std::fmt;
use std::io;
use std::path::PathBuf;
use std::time::{Duration, Instant};

use serde::Serialize;

use crate::{
    annotation_meta, compare_dna_and_gff3, install_signal_handler, run_annotation_tracked,
    run_tracked, signal_epoch, signal_interrupted, write_annotation_outputs,
    write_comparison_outputs, write_genome_outputs, AnnotationConfig, AnnotationResult,
    ComparisonOutput, RunConfig, RunControl, RunResult,
};

/// 联合运行的阶段，供 CLI 进度条和桌面端状态展示共用。
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub enum CombinedPhase {
    GenomeScanning,
    GenomeWriting,
    AnnotationParsing,
    AnnotationScanning,
    AnnotationWriting,
    Comparing,
    Completed,
}

/// 联合运行进度事件。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CombinedProgress {
    pub phase: CombinedPhase,
    pub current: u64,
    pub total: u64,
}

/// 联合运行配置。
#[derive(Debug, Clone)]
pub struct CombinedConfig {
    pub genome: RunConfig,
    pub annotation: AnnotationConfig,
    pub output_dir: PathBuf,
    pub prefix: String,
    pub flank: u64,
}

/// 联合运行成功结果；GFF3 回退时 `annotation`/`comparison` 为空。
#[derive(Debug)]
pub struct CombinedRunOutcome {
    pub genome: RunResult,
    pub genome_written: Vec<PathBuf>,
    pub genome_elapsed: Duration,
    pub annotation: Option<AnnotationResult>,
    pub annotation_written: Vec<PathBuf>,
    pub annotation_elapsed: Option<Duration>,
    pub comparison: Option<ComparisonOutput>,
    pub comparison_written: Vec<PathBuf>,
    pub comparison_elapsed: Option<Duration>,
    pub gff_failure: Option<String>,
    pub total_elapsed: Duration,
}

impl CombinedRunOutcome {
    pub fn gff_fallback(&self) -> bool {
        self.gff_failure.is_some()
    }

    pub fn written_outputs(&self) -> Vec<PathBuf> {
        let mut paths = self.genome_written.clone();
        paths.extend(self.annotation_written.iter().cloned());
        paths.extend(self.comparison_written.iter().cloned());
        paths
    }
}

/// 联合运行的硬错误；GFF3 解析/扫描失败不在此枚举中，而是回退结果中的警告。
#[derive(Debug)]
pub enum CombinedRunError {
    Preflight(io::Error),
    GenomeScan(io::Error),
    GenomeWrite(io::Error),
    AnnotationWrite(io::Error),
    Comparison(io::Error),
    Canceled,
}

impl CombinedRunError {
    pub fn is_canceled(&self) -> bool {
        matches!(self, CombinedRunError::Canceled)
    }
}

impl fmt::Display for CombinedRunError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            CombinedRunError::Preflight(error) => {
                write!(f, "combined run preflight failed: {error}")
            }
            CombinedRunError::GenomeScan(error) => write!(f, "DNA stage failed: {error}"),
            CombinedRunError::GenomeWrite(error) => {
                write!(f, "DNA output write failed: {error}")
            }
            CombinedRunError::AnnotationWrite(error) => {
                write!(f, "GFF3 output write failed: {error}")
            }
            CombinedRunError::Comparison(error) => write!(f, "comparison stage failed: {error}"),
            CombinedRunError::Canceled => write!(f, "combined run canceled"),
        }
    }
}

impl std::error::Error for CombinedRunError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            CombinedRunError::Preflight(error)
            | CombinedRunError::GenomeScan(error)
            | CombinedRunError::GenomeWrite(error)
            | CombinedRunError::AnnotationWrite(error)
            | CombinedRunError::Comparison(error) => Some(error),
            CombinedRunError::Canceled => None,
        }
    }
}

/// 顺序执行 DNA、GFF3 和 Rule V2 对比。
pub fn run_combined_tracked(
    config: &CombinedConfig,
    mut on_progress: impl FnMut(CombinedProgress) -> RunControl,
) -> Result<CombinedRunOutcome, CombinedRunError> {
    config
        .genome
        .validate()
        .map_err(CombinedRunError::Preflight)?;
    config
        .annotation
        .validate()
        .map_err(CombinedRunError::Preflight)?;
    install_signal_handler();
    let total_started = Instant::now();

    // 1. DNA 扫描与组装。
    let genome_started = Instant::now();
    if matches!(
        on_progress(CombinedProgress {
            phase: CombinedPhase::GenomeScanning,
            current: 0,
            total: 0,
        }),
        RunControl::Break
    ) {
        return Err(CombinedRunError::Canceled);
    }
    let genome_epoch = signal_epoch();
    let mut genome_canceled = false;
    let mut genome = run_tracked(&config.genome, |progress| {
        let control = on_progress(CombinedProgress {
            phase: CombinedPhase::GenomeScanning,
            current: progress.scanned_fragments,
            total: progress.estimated_total,
        });
        if matches!(control, RunControl::Break) {
            genome_canceled = true;
        }
        control
    })
    .map_err(CombinedRunError::GenomeScan)?;
    if genome_canceled || signal_interrupted(genome_epoch) {
        return Err(CombinedRunError::Canceled);
    }

    // 2. 立即写出 DNA 结果，使后续 GFF3 回退时仍保留完整 DNA 输出。
    if matches!(
        on_progress(CombinedProgress {
            phase: CombinedPhase::GenomeWriting,
            current: 0,
            total: 0,
        }),
        RunControl::Break
    ) {
        return Err(CombinedRunError::Canceled);
    }
    let genome_written = write_genome_outputs(
        &config.genome.input_fasta,
        &config.output_dir,
        &config.prefix,
        config.flank,
        &mut genome,
        config.genome.locus_filter.as_ref(),
    )
    .map_err(CombinedRunError::GenomeWrite)?;
    let genome_elapsed = genome_started.elapsed();

    // 3. GFF3 解析、CDS 提取、翻译与 HMM 分类。
    let annotation_started = Instant::now();
    if matches!(
        on_progress(CombinedProgress {
            phase: CombinedPhase::AnnotationParsing,
            current: 0,
            total: 0,
        }),
        RunControl::Break
    ) {
        return Err(CombinedRunError::Canceled);
    }
    let annotation_epoch = signal_epoch();
    let mut annotation_canceled = false;
    let mut scanning_started = false;
    let annotation = match run_annotation_tracked(&config.annotation, |progress| {
        let control = on_progress(CombinedProgress {
            phase: CombinedPhase::AnnotationScanning,
            current: progress.scanned_fragments,
            total: progress.estimated_total,
        });
        scanning_started = true;
        if matches!(control, RunControl::Break) {
            annotation_canceled = true;
        }
        control
    }) {
        Ok(result) => result,
        Err(error) => {
            tracing::warn!(
                "GFF3 stage failed after DNA completion; returning DNA-only results: {error}"
            );
            let total_elapsed = total_started.elapsed();
            let _ = on_progress(CombinedProgress {
                phase: CombinedPhase::Completed,
                current: 0,
                total: 0,
            });
            return Ok(CombinedRunOutcome {
                genome,
                genome_written,
                genome_elapsed,
                annotation: None,
                annotation_written: Vec::new(),
                annotation_elapsed: None,
                comparison: None,
                comparison_written: Vec::new(),
                comparison_elapsed: None,
                gff_failure: Some(error.to_string()),
                total_elapsed,
            });
        }
    };
    if annotation_canceled || signal_interrupted(annotation_epoch) {
        return Err(CombinedRunError::Canceled);
    }
    if !scanning_started {
        let _ = on_progress(CombinedProgress {
            phase: CombinedPhase::AnnotationScanning,
            current: 0,
            total: 0,
        });
    }

    // 4. 写出 GFF3 结果。
    if matches!(
        on_progress(CombinedProgress {
            phase: CombinedPhase::AnnotationWriting,
            current: 0,
            total: 0,
        }),
        RunControl::Break
    ) {
        return Err(CombinedRunError::Canceled);
    }
    let annotation_elapsed_duration = annotation_started.elapsed();
    let meta = annotation_meta(
        &config.annotation,
        annotation_elapsed_duration,
        annotation.model_labels.len(),
    );
    let annotation_written =
        write_annotation_outputs(&config.output_dir, &config.prefix, &annotation, &meta)
            .map_err(CombinedRunError::AnnotationWrite)?;

    // 5. 生成并写出 Rule V2 比较结果。
    let comparison_started = Instant::now();
    if matches!(
        on_progress(CombinedProgress {
            phase: CombinedPhase::Comparing,
            current: 0,
            total: 0,
        }),
        RunControl::Break
    ) {
        return Err(CombinedRunError::Canceled);
    }
    let comparison = compare_dna_and_gff3(&genome, &annotation);
    let comparison_written =
        write_comparison_outputs(&config.output_dir, &config.prefix, &comparison)
            .map_err(CombinedRunError::Comparison)?;
    let comparison_elapsed = comparison_started.elapsed();

    let _ = on_progress(CombinedProgress {
        phase: CombinedPhase::Completed,
        current: 0,
        total: 0,
    });
    Ok(CombinedRunOutcome {
        genome,
        genome_written,
        genome_elapsed,
        annotation: Some(annotation),
        annotation_written,
        annotation_elapsed: Some(annotation_elapsed_duration),
        comparison: Some(comparison),
        comparison_written,
        comparison_elapsed: Some(comparison_elapsed),
        gff_failure: None,
        total_elapsed: total_started.elapsed(),
    })
}

/// 无进度回调的联合运行入口。
pub fn run_combined(config: &CombinedConfig) -> Result<CombinedRunOutcome, CombinedRunError> {
    run_combined_tracked(config, |_| RunControl::Continue)
}

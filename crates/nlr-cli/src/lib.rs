//! nlr-cli — command-line orchestration: wires config/seq/scan/assemble/output into a full pipeline.
//!
//! Built-in mot.txt / store.txt are embedded via `include_str!` and used by default when the
//! user does not pass `-x` / `-y`; explicit user paths take precedence.

use std::collections::HashMap;
use std::io::{BufReader, Read, Write};
use std::path::PathBuf;
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Once;

use nlr_core::locus_filter::filter_loci;
use nlr_core::motif::Motif;
use nlr_core::motif_list::MotifList;
use nlr_core::signature_def::{AnnotatorSignatureDefinition, DomainCategory, FlexibleSeedConfig};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};

pub mod annotation;
pub mod combined;
pub mod comparison;

pub use annotation::{
    annotation_meta, run_annotation, run_annotation_tracked, write_annotation_outputs,
    AnnotationConfig, AnnotationDomain, AnnotationRecord, AnnotationResult, AnnotationRunMeta,
    GenomicPiece,
};
pub use combined::{
    run_combined, run_combined_tracked, CombinedConfig, CombinedPhase, CombinedProgress,
    CombinedRunError, CombinedRunOutcome,
};
pub use comparison::{
    compare_dna_and_gff3, compare_loci, comparison_loci_from_annotation, comparison_loci_from_dna,
    write_comparison_outputs, ComparisonArm, ComparisonCounts, ComparisonLocus, ComparisonLocusRow,
    ComparisonOutput, ComparisonPairRow, ComparisonSummary,
};
pub use nlr_core::locus_filter::LocusFilterConfig;

/// 柔性播种的默认 NB-ARC motif 门槛（`--flexible-seed` 未显式给值时生效）。
pub const DEFAULT_FLEXIBLE_SEED_MIN_NBARC: usize = 3;

static SIGNAL_EPOCH: AtomicU64 = AtomicU64::new(0);
static INSTALL_SIGNAL_HANDLER: Once = Once::new();

pub(crate) fn install_signal_handler() {
    INSTALL_SIGNAL_HANDLER.call_once(|| {
        let _ = ctrlc::set_handler(|| {
            SIGNAL_EPOCH.fetch_add(1, Ordering::SeqCst);
            tracing::warn!("interrupt signal received, stopping after the current batch");
        });
    });
}

pub(crate) fn signal_epoch() -> u64 {
    SIGNAL_EPOCH.load(Ordering::SeqCst)
}

pub(crate) fn signal_interrupted(start_epoch: u64) -> bool {
    signal_epoch() != start_epoch
}

/// TIR 识别预设：按双子叶 / 单子叶调整 TIR 阈值与位点过滤。
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum TirProfile {
    #[default]
    Dicot,
    Monocot,
}

impl TirProfile {
    pub fn parse(s: &str) -> std::io::Result<Self> {
        match s {
            "dicot" => Ok(TirProfile::Dicot),
            "monocot" => Ok(TirProfile::Monocot),
            _ => Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("invalid plant class: {s} (valid: monocot/dicot)"),
            )),
        }
    }

    pub fn as_str(self) -> &'static str {
        match self {
            TirProfile::Dicot => "dicot",
            TirProfile::Monocot => "monocot",
        }
    }

    /// TIR motif 专属显著性阈值。
    pub fn tir_accept_p(self) -> f64 {
        match self {
            TirProfile::Dicot => 1e-7,
            TirProfile::Monocot => 1e-6,
        }
    }

    /// TIR-only 位点过滤参数。
    pub fn locus_filter(self) -> LocusFilterConfig {
        LocusFilterConfig {
            min_tir_motifs: 2,
            min_tir_span: match self {
                TirProfile::Dicot => 150,
                TirProfile::Monocot => 100,
            },
            require_ploop: false,
            min_nbarc_motifs: 0,
            min_nbarc_span: 0,
            min_locus_span: 0,
        }
    }
}

const CHECKPOINT_FORMAT_VERSION: u32 = 2;

fn default_tir_profile() -> String {
    "dicot".to_string()
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
struct CheckpointManifest {
    format_version: u32,
    fastnlr_version: String,
    created_at: String,
    input_sha256: String,
    profile_sha256: String,
    motif_accept_p: f64,
    motif_prelim_p: f64,
    tir_accept_p: f64,
    #[serde(default = "default_tir_profile")]
    tir_profile: String,
    fragment_length: usize,
    overlap: usize,
    distance_within_motif_combination: u64,
    distance_for_elongating: u64,
    distance_between_motif_combinations: u64,
    relaxed_seed_min_nbarc: Option<usize>,
    flexible_seed_min_nbarc: Option<usize>,
    flexible_seed_require_ploop: bool,
    motif_categories: Vec<(u8, String)>,
    extra_seeds: Vec<Vec<u8>>,
    extra_signatures: Vec<Vec<u8>>,
    complete: bool,
}

impl CheckpointManifest {
    /// 比较影响扫描和组装结果的配置；首次运行时间只用于固定 GFF 元数据。
    fn compatibility_matches(&self, expected: &Self) -> bool {
        let mut actual = self.clone();
        let mut expected = expected.clone();
        actual.created_at.clear();
        expected.created_at.clear();
        // Completion is validated separately before compatibility is checked.
        actual.complete = true;
        expected.complete = true;
        actual == expected
    }
}

/// HMM 补充 N 端域时，位点窗口向上游外扩的碱基数（约 500 aa）。
///
/// CNL/RNL 的 N 端 CC 通常位于 P-loop 上游 100~500 aa；当 PWM 漏检 CC 时，位点起点就是
/// P-loop，必须向上游取足够窗口才能覆盖真实 N 端域。
const HMM_NTERM_UPSTREAM_NT: u64 = 1500;
/// 位点窗口向下游外扩的碱基数（覆盖 LRR 末端）。
const HMM_NTERM_DOWNSTREAM_NT: u64 = 300;

/// 用内置 HMM 为 DNA 模式的位点补充「PWM 未检出的 N 端结构域」。
///
/// 背景：DNA 模式的 N 端域完全依赖 PWM motif，而内置库对 CC 的覆盖有限（没有 RPW8 型 CC、
/// Rx_N 型 PWM 对发散序列不敏感）。实测 RefPlantNLR 中 276 个真值含 CC 的基因，PWM 只能
/// 命中 89.9%，而 PWM 与 profile HMM 的**并集**可达 97.8%。
///
/// 做法：对每个位点取 `[span.start - 1500, span.end + 300]` 窗口，六框翻译后跑内置 HMM，
/// 选 NB-ARC 命中 bitscore 最高的框，用与蛋白模式同一个 `classify()` 判定架构，取其 N 端域。
/// **只在 PWM 完全没有 CC/TIR 命中时**才写入，保证该改动只做加法、不改动已有判定
/// （金标准实测：DNA 架构一致率 90.48% → 95.74%，修好 21 例、零回退）。
///
/// 返回被补充的位点数。
///
/// 该函数是「一次性载入所有 contig」的便捷封装；主流程应改用逐 contig 的
/// [`annotate_hmm_nterm_contig`]，避免把整条基因组读入内存。
pub fn annotate_hmm_nterm(
    nlrs: &mut [nlr_core::motif_list::MotifList],
    contigs: &[nlr_seq::translate::BioSequence],
    def: &AnnotatorSignatureDefinition,
    library: &nlr_domain::HmmLibrary,
) -> usize {
    let mut scanner = library.core_scanner();
    let mut annotated = 0usize;
    for contig in contigs {
        annotated += annotate_hmm_nterm_contig(&mut scanner, nlrs, contig, def);
    }
    annotated
}

/// 对单个 contig 上的位点补充 HMM N 端结构域（主流程的流式入口）。
///
/// `scanner` 由调用方在线程内构造并复用，避免每读一条 contig 都重新解析 HMM。
pub fn annotate_hmm_nterm_contig(
    scanner: &mut nlr_domain::Scanner,
    nlrs: &mut [nlr_core::motif_list::MotifList],
    contig: &nlr_seq::translate::BioSequence,
    def: &AnnotatorSignatureDefinition,
) -> usize {
    let mut annotated = 0usize;
    for list in nlrs.iter_mut() {
        if list.sequence_name() != contig.identifier.as_str() {
            continue;
        }
        // PWM 已经给出 N 端域（CC/TIR）时不介入，避免动到既有判定。
        if list
            .motifs
            .iter()
            .any(|m| matches!(def.category(m.id), DomainCategory::Cc | DomainCategory::Tir))
        {
            continue;
        }
        let seq = contig.sequence.as_str();
        let (span_start, span_end) = list.span();
        let ws = span_start.saturating_sub(HMM_NTERM_UPSTREAM_NT) as usize;
        let we = ((span_end + HMM_NTERM_DOWNSTREAM_NT) as usize).min(seq.len());
        if ws >= we {
            continue;
        }

        let window = nlr_seq::translate::BioSequence::new("window", &seq[ws..we]);
        let window_len = window.len();
        // 优先选「NB-ARC 命中最强」的读码框；TIR-only 位点无 NB-ARC 时回退到
        // 「TIR 命中最强」的读码框，使 HMM 也能补救短/分化 TIR。
        let mut best: Option<(f32, u8, String, Option<DomainCategory>, String)> = None;
        for (frame_index, protein) in window.translate2protein().iter().enumerate() {
            let hits = scanner.scan_protein(&protein.identifier, &protein.sequence);
            let Some(anchor) = hits
                .iter()
                .filter(|hit| {
                    hit.passed
                        && matches!(hit.category, DomainCategory::Nbarc | DomainCategory::Tir)
                        && hmm_hit_overlaps_motifs(hit, ws, window_len, frame_index, &list.motifs)
                })
                .filter(|hit| hit.category == DomainCategory::Nbarc)
                .max_by(|a, b| {
                    a.bitscore
                        .total_cmp(&b.bitscore)
                        .then_with(|| b.model_acc.cmp(&a.model_acc))
                })
                .or_else(|| {
                    hits.iter()
                        .filter(|hit| {
                            hit.passed
                                && hit.category == DomainCategory::Tir
                                && hmm_hit_overlaps_motifs(
                                    hit,
                                    ws,
                                    window_len,
                                    frame_index,
                                    &list.motifs,
                                )
                        })
                        .max_by(|a, b| {
                            a.bitscore
                                .total_cmp(&b.bitscore)
                                .then_with(|| b.model_acc.cmp(&a.model_acc))
                        })
                })
            else {
                continue;
            };
            let arch = nlr_domain::classify(&hits);
            let nterm = match arch.nterm.as_str() {
                "CC" => Some(DomainCategory::Cc),
                "TIR" => Some(DomainCategory::Tir),
                _ => None,
            };
            let replace = best.as_ref().is_none_or(|(score, frame, model, _, _)| {
                anchor.bitscore > *score
                    || (anchor.bitscore == *score
                        && (frame_index < *frame as usize
                            || (frame_index == *frame as usize
                                && anchor.model_acc.as_str() < model.as_str())))
            });
            if replace {
                best = Some((
                    anchor.bitscore,
                    frame_index as u8,
                    anchor.model_acc.clone(),
                    nterm,
                    arch.family,
                ));
            }
        }

        if let Some((_, _, _, Some(category), family)) = best {
            list.set_hmm_nterm(category);
            list.set_hmm_family(family);
            annotated += 1;
        }
    }
    annotated
}

/// Whether an HMM domain in a translated window overlaps any motif of the
/// target locus after mapping back to genome coordinates.
fn hmm_hit_overlaps_motifs(
    hit: &nlr_domain::DomainHit,
    window_start: usize,
    window_len: usize,
    frame_index: usize,
    motifs: &[Motif],
) -> bool {
    let frame = (frame_index % 3) as u64;
    let window_start = window_start as u64;
    let window_len = window_len as u64;
    let hit_start = hit.start as u64;
    let hit_end = hit.end as u64;
    let (start, end) = if frame_index < 3 {
        (
            window_start + frame + (hit_start - 1) * 3,
            window_start + frame + hit_end * 3,
        )
    } else {
        (
            window_start + window_len - (frame + hit_end * 3),
            window_start + window_len - (frame + (hit_start - 1) * 3),
        )
    };

    motifs
        .iter()
        .any(|motif| motif.dna_parameters_set && start < motif.dna_end && motif.dna_start < end)
}

/// 位点收尾精修（幂等）：HMM N 端补充 → 高精度过滤 → 按 contig 重命名。
///
/// 这些步骤原本只存在于输出路径 [`write_genome_outputs`] 内部，导致只调用
/// `run`/`run_tracked` 的服务层/桌面端拿到的是未补 HMM、未过滤、未重命名的中间态位点。
/// 现抽为本函数并由 `run_tracked` 收尾统一调用；`write_genome_outputs` 亦调用本函数，
/// 借 [`RunResult::finalized`] 保证最多执行一次。
///
/// 返回被 HMM 补充的位点数（未执行时为 0）。
pub fn finalize_result(
    input_fasta: &std::path::Path,
    result: &mut RunResult,
    locus_filter: Option<&LocusFilterConfig>,
) -> std::io::Result<usize> {
    if result.finalized {
        return Ok(0);
    }

    // 1. 逐 contig 流式做 HMM N 端补充。必须先完成全部 contig 的注释，再执行高精度过滤，
    //    保证过滤基于最终域串，而不是未补全的 PWM 域串。
    let library = nlr_domain::HmmLibrary::from_embedded();
    let mut scanner = library.core_scanner();
    let mut annotated = 0usize;
    let mut reader = nlr_seq::fasta::FastaReader::from_file(input_fasta).map_err(|e| {
        std::io::Error::other(format!(
            "cannot open genome {} for loci/HMM output: {}",
            input_fasta.display(),
            e
        ))
    })?;
    while let Some(contig) = reader.read_entry()? {
        annotated +=
            annotate_hmm_nterm_contig(&mut scanner, &mut result.nlrs, &contig, &result.def);
    }
    tracing::info!(
        "HMM N-terminal domain annotation: {} / {} loci updated",
        annotated,
        result.nlrs.len()
    );

    // 2. 应用高精度过滤，再对保留位点重新命名（过滤后编号保持连续）。
    if let Some(cfg) = locus_filter {
        filter_loci(&mut result.nlrs, &result.def, cfg);
    }
    renumber_loci(&mut result.nlrs);

    result.finalized = true;
    Ok(annotated)
}

/// 解析柔性与精确播种的最终生效配置。
///
/// 柔性播种**默认开启**：精确种子组合与柔性条件取并集，因此只会新增种子、
/// 不会丢失任何原本能检出的位点（`--no-flexible-seed` 可回退到仅精确组合）。
///
/// - `explicit`：`--flexible-seed N` 显式给定的阈值；
/// - `disabled`：`--no-flexible-seed` 时关闭柔性播种；
/// - `require_ploop`：是否要求命中串含 P-loop（motif_1）。
pub fn resolve_flexible_seed(
    explicit: Option<usize>,
    disabled: bool,
    require_ploop: bool,
) -> Option<FlexibleSeedConfig> {
    if disabled {
        return None;
    }
    Some(FlexibleSeedConfig {
        min_nbarc: explicit.unwrap_or(DEFAULT_FLEXIBLE_SEED_MIN_NBARC),
        require_ploop,
    })
}

/// Derive the shared output prefix from a genome FASTA path.
///
/// The CLI and desktop use the same case-insensitive extension handling so the
/// same input cannot produce different output names across interfaces.
pub fn derive_genome_prefix(input: &std::path::Path) -> String {
    let path_text = input.to_string_lossy();
    let name = path_text
        .rsplit(['/', '\\'])
        .next()
        .filter(|name| !name.is_empty())
        .unwrap_or("genome");
    let lower = name.to_ascii_lowercase();
    let uncompressed = if lower.ends_with(".gz") {
        &name[..name.len() - 3]
    } else {
        name
    };
    let extension = std::path::Path::new(uncompressed)
        .extension()
        .and_then(|extension| extension.to_str())
        .map(str::to_ascii_lowercase);
    if extension
        .as_deref()
        .is_some_and(|extension| matches!(extension, "fa" | "fasta" | "fna" | "fas" | "ffn"))
    {
        std::path::Path::new(uncompressed)
            .file_stem()
            .and_then(|stem| stem.to_str())
            .unwrap_or("genome")
            .to_string()
    } else {
        uncompressed.to_string()
    }
}

/// Built-in mot.txt (PWM config), embedded at compile time for default distribution.
pub const EMBEDDED_MOT: &str = include_str!("../data/mot.txt");
/// Built-in store.txt (CDF config), embedded at compile time for default distribution.
pub const EMBEDDED_STORE: &str = include_str!("../data/store.txt");

/// Run configuration (derived from parsed CLI args).
#[derive(Debug, Clone)]
pub struct RunConfig {
    pub input_fasta: PathBuf,
    /// mot.txt path; `None` -> use built-in embedded mot.
    pub mot_file: Option<PathBuf>,
    /// store.txt path; `None` -> use built-in embedded store.
    pub store_file: Option<PathBuf>,
    /// Fragment length (default 20000).
    pub fragment_length: usize,
    /// Overlap (default 2000).
    pub overlap: usize,
    /// Thread count (default auto-detected).
    pub threads: usize,
    /// Fragments per thread batch (default 1000, controls batch size).
    pub seqs_per_thread: usize,
    /// Checkpoint directory (saved after scan; reused to skip scan on rerun).
    pub checkpoint_dir: Option<PathBuf>,
    /// Assembly parameters.
    pub assemble: nlr_assemble::AssembleParams,
    /// Final motif-accept threshold (default 1e-5; higher values improve recall for divergent NLRs).
    pub motif_accept_p: f64,
    /// Motif prefilter threshold (default 1e-4).
    pub motif_prelim_p: f64,
    /// TIR 专属显著性阈值（默认 1e-7）：TIR 类 motif 额外要求 p < 该值，且必须 <= motif_accept_p。
    pub tir_accept_p: f64,
    /// 单/双子叶 TIR 识别预设。未显式覆盖 `tir_accept_p` 时决定 TIR 阈值与位点过滤参数。
    pub tir_profile: TirProfile,
    /// Domain-category declarations for motif IDs outside the built-in tables (e.g. "21=CC"),
    /// used by external motif libraries.
    pub motif_categories: Vec<String>,
    /// Extra seed combinations declared by an external library (e.g. "21,4"); repeatable.
    pub extra_seeds: Vec<String>,
    /// Extra signatures declared by an external library (e.g. "21,4").
    pub extra_signatures: Vec<String>,
    /// Flexible seeding config (category + rank based); `None` keeps exact-match seeding.
    pub flexible_seed: Option<FlexibleSeedConfig>,
    /// High-precision locus filter config; `None` keeps every partial locus (legacy behavior).
    pub locus_filter: Option<LocusFilterConfig>,
}

impl RunConfig {
    pub fn validate(&self) -> std::io::Result<()> {
        let invalid =
            |message: String| std::io::Error::new(std::io::ErrorKind::InvalidInput, message);
        if self.fragment_length == 0 {
            return Err(invalid("fragment_length must be greater than 0".into()));
        }
        if self.overlap >= self.fragment_length {
            return Err(invalid(format!(
                "overlap ({}) must be smaller than fragment_length ({})",
                self.overlap, self.fragment_length
            )));
        }
        if self.threads == 0 {
            return Err(invalid("thread count must be greater than 0".into()));
        }
        if self.seqs_per_thread == 0 {
            return Err(invalid("batch size must be greater than 0".into()));
        }
        for (name, p) in [
            ("motif_accept_p", self.motif_accept_p),
            ("motif_prelim_p", self.motif_prelim_p),
        ] {
            if !p.is_finite() || p <= 0.0 || p > 1.0 {
                return Err(invalid(format!("{name} must be finite and within (0,1]")));
            }
        }
        if self.motif_prelim_p < self.motif_accept_p {
            return Err(invalid(format!(
                "motif_prelim_p ({}) must be >= motif_accept_p ({})",
                self.motif_prelim_p, self.motif_accept_p
            )));
        }
        if !self.tir_accept_p.is_finite() || self.tir_accept_p <= 0.0 || self.tir_accept_p > 1.0 {
            return Err(invalid(
                "tir_accept_p must be finite and within (0,1]".into(),
            ));
        }
        if self.tir_accept_p > self.motif_accept_p {
            return Err(invalid(format!(
                "tir_accept_p ({}) must be <= motif_accept_p ({}); the TIR threshold is an additional filter applied after motif acceptance",
                self.tir_accept_p, self.motif_accept_p
            )));
        }
        if let Some(cfg) = self.flexible_seed {
            if cfg.min_nbarc == 0 {
                return Err(invalid("flexible seed min_nbarc must be >= 1".into()));
            }
        }
        if matches!(self.assemble.relaxed_seed_min_nbarc, Some(0)) {
            return Err(invalid("relaxed seed min_nbarc must be >= 1".into()));
        }
        Ok(())
    }

    /// Parse motif id lists such as "21,4" or "21,4,6"
    /// (comma-separated combinations).
    fn parse_id_lists(list: &[String], label: &str) -> std::io::Result<Vec<Vec<u8>>> {
        let mut out = Vec::new();
        let mut seen = std::collections::HashSet::new();
        for item in list {
            for combo in item.split(';') {
                let combo = combo.trim();
                if combo.is_empty() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidInput,
                        format!("{label} rule must not be empty"),
                    ));
                }
                let mut ids = Vec::new();
                for part in combo.split(',') {
                    let id = part.trim().parse::<u8>().map_err(|_| {
                        std::io::Error::new(
                            std::io::ErrorKind::InvalidInput,
                            format!("invalid {label} motif id: {part}"),
                        )
                    })?;
                    if id == 0 {
                        return Err(std::io::Error::new(
                            std::io::ErrorKind::InvalidInput,
                            format!("{label} motif id must be >= 1"),
                        ));
                    }
                    ids.push(id);
                }
                if ids.len() < 2 {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidInput,
                        format!("{label} rule requires at least 2 motif ids: {combo}"),
                    ));
                }
                if !seen.insert(ids.clone()) {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidInput,
                        format!("duplicate {label} rule: {combo}"),
                    ));
                }
                out.push(ids);
            }
        }
        Ok(out)
    }

    /// Parse --motif-category "ID=CAT" entries (CAT in NBARC/LRR/TIR/CC/LINKER/NA).
    fn parse_motif_categories(
        list: &[String],
    ) -> std::io::Result<std::collections::HashMap<u8, DomainCategory>> {
        let mut m = std::collections::HashMap::new();
        for item in list {
            for kv in item.split(',') {
                let kv = kv.trim();
                if kv.is_empty() {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidInput,
                        "motif category entry must not be empty",
                    ));
                }
                if let Some((id, cat)) = kv.split_once('=') {
                    let id = id.trim().parse::<u8>().map_err(|_| {
                        std::io::Error::new(
                            std::io::ErrorKind::InvalidInput,
                            format!("invalid motif category id: {id}"),
                        )
                    })?;
                    if id == 0 {
                        return Err(std::io::Error::new(
                            std::io::ErrorKind::InvalidInput,
                            "motif category id must be >= 1",
                        ));
                    }
                    let cat = cat.trim().to_uppercase();
                    if !matches!(
                        cat.as_str(),
                        "NBARC" | "LRR" | "TIR" | "CC" | "LINKER" | "NA"
                    ) {
                        return Err(std::io::Error::new(
                            std::io::ErrorKind::InvalidInput,
                            format!("invalid motif category: {cat}"),
                        ));
                    }
                    if m.contains_key(&id) {
                        return Err(std::io::Error::new(
                            std::io::ErrorKind::InvalidInput,
                            format!("duplicate motif category for motif_{id}"),
                        ));
                    }
                    m.insert(id, DomainCategory::parse(&cat));
                } else {
                    return Err(std::io::Error::new(
                        std::io::ErrorKind::InvalidInput,
                        format!("invalid motif category entry: {kv}"),
                    ));
                }
            }
        }
        Ok(m)
    }

    pub fn new(
        input_fasta: PathBuf,
        mot_file: Option<PathBuf>,
        store_file: Option<PathBuf>,
    ) -> Self {
        RunConfig {
            input_fasta,
            mot_file,
            store_file,
            fragment_length: 20000,
            overlap: 2000,
            threads: std::thread::available_parallelism()
                .map(|n| n.get())
                .unwrap_or(1),
            seqs_per_thread: 1000,
            checkpoint_dir: None,
            assemble: nlr_assemble::AssembleParams::default(),
            motif_accept_p: 1e-5,
            motif_prelim_p: 1e-4,
            tir_accept_p: 1e-7,
            tir_profile: TirProfile::Dicot,
            motif_categories: Vec::new(),
            extra_seeds: Vec::new(),
            extra_signatures: Vec::new(),
            flexible_seed: None,
            locus_filter: Some(LocusFilterConfig::high_precision_default()),
        }
    }
}

fn sha256_file(path: &std::path::Path) -> std::io::Result<String> {
    let mut reader = BufReader::new(std::fs::File::open(path)?);
    let mut hasher = Sha256::new();
    let mut buffer = [0u8; 64 * 1024];
    loop {
        let n = reader.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        hasher.update(&buffer[..n]);
    }
    Ok(format!("{:x}", hasher.finalize()))
}

fn build_checkpoint_manifest(
    config: &RunConfig,
    mot_text: &str,
    store_text: &str,
    categories: &HashMap<u8, DomainCategory>,
    seeds: &[Vec<u8>],
    signatures: &[Vec<u8>],
) -> std::io::Result<CheckpointManifest> {
    let mut profile_hasher = Sha256::new();
    profile_hasher.update(mot_text.as_bytes());
    profile_hasher.update([0]);
    profile_hasher.update(store_text.as_bytes());
    let mut motif_categories: Vec<(u8, String)> = categories
        .iter()
        .map(|(&id, &category)| (id, category.as_str().to_string()))
        .collect();
    motif_categories.sort_by_key(|(id, _)| *id);
    Ok(CheckpointManifest {
        format_version: CHECKPOINT_FORMAT_VERSION,
        fastnlr_version: env!("CARGO_PKG_VERSION").to_string(),
        created_at: chrono::Local::now().format("%Y-%m-%d %H:%M:%S").to_string(),
        input_sha256: sha256_file(&config.input_fasta)?,
        profile_sha256: format!("{:x}", profile_hasher.finalize()),
        motif_accept_p: config.motif_accept_p,
        motif_prelim_p: config.motif_prelim_p,
        tir_accept_p: config.tir_accept_p,
        tir_profile: config.tir_profile.as_str().to_string(),
        fragment_length: config.fragment_length,
        overlap: config.overlap,
        distance_within_motif_combination: config.assemble.distance_within_motif_combination,
        distance_for_elongating: config.assemble.distance_for_elongating,
        distance_between_motif_combinations: config.assemble.distance_between_motif_combinations,
        relaxed_seed_min_nbarc: config.assemble.relaxed_seed_min_nbarc,
        flexible_seed_min_nbarc: config.flexible_seed.map(|cfg| cfg.min_nbarc),
        flexible_seed_require_ploop: config.flexible_seed.is_some_and(|cfg| cfg.require_ploop),
        motif_categories,
        extra_seeds: seeds.to_vec(),
        extra_signatures: signatures.to_vec(),
        complete: false,
    })
}

/// Run result (for CLI output).
#[derive(Debug)]
pub struct RunResult {
    pub nlrs: Vec<MotifList>,
    /// All motifs grouped by DNA sequence id (for `-m` / `-c` output).
    pub motifs_by_seq: HashMap<String, Vec<Motif>>,
    pub def: AnnotatorSignatureDefinition,
    /// Checkpoint-fixed GFF timestamp; `None` uses the current local time.
    pub gff_date: Option<String>,
    /// 位点收尾精修是否已应用（HMM N 端补充 + 高精度过滤 + 重命名）。
    ///
    /// `run`/`run_tracked` 返回的 `nlrs` 已是最终结果（该位为 `true`）；
    /// `write_genome_outputs` 借此保证收尾幂等，不会重复执行。
    pub finalized: bool,
}

/// Core orchestration: input FASTA -> chop -> six-frame translation -> scan -> coord map -> assemble.
///
/// `progress` is an optional progress bar (incremented per batch).
pub fn run(config: &RunConfig) -> std::io::Result<RunResult> {
    run_with_progress(config, None)
}

/// 运行过程中的进度快照（供桌面端复用）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct RunProgress {
    /// DNA 模式为已完成片段数；GFF 模式为已完成基因数。
    pub scanned_fragments: u64,
    /// GFF 模式在解析注释后给出的准确基因数；DNA 模式为 0。
    pub estimated_total: u64,
}

/// 进度回调返回的控制信号。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RunControl {
    Continue,
    Break,
}

/// Core orchestration with a progress bar.
pub fn run_with_progress(
    config: &RunConfig,
    progress: Option<&indicatif::ProgressBar>,
) -> std::io::Result<RunResult> {
    run_tracked(config, |p| {
        if let Some(pb) = progress {
            if p.estimated_total > 0 && pb.length() != Some(p.estimated_total) {
                pb.set_length(p.estimated_total);
            }
            pb.set_position(p.scanned_fragments);
        }
        RunControl::Continue
    })
}

/// Core orchestration with a fine-grained progress/cancel callback.
///
/// 每处理完一个片段批次回调一次；返回 [`RunControl::Break`] 时在当前批次后停止扫描，
/// 并像 SIGINT 中断一样保留已完成的批次结果。
pub fn run_tracked(
    config: &RunConfig,
    mut on_progress: impl FnMut(RunProgress) -> RunControl,
) -> std::io::Result<RunResult> {
    config.validate()?;
    install_signal_handler();
    let start_epoch = signal_epoch();

    // 1. Load config (Arc-shared across threads). User paths take precedence over built-in.
    let (mot_text, store_text) = load_profile_text(&config.mot_file, &config.store_file)?;
    let def_cfg = nlr_config::MotifDefinition::load_from_str(&mot_text, &store_text)?;
    let motif_categories = RunConfig::parse_motif_categories(&config.motif_categories)?;
    let extra_seeds = RunConfig::parse_id_lists(&config.extra_seeds, "seed")?;
    let extra_signatures = RunConfig::parse_id_lists(&config.extra_signatures, "signature")?;
    for &id in motif_categories.keys() {
        if !def_cfg.has_motif(id) {
            return Err(std::io::Error::new(
                std::io::ErrorKind::InvalidInput,
                format!("motif category refers to unknown motif_{id}"),
            ));
        }
    }
    for (label, rules) in [("seed", &extra_seeds), ("signature", &extra_signatures)] {
        for rule in rules {
            if let Some(id) = rule.iter().find(|&&id| !def_cfg.has_motif(id)) {
                return Err(std::io::Error::new(
                    std::io::ErrorKind::InvalidInput,
                    format!("{label} rule refers to unknown motif_{id}"),
                ));
            }
        }
    }
    let checkpoint_manifest = if config.checkpoint_dir.is_some() {
        Some(build_checkpoint_manifest(
            config,
            &mot_text,
            &store_text,
            &motif_categories,
            &extra_seeds,
            &extra_signatures,
        )?)
    } else {
        None
    };
    let mut signature_def = AnnotatorSignatureDefinition::new()
        .with_extra_categories(motif_categories)
        .with_extra_rules(extra_seeds, extra_signatures);
    if let Some(cfg) = config.flexible_seed {
        signature_def = signature_def.with_flexible_seed(cfg);
    }
    let parser = nlr_scan::MotifParser::with_thresholds(
        def_cfg,
        config.motif_prelim_p,
        config.motif_accept_p,
    );
    let parser = std::sync::Arc::new(parser);

    // 1.5 Checkpoint resume: if a checkpoint exists, assemble and return (skip scan).
    if let Some(dir) = &config.checkpoint_dir {
        if let Some(mut existing) = load_checkpoint(
            dir,
            signature_def.clone(),
            &config.assemble,
            checkpoint_manifest
                .as_ref()
                .expect("checkpoint manifest exists"),
        )? {
            // 复用检查点同样走收尾精修，保证 run* 系列入口返回的位点口径一致。
            finalize_result(
                &config.input_fasta,
                &mut existing,
                config.locus_filter.as_ref(),
            )?;
            return Ok(existing);
        }
    }

    // 2. Streaming chop + fragment-level parallel scan.
    //    Fragments are pulled from the chopper in fixed-size chunks and scanned in parallel
    //    (one rayon task per fragment), then the chunk is released — so peak memory is
    //    bounded by chunk_size rather than by genome size.
    let chopper = nlr_seq::SequenceChopper::from_file(
        &config.input_fasta,
        config.fragment_length,
        config.overlap,
    )?;
    let mut chopper = chopper;

    let num_threads = config.threads.max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(num_threads)
        .build()
        .map_err(|e| std::io::Error::other(e.to_string()))?;

    let chunk_size = config.seqs_per_thread.max(1);
    let mut motifs_by_seq: HashMap<String, Vec<Motif>> = HashMap::new();
    let mut scanned: u64 = 0;
    let mut canceled_by_callback = false;

    loop {
        // Pull a chunk of fragments from the chopper (streaming).
        let mut chunk: Vec<nlr_seq::translate::BioSequence> = Vec::with_capacity(chunk_size);
        while chunk.len() < chunk_size {
            match chopper.next_sequence()? {
                Some(f) => chunk.push(f),
                None => break,
            }
        }
        if chunk.is_empty() {
            break;
        }
        let chunk_len = chunk.len() as u64;

        // Fragment-level parallelism: each fragment is one rayon task (fine-grained load
        // balancing — a large contig no longer stalls the whole batch).
        let chunk_results: Vec<Vec<(String, Motif)>> = pool.install(|| {
            use rayon::prelude::*;
            chunk
                .par_iter()
                .filter_map(|fragment| {
                    if signal_interrupted(start_epoch) {
                        return None;
                    }
                    Some(scan_one_fragment(fragment, &parser))
                })
                .collect()
        });

        // Merge into the global map immediately; the chunk is dropped after this iteration.
        for frags in chunk_results {
            for (seq_id, motif) in frags {
                motifs_by_seq.entry(seq_id).or_default().push(motif);
            }
        }

        scanned += chunk_len;
        let control = on_progress(RunProgress {
            scanned_fragments: scanned,
            estimated_total: 0,
        });
        if matches!(control, RunControl::Break) {
            canceled_by_callback = true;
            break;
        }
        if signal_interrupted(start_epoch) {
            break;
        }
    }
    tracing::info!("chopping + scan done: {} fragments", scanned);

    if signal_interrupted(start_epoch) {
        tracing::warn!("scan interrupted, outputting completed batch results");
    }

    // 3. Per-sequence sort + adjacent dedup (deterministic regardless of scan parallelism).
    for v in motifs_by_seq.values_mut() {
        v.sort();
        dedup_adjacent(v);
    }

    // 3.1 TIR 专属显著性过滤：剔除弱 TIR 命中，避免假 TIR/TNL。
    filter_weak_tir_motifs(&mut motifs_by_seq, &signature_def, config.tir_accept_p);

    // 3.5. Signature 预过滤：按 (contig, strand, frame) 的局部 motif 簇判定，与切片边界无关。
    //      簇间距取 fragment_length（20 kb），与旧实现单个 fragment 的判定尺度对齐，
    //      但改由 motif 自身坐标定义簇，故不受切片相位影响。
    //      必须在排序 + 去重之后执行，因为簇的切分依赖排序结果。
    let cluster_gap = config.fragment_length as u64;
    for v in motifs_by_seq.values_mut() {
        filter_motifs_by_signature(v, &signature_def, cluster_gap);
    }

    // 4. Assemble NLRs per contig. Contigs are independent, so this is parallelized;
    //    results are keyed by sorted seq_id and flattened to keep output order deterministic
    //    (identical to the prior serial `for seq_id in sorted_seq_ids` loop).
    let mut seq_ids: Vec<&String> = motifs_by_seq.keys().collect();
    seq_ids.sort();
    let per_seq: Vec<(usize, Vec<MotifList>)> = pool.install(|| {
        use rayon::prelude::*;
        seq_ids
            .par_iter()
            .enumerate()
            .map(|(idx, seq_id)| {
                let motifs = motifs_by_seq.get(*seq_id).unwrap().clone();
                let assembled =
                    nlr_assemble::assemble(seq_id, motifs, &config.assemble, &signature_def);
                (idx, assembled)
            })
            .collect()
    });
    // Reorder by original sorted index → deterministic contig order.
    let mut per_seq = per_seq;
    per_seq.sort_by_key(|(idx, _)| *idx);
    let mut nlrs: Vec<MotifList> = Vec::new();
    for (_, mut assembled) in per_seq {
        nlrs.append(&mut assembled);
    }

    let mut result = RunResult {
        nlrs,
        motifs_by_seq,
        def: signature_def,
        gff_date: checkpoint_manifest
            .as_ref()
            .map(|manifest| manifest.created_at.clone()),
        finalized: false,
    };

    // 5.5 收尾精修：HMM N 端补充 + 高精度过滤 + 重命名。回调取消用于交互式作业，
    //     其结果会被服务层丢弃，因此不执行高成本收尾；SIGINT 仍保留优雅退出输出语义。
    if !canceled_by_callback {
        finalize_result(
            &config.input_fasta,
            &mut result,
            config.locus_filter.as_ref(),
        )?;
    }

    // 6. Save checkpoint only after a complete, non-interrupted scan.
    if let Some(dir) = &config.checkpoint_dir {
        if !canceled_by_callback && !signal_interrupted(start_epoch) {
            save_checkpoint(
                dir,
                &result,
                checkpoint_manifest
                    .as_ref()
                    .expect("checkpoint manifest exists"),
            )?;
        }
    }

    Ok(result)
}

/// Scan a single fragment: six-frame translate → find motifs → signature filter → DNA coord map.
/// Returns `(seq_id, motif)` pairs for this fragment.
fn scan_one_fragment(
    fragment: &nlr_seq::translate::BioSequence,
    parser: &nlr_scan::MotifParser,
) -> Vec<(String, Motif)> {
    let (id, offset) = parse_fragment_id(&fragment.identifier);
    let fragment_len = fragment.len() as u64; // actual length (last fragment may be < fragment_length)
    let protein_seqs = fragment.translate2protein();
    let mut out: Vec<(String, Motif)> = Vec::new();
    for pseq in &protein_seqs {
        let list = parser.find_motifs(&pseq.identifier, &pseq.sequence);
        if list.motifs.is_empty() {
            continue;
        }
        // 注意：signature 预过滤已从片段级上移到 (contig, strand, frame) 级，
        // 见 `filter_motifs_by_signature`。此处只负责扫描与坐标映射。
        let (frame, strand) = parse_frame(&pseq.identifier);
        for motif in list.motifs {
            let mut m = motif;
            // Map protein coordinates to genomic coordinates.
            // Use actual fragment length (not fixed fragment_length).
            m.set_dna(id.clone(), offset, fragment_len, frame, strand);
            out.push((id.clone(), m));
        }
    }
    out
}

/// 读取 mot/store 文本：用户路径优先，否则回落到编译期内嵌的默认配置。
fn load_profile_text(
    mot_file: &Option<PathBuf>,
    store_file: &Option<PathBuf>,
) -> std::io::Result<(String, String)> {
    let mot = match mot_file {
        Some(p) => std::fs::read_to_string(p).map_err(|e| {
            std::io::Error::other(format!("cannot read mot file {}: {}", p.display(), e))
        })?,
        None => EMBEDDED_MOT.to_string(),
    };
    let store = match store_file {
        Some(p) => std::fs::read_to_string(p).map_err(|e| {
            std::io::Error::other(format!("cannot read store file {}: {}", p.display(), e))
        })?,
        None => EMBEDDED_STORE.to_string(),
    };
    Ok((mot, store))
}

/// Parse fragment id "{id}_{offset}" -> (id, offset).
fn parse_fragment_id(id: &str) -> (String, u64) {
    // offset is the number after the last '_'.
    if let Some(pos) = id.rfind('_') {
        let (head, tail) = id.split_at(pos);
        let offset = tail[1..].parse::<u64>().unwrap_or(0);
        (head.to_string(), offset)
    } else {
        (id.to_string(), 0)
    }
}

/// Parse "{id}_frame±n" -> (frame, strand).
fn parse_frame(id: &str) -> (u8, nlr_core::strand::Strand) {
    let frame_part = id.rsplit("_frame").next().unwrap_or("");
    let mut chars = frame_part.chars();
    let strand_char = chars.next().unwrap_or('+');
    let frame: u8 = chars.as_str().parse().unwrap_or(0);
    let strand = if strand_char == '-' {
        nlr_core::strand::Strand::Reverse
    } else {
        nlr_core::strand::Strand::Forward
    };
    (frame, strand)
}

/// Remove adjacent duplicates with the same motif id and DNA start.
///
/// 删除后不推进索引，因此连续三个及以上相同命中也能全部去掉（只保留第一条）；
/// 旧实现在删除后仍前进，遇到三个相同相邻 motif 会残留一条。
fn dedup_adjacent(motifs: &mut Vec<Motif>) {
    let mut i = 0;
    while i < motifs.len() {
        if i + 1 < motifs.len()
            && motifs[i].id == motifs[i + 1].id
            && motifs[i].dna_start == motifs[i + 1].dna_start
        {
            motifs.remove(i + 1);
        } else {
            i += 1;
        }
    }
}

/// 过滤显著性不足的 TIR 类 motif。
///
/// TIR 结构域的证据比 NB-ARC/LRR 更容易被随机弱命中污染；统一 1e-5 阈值会把 p 在
/// 1e-6 量级的假 TIR 也当成有效域证据，进而把 CNL 误判为 TNL。这里对
/// `category == Tir` 的 motif 施加更严格的额外阈值（默认 1e-7）。
fn filter_weak_tir_motifs(
    motifs_by_seq: &mut HashMap<String, Vec<Motif>>,
    def: &AnnotatorSignatureDefinition,
    tir_accept_p: f64,
) {
    for motifs in motifs_by_seq.values_mut() {
        motifs.retain(|m| def.category(m.id) != DomainCategory::Tir || m.pvalue < tir_accept_p);
    }
}

/// 局部 motif 簇级的 signature 预过滤（与切片边界无关）。
///
/// 背景：旧实现把预过滤放在单个 fragment（约 20 kb 窗口、单帧）上，匹配不到 signature 就把该
/// fragment 的全部命中丢掉。signature 要求 motif 邻接，因此切片边界会切断邻接关系，结果随
/// overlap / fragment_length 变化（实测同一区间在不同边界下 motif 数不同，个别位点丢失 LRR）。
///
/// 现改为按 (contig, strand, frame) 分组、再按 motif 自身坐标切成局部簇：
/// - 分组键只依赖 motif 的链与读码框，簇边界只依赖相邻 motif 的间距，与切片边界无关；
/// - `motifs` 已按「链优先 + 坐标」排序，组内顺序即该读码框的翻译顺序（正向升序、反向降序）；
/// - 相邻 motif 间距超过 `cluster_gap` 即断开新簇，等价于把「一个局部候选位点区域」当作判定单元，
///   与旧实现的 20 kb 窗口尺度接近但相位固定，故能保留过滤强度又消除边界依赖。
fn filter_motifs_by_signature(
    motifs: &mut Vec<Motif>,
    def: &AnnotatorSignatureDefinition,
    cluster_gap: u64,
) {
    if motifs.is_empty() {
        return;
    }
    // 6 个桶：正向 0/1/2 帧 + 反向 0/1/2 帧；桶内索引保持排序后的翻译顺序。
    let mut buckets: [Vec<usize>; 6] = Default::default();
    for (i, m) in motifs.iter().enumerate() {
        let base = if m.strand == nlr_core::strand::Strand::Forward {
            0
        } else {
            3
        };
        buckets[base + (m.frame as usize % 3)].push(i);
    }

    let mut keep = vec![false; motifs.len()];
    for bucket in buckets.iter() {
        if bucket.is_empty() {
            continue;
        }
        // 沿翻译顺序把该帧的 motif 切成局部簇（间距 > cluster_gap 断开）。
        let mut start = 0usize;
        while start < bucket.len() {
            let mut end = start + 1;
            while end < bucket.len() {
                let prev = &motifs[bucket[end - 1]];
                let cur = &motifs[bucket[end]];
                if cur.dna_start.abs_diff(prev.dna_start) > cluster_gap {
                    break;
                }
                end += 1;
            }
            // 簇内命中任一 signature（或满足柔性播种）则保留整簇。
            let ids: Vec<u8> = bucket[start..end].iter().map(|&i| motifs[i].id).collect();
            let matched = match def.flexible_seed() {
                Some(cfg) => def.has_signature_flexible(&ids, &cfg),
                None => def.has_signature(&ids),
            };
            if matched {
                for &i in &bucket[start..end] {
                    keep[i] = true;
                }
            }
            start = end;
        }
    }

    let mut idx = 0usize;
    motifs.retain(|_| {
        let k = keep[idx];
        idx += 1;
        k
    });
}

/// Flatten all motifs into a list (for `-m` / `-c` output).
///
/// 排序后返回：`motifs_by_seq` 是 HashMap，迭代序随进程随机；不排序会导致
/// `.motifs.bed` 的行序在两次运行间不可复现。
pub fn all_motifs(result: &RunResult) -> Vec<Motif> {
    let mut out = Vec::new();
    for v in result.motifs_by_seq.values() {
        for m in v {
            out.push(m.clone());
        }
    }
    out.sort();
    out
}

/// 按 contig 重新编号位点（过滤后编号保持连续且与既有输出顺序一致）。
fn renumber_loci(nlrs: &mut [MotifList]) {
    let mut counts: HashMap<String, usize> = HashMap::new();
    for list in nlrs.iter_mut() {
        let seq = list.sequence_name().to_string();
        let next = counts.entry(seq.clone()).or_insert(0);
        *next += 1;
        list.name = format!("{}_nlr{}", seq, *next);
    }
}

/// 写出 DNA 模式的全部输出文件（含 summary.json），返回成功写入的路径列表。
///
/// 该函数是 CLI 与桌面端共用的输出入口：先做位点收尾精修（见
/// [`finalize_result`]，对 `run_tracked` 的结果为幂等空操作），再流式逐 contig 写
/// loci FASTA，最后写 txt/GFF/BED/motif BED/NB-ARC FASTA/stats TSV/summary.json。
pub fn write_genome_outputs(
    input_fasta: &std::path::Path,
    output_dir: &std::path::Path,
    prefix: &str,
    flank: u64,
    result: &mut RunResult,
    locus_filter: Option<&LocusFilterConfig>,
) -> std::io::Result<Vec<PathBuf>> {
    std::fs::create_dir_all(output_dir)?;

    // 打开输出文件的小工具（统一错误信息）。
    let create = |suffix: &str| -> std::io::Result<(PathBuf, std::fs::File)> {
        let p = output_dir.join(format!("{prefix}{suffix}"));
        let f = std::fs::File::create(&p)
            .map_err(|e| std::io::Error::other(format!("cannot create {}: {}", p.display(), e)))?;
        Ok((p, f))
    };

    // 第一步：位点收尾精修（HMM N 端补充 → 高精度过滤 → 重命名）。
    // `run_tracked` 已经收尾时此调用为幂等空操作；直接构造 RunResult 的调用方
    // （测试、外部嵌入）在这里补齐，保证输出基于最终位点集合。
    // 注：HMM 补充必须在过滤前完成全部 contig（过滤依赖最终域串），因此该精修遍
    // 与下面的 loci FASTA 写出遍无法合并为单遍（无缓冲流式下存在全局依赖）。
    finalize_result(input_fasta, result, locus_filter)?;

    // 第二步：流式读取基因组写出位点 FASTA，并顺带收集 contig 长度（summary.json 用）。
    let (loci_path, mut loci_file) = create(".loci.fasta")?;
    let mut sequence_lengths = std::collections::BTreeMap::new();
    let mut reader = nlr_seq::fasta::FastaReader::from_file(input_fasta).map_err(|e| {
        std::io::Error::other(format!(
            "cannot open genome {} for loci output: {}",
            input_fasta.display(),
            e
        ))
    })?;
    while let Some(contig) = reader.read_entry()? {
        sequence_lengths.insert(contig.identifier.clone(), contig.sequence.len() as u64);
        nlr_output::write_nlr_loci_all(
            &mut loci_file,
            &result.nlrs,
            &[(contig.identifier.as_str(), contig.sequence.as_str())],
            flank,
        )
        .map_err(|e| {
            std::io::Error::other(format!("write {} failed: {}", loci_path.display(), e))
        })?;
    }
    drop(loci_file);

    let def = &result.def;
    let nlrs = &result.nlrs;
    let motifs = all_motifs(result);
    let mut written: Vec<PathBuf> = Vec::new();

    // 位点报告 txt
    let (p, mut f) = create(".nlr.txt")?;
    nlr_output::write_report_txt(&mut f, nlrs, def)
        .map_err(|e| std::io::Error::other(format!("write {} failed: {}", p.display(), e)))?;
    written.push(p);

    // 位点 GFF
    let (p, mut f) = create(".nlr.gff")?;
    let gff_date = result
        .gff_date
        .clone()
        .unwrap_or_else(|| chrono::Local::now().format("%Y-%m-%d %H:%M:%S").to_string());
    nlr_output::write_nlr_gff(&mut f, nlrs, def, &gff_date, false)
        .map_err(|e| std::io::Error::other(format!("write {} failed: {}", p.display(), e)))?;
    written.push(p);

    // 位点 BED
    let (p, mut f) = create(".nlr.bed")?;
    nlr_output::write_nlr_bed(&mut f, nlrs, def)
        .map_err(|e| std::io::Error::other(format!("write {} failed: {}", p.display(), e)))?;
    written.push(p);

    // motif BED
    let (p, mut f) = create(".motifs.bed")?;
    nlr_output::write_motif_bed(&mut f, &motifs, def, false)
        .map_err(|e| std::io::Error::other(format!("write {} failed: {}", p.display(), e)))?;
    written.push(p);

    // NB-ARC 比对 fasta
    let (p, mut f) = create(".nbarc.fasta")?;
    nlr_output::write_nbarc_alignment_fasta(&mut f, nlrs, def, true)
        .map_err(|e| std::io::Error::other(format!("write {} failed: {}", p.display(), e)))?;
    written.push(p);

    // 位点序列 fasta 已在上面的流式读取阶段写入。
    written.push(loci_path);

    // 统计 TSV
    let stats = nlr_report::collect(&result.motifs_by_seq, nlrs, def);
    let (p, mut f) = create(".stats.tsv")?;
    nlr_report::write_tsv(&mut f, &stats)
        .map_err(|e| std::io::Error::other(format!("write {} failed: {}", p.display(), e)))?;
    written.push(p);

    // 机器可读汇总 summary.json（桌面端/R 的统一数据源）。
    let report = nlr_report::build_summary_report_with_lengths(
        &result.motifs_by_seq,
        nlrs,
        def,
        &sequence_lengths,
    );
    let (p, mut f) = create(".summary.json")?;
    nlr_report::write_summary_json(&mut f, &report)
        .map_err(|e| std::io::Error::other(format!("write {} failed: {}", p.display(), e)))?;
    written.push(p);

    Ok(written)
}

/// Save checkpoint: write motif results in `-c` TSV format into the checkpoint directory.
fn save_checkpoint(
    dir: &std::path::Path,
    result: &RunResult,
    manifest: &CheckpointManifest,
) -> std::io::Result<()> {
    let mut completed_manifest = manifest.clone();
    completed_manifest.complete = true;
    std::fs::create_dir_all(dir)?;
    let path = dir.join("motifs.tsv");
    let manifest_path = dir.join("manifest.json");
    let nonce = std::process::id();
    let motifs_tmp = dir.join(format!(".motifs.tsv.tmp-{nonce}"));
    let manifest_tmp = dir.join(format!(".manifest.json.tmp-{nonce}"));

    let mut f = std::fs::File::create(&motifs_tmp)?;
    nlr_output::export_motifs(&mut f, &all_motifs(result))?;
    f.sync_all()?;
    let mut manifest_file = std::fs::File::create(&manifest_tmp)?;
    manifest_file.write_all(&serde_json::to_vec_pretty(&completed_manifest)?)?;
    manifest_file.sync_all()?;
    std::fs::rename(&motifs_tmp, &path)?;
    std::fs::rename(&manifest_tmp, &manifest_path)?;
    tracing::info!("checkpoint saved: {}", path.display());
    Ok(())
}

/// Load checkpoint: read motif results from the checkpoint directory.
fn load_checkpoint(
    dir: &std::path::Path,
    def: AnnotatorSignatureDefinition,
    assemble_params: &nlr_assemble::AssembleParams,
    expected_manifest: &CheckpointManifest,
) -> std::io::Result<Option<RunResult>> {
    let path = dir.join("motifs.tsv");
    let manifest_path = dir.join("manifest.json");
    if !path.exists() && !manifest_path.exists() {
        return Ok(None);
    }
    if !path.exists() || !manifest_path.exists() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!(
                "incomplete checkpoint in {}: motifs.tsv and manifest.json must both exist",
                dir.display()
            ),
        ));
    }
    let manifest: CheckpointManifest = serde_json::from_slice(&std::fs::read(&manifest_path)?)
        .map_err(|e| {
            std::io::Error::new(
                std::io::ErrorKind::InvalidData,
                format!(
                    "cannot parse checkpoint manifest {}: {e}",
                    manifest_path.display()
                ),
            )
        })?;
    if manifest.format_version != CHECKPOINT_FORMAT_VERSION {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!(
                "checkpoint format {} is incompatible with supported format {}",
                manifest.format_version, CHECKPOINT_FORMAT_VERSION
            ),
        ));
    }
    if !manifest.complete {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            "checkpoint is marked incomplete",
        ));
    }
    if !manifest.compatibility_matches(expected_manifest) {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidInput,
            format!(
                "checkpoint is incompatible with the current input, motif profiles, thresholds, or assembly parameters: {}",
                dir.display()
            ),
        ));
    }
    if chrono::NaiveDateTime::parse_from_str(&manifest.created_at, "%Y-%m-%d %H:%M:%S").is_err() {
        return Err(std::io::Error::new(
            std::io::ErrorKind::InvalidData,
            format!(
                "checkpoint manifest {} contains an invalid created_at timestamp",
                manifest_path.display()
            ),
        ));
    }
    let text = std::fs::read_to_string(&path)?;
    let motifs = nlr_output::import_motifs(&text)?;
    let mut motifs_by_seq: HashMap<String, Vec<Motif>> = HashMap::new();
    for m in motifs {
        let seq = m.dna_sequence_id.clone().unwrap_or_default();
        motifs_by_seq.entry(seq).or_default().push(m);
    }
    for v in motifs_by_seq.values_mut() {
        v.sort();
        dedup_adjacent(v);
    }
    // Assemble (reuse existing motif results, skip scan).
    let mut nlrs: Vec<MotifList> = Vec::new();
    let mut seq_ids: Vec<&String> = motifs_by_seq.keys().collect();
    seq_ids.sort();
    for seq_id in seq_ids {
        let ms = motifs_by_seq.get(seq_id).unwrap().clone();
        let mut assembled = nlr_assemble::assemble(seq_id, ms, assemble_params, &def);
        nlrs.append(&mut assembled);
    }
    tracing::info!("checkpoint loaded: {} sequences", motifs_by_seq.len());
    Ok(Some(RunResult {
        nlrs,
        motifs_by_seq,
        def,
        gff_date: Some(manifest.created_at),
        finalized: false,
    }))
}

#[cfg(test)]
mod tests {
    use super::*;
    use nlr_core::strand::Strand;

    fn dna_motif(id: u8, start: u64) -> Motif {
        let mut m = Motif::new_protein(id, "chr1".to_string(), 1, "AAA".to_string(), 1e-6);
        m.set_dna("chr1".to_string(), start, 20_000, 0, Strand::Forward);
        m
    }

    fn dna_motif_p(id: u8, start: u64, pvalue: f64) -> Motif {
        let mut m = Motif::new_protein(id, "chr1".to_string(), 1, "AAA".to_string(), pvalue);
        m.set_dna("chr1".to_string(), start, 20_000, 0, Strand::Forward);
        m
    }

    #[test]
    fn dedup_adjacent_removes_all_consecutive_duplicates() {
        // 连续三个及以上相同命中（同 id 同坐标）应全部收敛为一条。
        let mut motifs = vec![
            dna_motif(6, 100),
            dna_motif(6, 100),
            dna_motif(6, 100),
            dna_motif(4, 200),
            dna_motif(4, 200),
            dna_motif(6, 300),
        ];
        dedup_adjacent(&mut motifs);
        let keys: Vec<(u8, u64)> = motifs.iter().map(|m| (m.id, m.dna_start)).collect();
        assert_eq!(keys, vec![(6, 100), (4, 200), (6, 300)]);
    }

    #[test]
    fn hmm_anchor_must_overlap_locus_motif_interval() {
        let hit = nlr_domain::DomainHit {
            protein_id: "window_frame+0".to_string(),
            model_acc: "PF00931".to_string(),
            model_name: "NB-ARC".to_string(),
            category: DomainCategory::Nbarc,
            start: 10,
            end: 20,
            bitscore: 80.0,
            pvalue: 1e-20,
            passed: true,
        };
        let overlapping = dna_motif(6, 30);
        let distant = dna_motif(6, 500);
        assert!(hmm_hit_overlaps_motifs(
            &hit,
            0,
            600,
            0,
            std::slice::from_ref(&overlapping)
        ));
        assert!(!hmm_hit_overlaps_motifs(
            &hit,
            0,
            600,
            0,
            std::slice::from_ref(&distant)
        ));

        let reverse_overlap = dna_motif(6, 640);
        assert!(hmm_hit_overlaps_motifs(
            &hit,
            100,
            600,
            3,
            std::slice::from_ref(&reverse_overlap)
        ));
    }

    #[test]
    fn flexible_seed_is_on_by_default() {
        // 未显式给出任何柔性相关参数时，柔性播种必须默认开启（min_nbarc = 3）。
        let cfg = resolve_flexible_seed(None, false, false).expect("默认应开启柔性播种");
        assert_eq!(cfg.min_nbarc, DEFAULT_FLEXIBLE_SEED_MIN_NBARC);
        assert!(!cfg.require_ploop);

        // --flexible-seed N 覆盖阈值，--require-ploop 一并透传。
        let cfg = resolve_flexible_seed(Some(5), false, true).expect("应开启柔性播种");
        assert_eq!(cfg.min_nbarc, 5);
        assert!(cfg.require_ploop);

        // --no-flexible-seed 回退到仅精确组合。
        assert!(resolve_flexible_seed(None, true, false).is_none());
        assert!(resolve_flexible_seed(Some(2), true, false).is_none());
    }

    #[test]
    fn genome_prefix_is_cross_platform_and_case_insensitive() {
        assert_eq!(
            derive_genome_prefix(PathBuf::from("genome.fa").as_path()),
            "genome"
        );
        assert_eq!(
            derive_genome_prefix(PathBuf::from("genome.FASTA").as_path()),
            "genome"
        );
        assert_eq!(
            derive_genome_prefix(PathBuf::from("genome.ffn").as_path()),
            "genome"
        );
        assert_eq!(
            derive_genome_prefix(PathBuf::from("genome.fa.gz").as_path()),
            "genome"
        );
        assert_eq!(
            derive_genome_prefix(PathBuf::from("genome.FASTA.GZ").as_path()),
            "genome"
        );
        assert_eq!(
            derive_genome_prefix(std::path::Path::new("C:\\data\\genome.fna")),
            "genome"
        );
    }

    #[test]
    fn run_config_rejects_invalid_windows_and_thresholds() {
        let mut config = RunConfig::new(PathBuf::from("input.fa"), None, None);
        config.overlap = config.fragment_length;
        assert!(config.validate().is_err());

        let mut config = RunConfig::new(PathBuf::from("input.fa"), None, None);
        config.motif_accept_p = 1e-3;
        config.motif_prelim_p = 1e-5;
        assert!(config.validate().is_err());

        let mut config = RunConfig::new(PathBuf::from("input.fa"), None, None);
        config.threads = 0;
        assert!(config.validate().is_err());

        let mut config = RunConfig::new(PathBuf::from("input.fa"), None, None);
        config.tir_accept_p = 0.0;
        assert!(config.validate().is_err());

        let mut config = RunConfig::new(PathBuf::from("input.fa"), None, None);
        config.motif_accept_p = 1e-6;
        config.motif_prelim_p = 1e-5;
        config.tir_accept_p = 1e-5;
        let error = config
            .validate()
            .expect_err("TIR threshold must not be looser than motif acceptance");
        assert!(error.to_string().contains("tir_accept_p"));
    }

    #[test]
    fn tir_profile_presets_are_distinct_and_backward_compatible() {
        assert_eq!(TirProfile::parse("dicot").unwrap(), TirProfile::Dicot);
        assert_eq!(TirProfile::parse("monocot").unwrap(), TirProfile::Monocot);
        assert!(TirProfile::parse("other").is_err());
        assert_eq!(TirProfile::Dicot.tir_accept_p(), 1e-7);
        assert_eq!(TirProfile::Monocot.tir_accept_p(), 1e-6);
        assert_eq!(TirProfile::Dicot.locus_filter().min_tir_span, 150);
        assert_eq!(TirProfile::Monocot.locus_filter().min_tir_span, 100);
    }

    #[test]
    fn filter_weak_tir_motifs_keeps_strong_tir_only() {
        let def = AnnotatorSignatureDefinition::new();
        let mut by_seq: HashMap<String, Vec<Motif>> = HashMap::new();
        by_seq.insert(
            "chr1".to_string(),
            vec![
                dna_motif_p(13, 100, 1e-6), // weak TIR
                dna_motif_p(15, 200, 1e-8), // strong TIR
                dna_motif_p(1, 300, 1e-6),  // NB-ARC 不受影响
            ],
        );
        filter_weak_tir_motifs(&mut by_seq, &def, 1e-7);
        let ids: Vec<u8> = by_seq["chr1"].iter().map(|m| m.id).collect();
        assert_eq!(ids, vec![15, 1]);
    }

    fn checkpoint_motif(id: u8, start: u64) -> Motif {
        let mut motif = Motif::new_protein(id, "chr1".to_string(), 1, "AAA".to_string(), 1e-6);
        motif.set_dna("chr1".to_string(), start, 20_000, 0, Strand::Forward);
        motif
    }

    fn manifest_for(config: &RunConfig) -> CheckpointManifest {
        build_checkpoint_manifest(
            config,
            EMBEDDED_MOT,
            EMBEDDED_STORE,
            &HashMap::new(),
            &[],
            &[],
        )
        .unwrap()
    }

    #[test]
    fn checkpoint_roundtrip_uses_saved_runtime_rules() {
        let tmp = tempfile::TempDir::new().unwrap();
        let input = tmp.path().join("input.fa");
        std::fs::write(&input, ">chr1\nACGTACGTACGT\n").unwrap();
        let ckpt = tmp.path().join("ckpt");

        let mut config = RunConfig::new(input, None, None);
        config.assemble.relaxed_seed_min_nbarc = Some(3);
        let manifest = manifest_for(&config);
        let motifs = vec![
            checkpoint_motif(1, 1000),
            checkpoint_motif(4, 1100),
            checkpoint_motif(10, 1200),
        ];
        let mut by_seq = HashMap::new();
        by_seq.insert("chr1".to_string(), motifs);
        let result = RunResult {
            nlrs: Vec::new(),
            motifs_by_seq: by_seq,
            def: AnnotatorSignatureDefinition::new(),
            gff_date: None,
            finalized: false,
        };
        save_checkpoint(&ckpt, &result, &manifest).unwrap();

        let loaded = load_checkpoint(
            &ckpt,
            AnnotatorSignatureDefinition::new(),
            &config.assemble,
            &manifest,
        )
        .unwrap()
        .expect("checkpoint should load");
        assert_eq!(
            loaded.nlrs.len(),
            1,
            "relaxed runtime seeding rules must be used"
        );
        assert_eq!(
            loaded.gff_date.as_deref(),
            Some(manifest.created_at.as_str())
        );
    }

    #[test]
    fn checkpoint_rejects_mismatched_rules_and_old_layout() {
        let tmp = tempfile::TempDir::new().unwrap();
        let input = tmp.path().join("input.fa");
        std::fs::write(&input, ">chr1\nACGTACGTACGT\n").unwrap();
        let ckpt = tmp.path().join("ckpt");
        let mut config = RunConfig::new(input.clone(), None, None);
        config.assemble.relaxed_seed_min_nbarc = Some(3);
        let manifest = manifest_for(&config);
        let result = RunResult {
            nlrs: Vec::new(),
            motifs_by_seq: HashMap::new(),
            def: AnnotatorSignatureDefinition::new(),
            gff_date: None,
            finalized: false,
        };
        save_checkpoint(&ckpt, &result, &manifest).unwrap();

        config.motif_accept_p = 1e-3;
        config.motif_prelim_p = 1e-2;
        let changed = manifest_for(&config);
        let err = load_checkpoint(
            &ckpt,
            AnnotatorSignatureDefinition::new(),
            &config.assemble,
            &changed,
        )
        .expect_err("mismatched checkpoint should fail");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);

        let old = tmp.path().join("old");
        std::fs::create_dir_all(&old).unwrap();
        std::fs::write(old.join("motifs.tsv"), "").unwrap();
        assert!(load_checkpoint(
            &old,
            AnnotatorSignatureDefinition::new(),
            &config.assemble,
            &changed,
        )
        .is_err());

        let mut incomplete = manifest_for(&config);
        incomplete.complete = false;
        std::fs::write(
            ckpt.join("manifest.json"),
            serde_json::to_vec_pretty(&incomplete).unwrap(),
        )
        .unwrap();
        let err = load_checkpoint(
            &ckpt,
            AnnotatorSignatureDefinition::new(),
            &config.assemble,
            &incomplete,
        )
        .expect_err("incomplete checkpoint should fail");
        assert!(err.to_string().contains("incomplete"));
    }

    #[test]
    fn checkpoint_rejects_changed_input_and_corrupt_manifest() {
        let tmp = tempfile::TempDir::new().unwrap();
        let input = tmp.path().join("input.fa");
        std::fs::write(&input, ">chr1\nACGTACGTACGT\n").unwrap();
        let ckpt = tmp.path().join("ckpt");
        let config = RunConfig::new(input.clone(), None, None);
        let manifest = manifest_for(&config);
        let result = RunResult {
            nlrs: Vec::new(),
            motifs_by_seq: HashMap::new(),
            def: AnnotatorSignatureDefinition::new(),
            gff_date: None,
            finalized: false,
        };
        save_checkpoint(&ckpt, &result, &manifest).unwrap();

        std::fs::write(&input, ">chr1\nACGTACGTACGA\n").unwrap();
        let changed_input = manifest_for(&config);
        let err = load_checkpoint(
            &ckpt,
            AnnotatorSignatureDefinition::new(),
            &config.assemble,
            &changed_input,
        )
        .expect_err("changed input must reject the checkpoint");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);

        std::fs::write(ckpt.join("manifest.json"), b"{not-json").unwrap();
        let err = load_checkpoint(
            &ckpt,
            AnnotatorSignatureDefinition::new(),
            &config.assemble,
            &changed_input,
        )
        .expect_err("corrupt manifest must be rejected");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);

        let mut invalid_timestamp = changed_input.clone();
        invalid_timestamp.created_at = "not-a-timestamp".to_string();
        std::fs::write(
            ckpt.join("manifest.json"),
            serde_json::to_vec_pretty(&invalid_timestamp).unwrap(),
        )
        .unwrap();
        let err = load_checkpoint(
            &ckpt,
            AnnotatorSignatureDefinition::new(),
            &config.assemble,
            &changed_input,
        )
        .expect_err("invalid timestamp must be rejected");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidData);
    }

    #[test]
    fn callback_cancellation_does_not_write_a_complete_checkpoint() {
        let tmp = tempfile::TempDir::new().unwrap();
        let input = tmp.path().join("input.fa");
        std::fs::write(&input, format!(">chr1\n{}\n", "ACGT".repeat(40))).unwrap();
        let ckpt = tmp.path().join("ckpt");

        let mut config = RunConfig::new(input, None, None);
        config.fragment_length = 40;
        config.overlap = 10;
        config.threads = 1;
        config.seqs_per_thread = 1;
        config.checkpoint_dir = Some(ckpt.clone());

        let result = run_tracked(&config, |_| RunControl::Break).unwrap();
        assert!(!result.finalized);
        assert!(
            !ckpt.join("manifest.json").exists(),
            "cancelled runs must not leave a complete checkpoint manifest"
        );
        assert!(
            !ckpt.join("motifs.tsv").exists(),
            "cancelled runs must not leave checkpoint motif data"
        );
    }

    #[test]
    fn completed_scan_writes_a_complete_checkpoint() {
        let tmp = tempfile::TempDir::new().unwrap();
        let input = tmp.path().join("input.fa");
        std::fs::write(&input, ">chr1\nACGTACGTACGT\n").unwrap();
        let ckpt = tmp.path().join("ckpt");

        let mut config = RunConfig::new(input, None, None);
        config.threads = 1;
        config.seqs_per_thread = 1;
        config.checkpoint_dir = Some(ckpt.clone());

        let result = run_tracked(&config, |_| RunControl::Continue).unwrap();
        assert!(result.finalized);
        let manifest: CheckpointManifest =
            serde_json::from_slice(&std::fs::read(ckpt.join("manifest.json")).unwrap()).unwrap();
        assert!(manifest.complete);
        assert!(ckpt.join("motifs.tsv").is_file());
    }
}

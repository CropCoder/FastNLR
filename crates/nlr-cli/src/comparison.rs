//! DNA 与 GFF3 结果的 Rule V2 对比统计和清单输出。
//!
//! 主口径为同一序列至少 1 bp 重叠；50% 双向覆盖作为独立敏感性口径。
//! 每侧按唯一位点多对多计数，位置共有与 family 一致率分开报告。
//! Author: Jiwen Zhao (https://github.com/CropCoder)

use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write as _;
use std::path::{Path, PathBuf};

use serde::{Deserialize, Serialize};

use crate::{AnnotationResult, RunResult};

/// 对比中的两个结果集。
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum ComparisonArm {
    Result1,
    Result2,
}

impl ComparisonArm {
    pub fn as_str(self) -> &'static str {
        match self {
            ComparisonArm::Result1 => "result1",
            ComparisonArm::Result2 => "result2",
        }
    }
}

/// 参与位置匹配的最小位点记录。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ComparisonLocus {
    pub arm: ComparisonArm,
    pub id: String,
    pub seqid: String,
    pub start0: u64,
    pub end0: u64,
    pub strand: char,
    pub class: String,
    pub family: String,
    pub complete: bool,
}

/// 一组 Rule V2 原始计数及其比例。
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ComparisonCounts {
    pub prediction_loci_total: usize,
    pub reference_loci_total: usize,
    pub shared_prediction_loci: usize,
    pub shared_reference_loci: usize,
    pub prediction_only_potential: usize,
    pub reference_only_missed: usize,
    pub prediction_supported_rate: Option<f64>,
    pub potential_rate: Option<f64>,
    pub reference_detected_rate: Option<f64>,
    pub missed_rate: Option<f64>,
    pub shared_overlap_pair_count: usize,
    pub shared_prediction_loci_reciprocal50: usize,
    pub shared_reference_loci_reciprocal50: usize,
    pub prediction_only_potential_reciprocal50: usize,
    pub reference_only_missed_reciprocal50: usize,
    pub prediction_supported_rate_reciprocal50: Option<f64>,
    pub potential_rate_reciprocal50: Option<f64>,
    pub reference_detected_rate_reciprocal50: Option<f64>,
    pub missed_rate_reciprocal50: Option<f64>,
    pub shared_prediction_family_agree: usize,
    pub shared_reference_family_agree: usize,
    pub shared_prediction_family_agreement_rate: Option<f64>,
    pub shared_reference_family_agreement_rate: Option<f64>,
}

impl ComparisonCounts {
    #[allow(clippy::too_many_arguments)]
    fn new(
        prediction_total: usize,
        reference_total: usize,
        shared_prediction: usize,
        shared_reference: usize,
        pair_count: usize,
        shared_prediction_r50: usize,
        shared_reference_r50: usize,
        prediction_family_agree: usize,
        reference_family_agree: usize,
    ) -> Self {
        let prediction_only = prediction_total.saturating_sub(shared_prediction);
        let reference_only = reference_total.saturating_sub(shared_reference);
        let prediction_only_r50 = prediction_total.saturating_sub(shared_prediction_r50);
        let reference_only_r50 = reference_total.saturating_sub(shared_reference_r50);
        Self {
            prediction_loci_total: prediction_total,
            reference_loci_total: reference_total,
            shared_prediction_loci: shared_prediction,
            shared_reference_loci: shared_reference,
            prediction_only_potential: prediction_only,
            reference_only_missed: reference_only,
            prediction_supported_rate: ratio(shared_prediction, prediction_total),
            potential_rate: ratio(prediction_only, prediction_total),
            reference_detected_rate: ratio(shared_reference, reference_total),
            missed_rate: ratio(reference_only, reference_total),
            shared_overlap_pair_count: pair_count,
            shared_prediction_loci_reciprocal50: shared_prediction_r50,
            shared_reference_loci_reciprocal50: shared_reference_r50,
            prediction_only_potential_reciprocal50: prediction_only_r50,
            reference_only_missed_reciprocal50: reference_only_r50,
            prediction_supported_rate_reciprocal50: ratio(shared_prediction_r50, prediction_total),
            potential_rate_reciprocal50: ratio(prediction_only_r50, prediction_total),
            reference_detected_rate_reciprocal50: ratio(shared_reference_r50, reference_total),
            missed_rate_reciprocal50: ratio(reference_only_r50, reference_total),
            shared_prediction_family_agree: prediction_family_agree,
            shared_reference_family_agree: reference_family_agree,
            shared_prediction_family_agreement_rate: ratio(
                prediction_family_agree,
                shared_prediction,
            ),
            shared_reference_family_agreement_rate: ratio(reference_family_agree, shared_reference),
        }
    }

    fn merge(&mut self, other: &Self) {
        self.prediction_loci_total += other.prediction_loci_total;
        self.reference_loci_total += other.reference_loci_total;
        self.shared_prediction_loci += other.shared_prediction_loci;
        self.shared_reference_loci += other.shared_reference_loci;
        self.prediction_only_potential += other.prediction_only_potential;
        self.reference_only_missed += other.reference_only_missed;
        self.shared_overlap_pair_count += other.shared_overlap_pair_count;
        self.shared_prediction_loci_reciprocal50 += other.shared_prediction_loci_reciprocal50;
        self.shared_reference_loci_reciprocal50 += other.shared_reference_loci_reciprocal50;
        self.prediction_only_potential_reciprocal50 += other.prediction_only_potential_reciprocal50;
        self.reference_only_missed_reciprocal50 += other.reference_only_missed_reciprocal50;
        self.shared_prediction_family_agree += other.shared_prediction_family_agree;
        self.shared_reference_family_agree += other.shared_reference_family_agree;
    }

    fn refresh_rates(&mut self) {
        self.prediction_supported_rate =
            ratio(self.shared_prediction_loci, self.prediction_loci_total);
        self.potential_rate = ratio(self.prediction_only_potential, self.prediction_loci_total);
        self.reference_detected_rate = ratio(self.shared_reference_loci, self.reference_loci_total);
        self.missed_rate = ratio(self.reference_only_missed, self.reference_loci_total);
        self.prediction_supported_rate_reciprocal50 = ratio(
            self.shared_prediction_loci_reciprocal50,
            self.prediction_loci_total,
        );
        self.potential_rate_reciprocal50 = ratio(
            self.prediction_only_potential_reciprocal50,
            self.prediction_loci_total,
        );
        self.reference_detected_rate_reciprocal50 = ratio(
            self.shared_reference_loci_reciprocal50,
            self.reference_loci_total,
        );
        self.missed_rate_reciprocal50 = ratio(
            self.reference_only_missed_reciprocal50,
            self.reference_loci_total,
        );
        self.shared_prediction_family_agreement_rate = ratio(
            self.shared_prediction_family_agree,
            self.shared_prediction_loci,
        );
        self.shared_reference_family_agreement_rate = ratio(
            self.shared_reference_family_agree,
            self.shared_reference_loci,
        );
    }
}

fn ratio(numerator: usize, denominator: usize) -> Option<f64> {
    (denominator > 0).then_some(numerator as f64 / denominator as f64)
}

/// 机器可读比较汇总。
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ComparisonSummary {
    pub schema_version: String,
    pub evaluation_rule: String,
    pub primary_overlap: String,
    pub matching_unit: String,
    pub sensitivity_overlap: String,
    pub type_rule: String,
    pub result1_source: String,
    pub result2_source: String,
    pub reference_note: String,
    #[serde(flatten)]
    pub overall: ComparisonCounts,
    pub per_sequence: BTreeMap<String, ComparisonCounts>,
}

/// 唯一位点清单行（`comparison.loci.tsv`）。
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ComparisonLocusRow {
    pub arm: String,
    pub locus_id: String,
    pub seqid: String,
    pub start0: u64,
    pub end0: u64,
    pub length_bp: u64,
    pub strand: String,
    pub class: String,
    pub family: String,
    pub complete: bool,
    pub status: String,
    pub reciprocal50_status: String,
    pub overlap_pair_count: usize,
    pub reciprocal50_pair_count: usize,
    pub overlapping_locus_ids: String,
    pub overlapping_families: String,
    pub family_agree_any: bool,
}

/// 主口径重叠对行（`comparison.pairs.tsv`）。
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct ComparisonPairRow {
    pub seqid: String,
    pub result1_id: String,
    pub result2_id: String,
    pub result1_start0: u64,
    pub result1_end0: u64,
    pub result2_start0: u64,
    pub result2_end0: u64,
    pub overlap_bp: u64,
    pub result1_length_bp: u64,
    pub result2_length_bp: u64,
    pub reciprocal50: bool,
    pub family_match: bool,
}

/// 完整比较结果。
#[derive(Debug, Clone, PartialEq)]
pub struct ComparisonOutput {
    pub summary: ComparisonSummary,
    pub loci: Vec<ComparisonLocusRow>,
    pub pairs: Vec<ComparisonPairRow>,
}

/// 从 DNA 最终结果提取 Result1 位点。
pub fn comparison_loci_from_dna(result: &RunResult) -> Vec<ComparisonLocus> {
    result
        .nlrs
        .iter()
        .map(|list| {
            let (start0, end0) = list.span();
            ComparisonLocus {
                arm: ComparisonArm::Result1,
                id: list.name.clone(),
                seqid: list.sequence_name().to_string(),
                start0,
                end0,
                strand: list.strand().symbol(),
                class: list.domain_string(&result.def),
                family: list.family(&result.def).to_string(),
                complete: list.is_complete_nlr(&result.def),
            }
        })
        .collect()
}

/// 从 GFF3 最终结果提取 NLR Result2 基因。
pub fn comparison_loci_from_annotation(result: &AnnotationResult) -> Vec<ComparisonLocus> {
    result
        .records
        .iter()
        .filter(|record| record.arch.is_nlr)
        .map(|record| ComparisonLocus {
            arm: ComparisonArm::Result2,
            id: record.transcript.gene.gene_id.clone(),
            seqid: record.transcript.gene.seqid.clone(),
            start0: record.transcript.gene.start0,
            end0: record.transcript.gene.end0,
            strand: record.transcript.gene.strand.symbol(),
            class: record.arch.class.clone(),
            family: record.arch.family.clone(),
            complete: record.arch.complete,
        })
        .collect()
}

/// 对 DNA 与 GFF3 最终结果执行 Rule V2 对比。
pub fn compare_dna_and_gff3(dna: &RunResult, annotation: &AnnotationResult) -> ComparisonOutput {
    let result1 = comparison_loci_from_dna(dna);
    let result2 = comparison_loci_from_annotation(annotation);
    compare_loci(&result1, &result2)
}

#[derive(Debug, Default, Clone)]
struct LocusAggregate {
    overlap_pair_count: usize,
    reciprocal50_pair_count: usize,
    overlapping_ids: BTreeSet<String>,
    overlapping_families: BTreeSet<String>,
    family_agree_any: bool,
}

/// 对两个位点集合执行唯一多对多匹配。
pub fn compare_loci(
    prediction_input: &[ComparisonLocus],
    reference_input: &[ComparisonLocus],
) -> ComparisonOutput {
    let mut prediction: Vec<ComparisonLocus> = prediction_input.to_vec();
    let mut reference: Vec<ComparisonLocus> = reference_input.to_vec();
    prediction.sort_by(locus_sort_key);
    reference.sort_by(locus_sort_key);

    let mut prediction_by_seq: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    let mut reference_by_seq: BTreeMap<&str, Vec<usize>> = BTreeMap::new();
    for (index, locus) in prediction.iter().enumerate() {
        prediction_by_seq
            .entry(locus.seqid.as_str())
            .or_default()
            .push(index);
    }
    for (index, locus) in reference.iter().enumerate() {
        reference_by_seq
            .entry(locus.seqid.as_str())
            .or_default()
            .push(index);
    }

    let mut pairs = Vec::new();
    let mut prediction_agg = vec![LocusAggregate::default(); prediction.len()];
    let mut reference_agg = vec![LocusAggregate::default(); reference.len()];
    let mut per_sequence = BTreeMap::new();
    let mut overall = ComparisonCounts::new(0, 0, 0, 0, 0, 0, 0, 0, 0);

    let sequence_ids: BTreeSet<&str> = prediction_by_seq
        .keys()
        .chain(reference_by_seq.keys())
        .copied()
        .collect();
    for seqid in sequence_ids {
        let pred_indices = prediction_by_seq
            .get(seqid)
            .map(Vec::as_slice)
            .unwrap_or(&[]);
        let ref_indices = reference_by_seq
            .get(seqid)
            .map(Vec::as_slice)
            .unwrap_or(&[]);

        let mut shared_prediction = BTreeSet::new();
        let mut shared_reference = BTreeSet::new();
        let mut shared_prediction_r50 = BTreeSet::new();
        let mut shared_reference_r50 = BTreeSet::new();
        let mut agreement_prediction = BTreeSet::new();
        let mut agreement_reference = BTreeSet::new();
        let mut sequence_pair_count = 0usize;

        for &pred_index in pred_indices {
            let pred = &prediction[pred_index];
            let pred_len = pred.end0.saturating_sub(pred.start0);
            for &ref_index in ref_indices {
                let reference_locus = &reference[ref_index];
                if reference_locus.start0 >= pred.end0 {
                    break;
                }
                if reference_locus.end0 <= pred.start0 {
                    continue;
                }
                let overlap_bp = pred
                    .end0
                    .min(reference_locus.end0)
                    .saturating_sub(pred.start0.max(reference_locus.start0));
                if overlap_bp < 1 {
                    continue;
                }
                let ref_len = reference_locus.end0.saturating_sub(reference_locus.start0);
                let reciprocal50 = overlaps_reciprocal50(overlap_bp, pred_len, ref_len);
                let family_match = pred.family == reference_locus.family;

                shared_prediction.insert(pred_index);
                shared_reference.insert(ref_index);
                if reciprocal50 {
                    shared_prediction_r50.insert(pred_index);
                    shared_reference_r50.insert(ref_index);
                }
                if family_match {
                    agreement_prediction.insert(pred_index);
                    agreement_reference.insert(ref_index);
                }

                prediction_agg[pred_index].overlap_pair_count += 1;
                prediction_agg[pred_index]
                    .overlapping_ids
                    .insert(reference_locus.id.clone());
                prediction_agg[pred_index]
                    .overlapping_families
                    .insert(reference_locus.family.clone());
                prediction_agg[pred_index].family_agree_any |= family_match;
                if reciprocal50 {
                    prediction_agg[pred_index].reciprocal50_pair_count += 1;
                }

                reference_agg[ref_index].overlap_pair_count += 1;
                reference_agg[ref_index]
                    .overlapping_ids
                    .insert(pred.id.clone());
                reference_agg[ref_index]
                    .overlapping_families
                    .insert(pred.family.clone());
                reference_agg[ref_index].family_agree_any |= family_match;
                if reciprocal50 {
                    reference_agg[ref_index].reciprocal50_pair_count += 1;
                }

                pairs.push(ComparisonPairRow {
                    seqid: seqid.to_string(),
                    result1_id: pred.id.clone(),
                    result2_id: reference_locus.id.clone(),
                    result1_start0: pred.start0,
                    result1_end0: pred.end0,
                    result2_start0: reference_locus.start0,
                    result2_end0: reference_locus.end0,
                    overlap_bp,
                    result1_length_bp: pred_len,
                    result2_length_bp: ref_len,
                    reciprocal50,
                    family_match,
                });
                sequence_pair_count += 1;
            }
        }

        let counts = ComparisonCounts::new(
            pred_indices.len(),
            ref_indices.len(),
            shared_prediction.len(),
            shared_reference.len(),
            sequence_pair_count,
            shared_prediction_r50.len(),
            shared_reference_r50.len(),
            agreement_prediction.len(),
            agreement_reference.len(),
        );
        overall.merge(&counts);
        per_sequence.insert(seqid.to_string(), counts);
    }
    overall.refresh_rates();

    pairs.sort_by(|left, right| {
        (
            &left.seqid,
            left.result1_start0,
            left.result1_end0,
            &left.result1_id,
            left.result2_start0,
            left.result2_end0,
            &left.result2_id,
        )
            .cmp(&(
                &right.seqid,
                right.result1_start0,
                right.result1_end0,
                &right.result1_id,
                right.result2_start0,
                right.result2_end0,
                &right.result2_id,
            ))
    });

    let mut loci = Vec::with_capacity(prediction.len() + reference.len());
    for (index, locus) in prediction.iter().enumerate() {
        let aggregate = &prediction_agg[index];
        loci.push(build_locus_row(
            locus,
            aggregate,
            if aggregate.overlap_pair_count > 0 {
                "shared"
            } else {
                "potential"
            },
            if aggregate.reciprocal50_pair_count > 0 {
                "shared"
            } else {
                "potential"
            },
        ));
    }
    for (index, locus) in reference.iter().enumerate() {
        let aggregate = &reference_agg[index];
        loci.push(build_locus_row(
            locus,
            aggregate,
            if aggregate.overlap_pair_count > 0 {
                "shared"
            } else {
                "missed"
            },
            if aggregate.reciprocal50_pair_count > 0 {
                "shared"
            } else {
                "missed"
            },
        ));
    }
    loci.sort_by(|left, right| {
        (
            &left.arm,
            &left.seqid,
            left.start0,
            left.end0,
            &left.locus_id,
        )
            .cmp(&(
                &right.arm,
                &right.seqid,
                right.start0,
                right.end0,
                &right.locus_id,
            ))
    });

    let summary = ComparisonSummary {
        schema_version: "fastnlr-comparison-v1".to_string(),
        evaluation_rule: "NLR-Locus-Accuracy-Rule-V2".to_string(),
        primary_overlap: "same_seqid_1bp".to_string(),
        matching_unit: "unique_multi_to_many".to_string(),
        sensitivity_overlap: "reciprocal_50pct".to_string(),
        type_rule: "location_only_family_separate".to_string(),
        result1_source: "dna_motif_assembly".to_string(),
        result2_source: "gff3_hmm_longest_cds".to_string(),
        reference_note: "Result2 is an internal GFF3-HMM-derived reference, not an independent experimental gold standard.".to_string(),
        overall,
        per_sequence,
    };

    ComparisonOutput {
        summary,
        loci,
        pairs,
    }
}

fn locus_sort_key(left: &ComparisonLocus, right: &ComparisonLocus) -> std::cmp::Ordering {
    (&left.seqid, left.start0, left.end0, &left.id, left.arm).cmp(&(
        &right.seqid,
        right.start0,
        right.end0,
        &right.id,
        right.arm,
    ))
}

fn overlaps_reciprocal50(overlap_bp: u64, left_len: u64, right_len: u64) -> bool {
    if left_len == 0 || right_len == 0 {
        return false;
    }
    u128::from(overlap_bp) * 2 >= u128::from(left_len)
        && u128::from(overlap_bp) * 2 >= u128::from(right_len)
}

fn build_locus_row(
    locus: &ComparisonLocus,
    aggregate: &LocusAggregate,
    status: &str,
    reciprocal50_status: &str,
) -> ComparisonLocusRow {
    ComparisonLocusRow {
        arm: locus.arm.as_str().to_string(),
        locus_id: locus.id.clone(),
        seqid: locus.seqid.clone(),
        start0: locus.start0,
        end0: locus.end0,
        length_bp: locus.end0.saturating_sub(locus.start0),
        strand: locus.strand.to_string(),
        class: locus.class.clone(),
        family: locus.family.clone(),
        complete: locus.complete,
        status: status.to_string(),
        reciprocal50_status: reciprocal50_status.to_string(),
        overlap_pair_count: aggregate.overlap_pair_count,
        reciprocal50_pair_count: aggregate.reciprocal50_pair_count,
        overlapping_locus_ids: aggregate
            .overlapping_ids
            .iter()
            .cloned()
            .collect::<Vec<_>>()
            .join(";"),
        overlapping_families: aggregate
            .overlapping_families
            .iter()
            .cloned()
            .collect::<Vec<_>>()
            .join(";"),
        family_agree_any: aggregate.family_agree_any,
    }
}

/// 写出比较 JSON、文本摘要、位点清单和重叠对清单。
pub fn write_comparison_outputs(
    output_dir: &Path,
    prefix: &str,
    output: &ComparisonOutput,
) -> std::io::Result<Vec<PathBuf>> {
    std::fs::create_dir_all(output_dir)?;
    let summary_json = output_dir.join(format!("{prefix}.comparison.summary.json"));
    let summary_txt = output_dir.join(format!("{prefix}.comparison.summary.txt"));
    let loci_tsv = output_dir.join(format!("{prefix}.comparison.loci.tsv"));
    let pairs_tsv = output_dir.join(format!("{prefix}.comparison.pairs.tsv"));

    let json = serde_json::to_vec_pretty(&output.summary)
        .map_err(|error| std::io::Error::other(format!("serialize comparison JSON: {error}")))?;
    let mut status_manifest = String::new();
    writeln!(status_manifest, "# FastNLR comparison output files:").unwrap();
    for path in [&summary_json, &summary_txt, &loci_tsv, &pairs_tsv] {
        writeln!(status_manifest, "# {}", path.display()).unwrap();
    }

    let mut summary_text = render_summary_text(&output.summary);
    summary_text.push_str(&status_manifest);
    let loci_text = render_loci_tsv(&output.loci);
    let pairs_text = render_pairs_tsv(&output.pairs);

    // 先完成全部序列化，再连续写盘，避免计算错误留下不完整文件。
    std::fs::write(&summary_json, json)?;
    std::fs::write(&summary_txt, summary_text)?;
    std::fs::write(&loci_tsv, loci_text.as_bytes())?;
    std::fs::write(&pairs_tsv, pairs_text.as_bytes())?;

    Ok(vec![summary_json, summary_txt, loci_tsv, pairs_tsv])
}

fn render_summary_text(summary: &ComparisonSummary) -> String {
    let c = &summary.overall;
    let mut text = String::new();
    writeln!(text, "# Comparison：").unwrap();
    writeln!(text, "# comparison rule\t{}", summary.evaluation_rule).unwrap();
    writeln!(text, "# primary overlap\t{}", summary.primary_overlap).unwrap();
    writeln!(text, "# matching unit\t{}", summary.matching_unit).unwrap();
    writeln!(
        text,
        "# sensitivity overlap\t{}",
        summary.sensitivity_overlap
    )
    .unwrap();
    writeln!(text, "# type rule\t{}", summary.type_rule).unwrap();
    writeln!(
        text,
        "# Result1\tDNA genome-mode loci ({} total)",
        c.prediction_loci_total
    )
    .unwrap();
    writeln!(
        text,
        "# Result2\tGFF3-guided HMM NLR genes ({} total)",
        c.reference_loci_total
    )
    .unwrap();
    writeln!(text, "# reference note\t{}", summary.reference_note).unwrap();
    writeln!(text, "#").unwrap();
    writeln!(
        text,
        "# Primary: same seqid, >=1 bp overlap (strand ignored)"
    )
    .unwrap();
    writeln!(
        text,
        "# Result1 shared\t{} / {} ({})",
        c.shared_prediction_loci,
        c.prediction_loci_total,
        format_ratio(c.prediction_supported_rate)
    )
    .unwrap();
    writeln!(
        text,
        "# Result1-only potential\t{} / {} ({})",
        c.prediction_only_potential,
        c.prediction_loci_total,
        format_ratio(c.potential_rate)
    )
    .unwrap();
    writeln!(
        text,
        "# Result2 shared\t{} / {} ({})",
        c.shared_reference_loci,
        c.reference_loci_total,
        format_ratio(c.reference_detected_rate)
    )
    .unwrap();
    writeln!(
        text,
        "# Result2-only missed\t{} / {} ({})",
        c.reference_only_missed,
        c.reference_loci_total,
        format_ratio(c.missed_rate)
    )
    .unwrap();
    writeln!(text, "# overlapping pairs\t{}", c.shared_overlap_pair_count).unwrap();
    writeln!(text, "#").unwrap();
    writeln!(text, "# Sensitivity: reciprocal 50% coverage").unwrap();
    writeln!(
        text,
        "# Result1 shared (50%)\t{} / {} ({})",
        c.shared_prediction_loci_reciprocal50,
        c.prediction_loci_total,
        format_ratio(c.prediction_supported_rate_reciprocal50)
    )
    .unwrap();
    writeln!(
        text,
        "# Result1-only potential (50%)\t{} / {} ({})",
        c.prediction_only_potential_reciprocal50,
        c.prediction_loci_total,
        format_ratio(c.potential_rate_reciprocal50)
    )
    .unwrap();
    writeln!(
        text,
        "# Result2 shared (50%)\t{} / {} ({})",
        c.shared_reference_loci_reciprocal50,
        c.reference_loci_total,
        format_ratio(c.reference_detected_rate_reciprocal50)
    )
    .unwrap();
    writeln!(
        text,
        "# Result2-only missed (50%)\t{} / {} ({})",
        c.reference_only_missed_reciprocal50,
        c.reference_loci_total,
        format_ratio(c.missed_rate_reciprocal50)
    )
    .unwrap();
    writeln!(text, "#").unwrap();
    writeln!(text, "# Family agreement (primary shared loci)").unwrap();
    writeln!(
        text,
        "# Result1 family agreement\t{} / {} ({})",
        c.shared_prediction_family_agree,
        c.shared_prediction_loci,
        format_ratio(c.shared_prediction_family_agreement_rate)
    )
    .unwrap();
    writeln!(
        text,
        "# Result2 family agreement\t{} / {} ({})",
        c.shared_reference_family_agree,
        c.shared_reference_loci,
        format_ratio(c.shared_reference_family_agreement_rate)
    )
    .unwrap();
    text
}

fn format_ratio(value: Option<f64>) -> String {
    value.map_or_else(|| "NA".to_string(), |ratio| format!("{:.6}", ratio))
}

fn render_loci_tsv(loci: &[ComparisonLocusRow]) -> String {
    let mut out = String::new();
    writeln!(
        out,
        "#arm\tlocus_id\tseqid\tstart0\tend0\tlength_bp\tstrand\tclass\tfamily\tcomplete\tstatus\treciprocal50_status\toverlap_pair_count\treciprocal50_pair_count\toverlapping_locus_ids\toverlapping_families\tfamily_agree_any"
    )
    .unwrap();
    for row in loci {
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.arm,
            row.locus_id,
            row.seqid,
            row.start0,
            row.end0,
            row.length_bp,
            row.strand,
            row.class,
            row.family,
            row.complete,
            row.status,
            row.reciprocal50_status,
            row.overlap_pair_count,
            row.reciprocal50_pair_count,
            row.overlapping_locus_ids,
            row.overlapping_families,
            row.family_agree_any,
        )
        .unwrap();
    }
    out
}

fn render_pairs_tsv(pairs: &[ComparisonPairRow]) -> String {
    let mut out = String::new();
    writeln!(
        out,
        "#seqid\tresult1_id\tresult2_id\tresult1_start0\tresult1_end0\tresult2_start0\tresult2_end0\toverlap_bp\tresult1_length_bp\tresult2_length_bp\treciprocal50\tfamily_match"
    )
    .unwrap();
    for row in pairs {
        writeln!(
            out,
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}",
            row.seqid,
            row.result1_id,
            row.result2_id,
            row.result1_start0,
            row.result1_end0,
            row.result2_start0,
            row.result2_end0,
            row.overlap_bp,
            row.result1_length_bp,
            row.result2_length_bp,
            row.reciprocal50,
            row.family_match,
        )
        .unwrap();
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    fn locus(
        arm: ComparisonArm,
        id: &str,
        seqid: &str,
        start0: u64,
        end0: u64,
        family: &str,
    ) -> ComparisonLocus {
        ComparisonLocus {
            arm,
            id: id.to_string(),
            seqid: seqid.to_string(),
            start0,
            end0,
            strand: '+',
            class: format!("{family}-class"),
            family: family.to_string(),
            complete: true,
        }
    }

    fn s52_inputs() -> (Vec<ComparisonLocus>, Vec<ComparisonLocus>) {
        let prediction = vec![
            locus(ComparisonArm::Result1, "p1", "chr1", 0, 100, "CNL"),
            locus(ComparisonArm::Result1, "p2", "chr1", 100, 150, "TNL"),
            locus(ComparisonArm::Result1, "p3", "chr1", 250, 260, "CNL"),
            locus(ComparisonArm::Result1, "p4", "chr1", 350, 400, "RNL"),
            locus(ComparisonArm::Result1, "p5", "chr1", 400, 401, "TNL"),
            locus(ComparisonArm::Result1, "p6", "chr2", 0, 10, "TNL"),
            locus(ComparisonArm::Result1, "p7", "chr1", 0, 300, "TNL"),
        ];
        let reference = vec![
            locus(ComparisonArm::Result2, "g1", "chr1", 0, 100, "CNL"),
            locus(ComparisonArm::Result2, "g2", "chr1", 200, 300, "RNL"),
            locus(ComparisonArm::Result2, "g3", "chr1", 400, 500, "TNL"),
        ];
        (prediction, reference)
    }

    #[test]
    fn rule_v2_s52_case_counts_unique_loci_and_multi_to_many_pairs() {
        let (prediction, reference) = s52_inputs();
        let output = compare_loci(&prediction, &reference);
        let c = &output.summary.overall;

        assert_eq!(c.prediction_loci_total, 7);
        assert_eq!(c.reference_loci_total, 3);
        assert_eq!(c.shared_prediction_loci, 4);
        assert_eq!(c.shared_reference_loci, 3);
        assert_eq!(c.prediction_only_potential, 3);
        assert_eq!(c.reference_only_missed, 0);
        assert_eq!(c.shared_overlap_pair_count, 5);
        assert_eq!(c.shared_prediction_loci_reciprocal50, 1);
        assert_eq!(c.shared_reference_loci_reciprocal50, 1);
        assert_eq!(c.shared_prediction_family_agree, 2);
        assert_eq!(c.shared_reference_family_agree, 2);
        assert_eq!(output.pairs.len(), 5);
        assert!(output
            .pairs
            .iter()
            .any(|pair| pair.result1_id == "p7" && pair.result2_id == "g1"));
        assert!(output
            .pairs
            .iter()
            .any(|pair| pair.result1_id == "p7" && pair.result2_id == "g2"));
    }

    #[test]
    fn touching_boundaries_and_different_sequences_are_not_shared() {
        let prediction = vec![
            locus(ComparisonArm::Result1, "p1", "chr1", 0, 100, "CNL"),
            locus(ComparisonArm::Result1, "p2", "chr1", 500, 600, "CNL"),
        ];
        let reference = vec![
            locus(ComparisonArm::Result2, "g1", "chr1", 100, 200, "CNL"),
            locus(ComparisonArm::Result2, "g2", "chr2", 500, 600, "CNL"),
        ];
        let output = compare_loci(&prediction, &reference);
        assert_eq!(output.summary.overall.shared_prediction_loci, 0);
        assert_eq!(output.summary.overall.shared_reference_loci, 0);
        assert!(output.pairs.is_empty());
    }

    #[test]
    fn reciprocal50_boundary_uses_exact_coverage() {
        let prediction = vec![locus(ComparisonArm::Result1, "p1", "chr1", 0, 100, "CNL")];
        let reference = vec![
            locus(ComparisonArm::Result2, "g50", "chr1", 50, 150, "CNL"),
            locus(ComparisonArm::Result2, "g49", "chr1", 51, 151, "CNL"),
        ];
        let output = compare_loci(&prediction, &reference);
        let pair_50 = output
            .pairs
            .iter()
            .find(|pair| pair.result2_id == "g50")
            .unwrap();
        let pair_49 = output
            .pairs
            .iter()
            .find(|pair| pair.result2_id == "g49")
            .unwrap();
        assert!(pair_50.reciprocal50);
        assert!(!pair_49.reciprocal50);
        assert_eq!(
            output.summary.overall.shared_prediction_loci_reciprocal50,
            1
        );
        assert_eq!(output.summary.overall.shared_reference_loci_reciprocal50, 1);
    }

    #[test]
    fn empty_inputs_have_null_rates_and_still_serialize() {
        let output = compare_loci(&[], &[]);
        let c = &output.summary.overall;
        assert_eq!(c.prediction_loci_total, 0);
        assert!(c.prediction_supported_rate.is_none());
        assert!(c.potential_rate.is_none());
        assert!(c.reference_detected_rate.is_none());
        assert!(c.missed_rate.is_none());
        let json = serde_json::to_string(&output.summary).unwrap();
        assert!(json.contains("\"prediction_supported_rate\":null"));
    }

    #[test]
    fn per_sequence_counts_sum_to_overall_and_rows_are_deterministic() {
        let (prediction, reference) = s52_inputs();
        let mut pred_reversed = prediction.clone();
        let mut ref_reversed = reference.clone();
        pred_reversed.reverse();
        ref_reversed.reverse();
        let forward = compare_loci(&prediction, &reference);
        let reversed = compare_loci(&pred_reversed, &ref_reversed);
        assert_eq!(forward, reversed);
        assert_eq!(forward.summary.per_sequence.len(), 2);
        assert_eq!(
            forward
                .summary
                .per_sequence
                .values()
                .map(|counts| counts.prediction_loci_total)
                .sum::<usize>(),
            forward.summary.overall.prediction_loci_total
        );
        assert_eq!(
            forward
                .summary
                .per_sequence
                .values()
                .map(|counts| counts.shared_overlap_pair_count)
                .sum::<usize>(),
            forward.summary.overall.shared_overlap_pair_count
        );
        assert!(forward.loci.windows(2).all(|window| {
            (
                &window[0].arm,
                &window[0].seqid,
                window[0].start0,
                window[0].end0,
                &window[0].locus_id,
            ) <= (
                &window[1].arm,
                &window[1].seqid,
                window[1].start0,
                window[1].end0,
                &window[1].locus_id,
            )
        }));
    }

    #[test]
    fn output_files_contain_counts_and_lists() {
        let (prediction, reference) = s52_inputs();
        let output = compare_loci(&prediction, &reference);
        let roundtrip: ComparisonSummary =
            serde_json::from_str(&serde_json::to_string(&output.summary).unwrap()).unwrap();
        assert_eq!(roundtrip, output.summary);
        let tmp = tempfile::TempDir::new().unwrap();
        let paths = write_comparison_outputs(tmp.path(), "genome", &output).unwrap();
        assert_eq!(paths.len(), 4);
        let summary_text =
            std::fs::read_to_string(tmp.path().join("genome.comparison.summary.txt")).unwrap();
        assert!(summary_text.starts_with("# Comparison：\n"));
        let summary =
            std::fs::read_to_string(tmp.path().join("genome.comparison.summary.json")).unwrap();
        let value: serde_json::Value = serde_json::from_str(&summary).unwrap();
        assert_eq!(value["evaluation_rule"], "NLR-Locus-Accuracy-Rule-V2");
        assert_eq!(value["shared_prediction_loci"], 4);
        let loci = std::fs::read_to_string(tmp.path().join("genome.comparison.loci.tsv")).unwrap();
        assert!(loci.starts_with("#arm\tlocus_id"));
        assert!(loci.lines().any(|line| line.starts_with("result1\tp7\t")));
        let pairs =
            std::fs::read_to_string(tmp.path().join("genome.comparison.pairs.tsv")).unwrap();
        assert_eq!(pairs.lines().count(), 6);
    }
}

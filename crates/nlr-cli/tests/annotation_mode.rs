//! GFF3 注释模式端到端测试。

use std::path::{Path, PathBuf};
use std::process::Command;

/// 读取 `nlr-domain` 的真实 NLR fixture 第一条蛋白。
fn fixture_protein() -> String {
    let path =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../nlr-domain/tests/data/nlr_proteins.fa");
    let text = std::fs::read_to_string(path).unwrap();
    let mut sequence = String::new();
    let mut in_first = false;
    for line in text.lines() {
        if line.starts_with('>') {
            if in_first {
                break;
            }
            in_first = true;
            continue;
        }
        if in_first {
            sequence.push_str(line.trim());
        }
    }
    sequence
}

fn backtranslate(protein: &str) -> String {
    protein
        .chars()
        .map(|amino_acid| match amino_acid {
            'A' => "GCT",
            'C' => "TGT",
            'D' => "GAT",
            'E' => "GAA",
            'F' => "TTT",
            'G' => "GGT",
            'H' => "CAT",
            'I' => "ATT",
            'K' => "AAA",
            'L' => "CTG",
            'M' => "ATG",
            'N' => "AAT",
            'P' => "CCT",
            'Q' => "CAA",
            'R' => "CGT",
            'S' => "TCT",
            'T' => "ACT",
            'V' => "GTT",
            'W' => "TGG",
            'Y' => "TAT",
            '*' => "TAA",
            _ => "NNN",
        })
        .collect()
}

fn write_fixture(dir: &Path) -> (PathBuf, PathBuf, usize) {
    let protein = fixture_protein();
    let dna = backtranslate(&protein);
    let codon_count = protein.len();
    let first_codons = (codon_count / 2).max(1);
    let split = first_codons * 3;
    let intron = "GGGGGGGGGGGGGGGGGGGG";
    let genome = format!("{}{}{}", &dna[..split], intron, &dna[split..]);
    let genome_path = dir.join("genome.fa");
    std::fs::write(&genome_path, format!(">chr1\n{genome}\n")).unwrap();

    let second_start = split + intron.len() + 1;
    let gff = format!(
        concat!(
            "##gff-version 3\n",
            "chr1\ttest\tgene\t1\t{genome_len}\t.\t+\t.\tID=g1;Name=RPM1;gene_biotype=protein_coding\n",
            "chr1\ttest\tmRNA\t1\t{genome_len}\t.\t+\t.\tID=t1;Parent=g1;Name=RPM1.1\n",
            "chr1\ttest\tCDS\t1\t{split}\t.\t+\t0\tParent=t1\n",
            "chr1\ttest\tCDS\t{second_start}\t{genome_len}\t.\t+\t0\tParent=t1\n"
        ),
        genome_len = genome.len(),
        split = split,
        second_start = second_start
    );
    let gff_path = dir.join("annotation.gff3");
    std::fs::write(&gff_path, gff).unwrap();
    (genome_path, gff_path, protein.len())
}

fn run_combined(
    genome: &Path,
    gff: &Path,
    output: &Path,
    threads: usize,
    batch: usize,
) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_fastnlr"))
        .args([
            "-i",
            genome.to_str().unwrap(),
            "--gff",
            gff.to_str().unwrap(),
            "-o",
            output.to_str().unwrap(),
            "--plant-class",
            "dicot",
            "-t",
            &threads.to_string(),
            "-n",
            &batch.to_string(),
            "--progress",
            "off",
        ])
        .output()
        .unwrap()
}

#[test]
fn combined_mode_writes_dna_gff3_and_comparison_outputs() {
    let tmp = tempfile::TempDir::new().unwrap();
    let (genome, gff, protein_length) = write_fixture(tmp.path());
    let output = tmp.path().join("out");
    let result = run_combined(&genome, &gff, &output, 2, 1);
    assert!(
        result.status.success(),
        "combined annotation failed: {}",
        String::from_utf8_lossy(&result.stderr)
    );

    for suffix in [
        ".nlr.txt",
        ".nlr.gff",
        ".nlr.bed",
        ".motifs.bed",
        ".loci.fasta",
        ".nbarc.fasta",
        ".stats.tsv",
        ".summary.json",
        ".summary.txt",
    ] {
        assert!(
            output.join(format!("genome{suffix}")).is_file(),
            "missing output genome{suffix}"
        );
    }
    for suffix in [
        ".gff.cds.fasta",
        ".gff.proteins.fasta",
        ".gff.domains.tsv",
        ".gff.genes.tsv",
        ".gff.nlr.tsv",
        ".gff.nlr.gff3",
        ".gff.skipped.tsv",
        ".gff.summary.txt",
        ".gff.summary.json",
    ] {
        assert!(
            output.join(format!("genome{suffix}")).is_file(),
            "missing output genome{suffix}"
        );
    }
    for suffix in [
        ".comparison.summary.json",
        ".comparison.summary.txt",
        ".comparison.loci.tsv",
        ".comparison.pairs.tsv",
    ] {
        assert!(
            output.join(format!("genome{suffix}")).is_file(),
            "missing output genome{suffix}"
        );
    }

    let genes = std::fs::read_to_string(output.join("genome.gff.genes.tsv")).unwrap();
    let row: Vec<&str> = genes
        .lines()
        .find(|line| !line.starts_with('#'))
        .unwrap()
        .split('\t')
        .collect();
    assert_eq!(row.len(), 26);
    assert_eq!(row[0], "g1");
    assert_eq!(row[3], "t1");
    assert_eq!(row[11], protein_length.to_string());
    assert_eq!(row[12], "CC-NBARC-LRR");
    assert_eq!(row[13], "CNL");
    assert_eq!(row[9], "2");
    assert_eq!(row[15], "true");
    assert_eq!(row[16], "false");
    assert_eq!(row[17], "true");
    assert_eq!(row[18], "true");
    assert_eq!(row[19], "true");

    let domains = std::fs::read_to_string(output.join("genome.gff.domains.tsv")).unwrap();
    assert!(domains
        .lines()
        .any(|line| line.contains("PF00931") && line.contains("\ttrue")));
    assert!(!domains.lines().any(|line| line.contains("\tpwm\tmotif_")));
    assert!(domains
        .lines()
        .find(|line| line.contains("PF00931"))
        .is_some_and(|line| line
            .split('\t')
            .nth(12)
            .is_some_and(|value| !value.is_empty())));

    let nlr_gff = std::fs::read_to_string(output.join("genome.gff.nlr.gff3")).unwrap();
    assert!(nlr_gff.contains("\tNLR_gene\t"));
    assert!(nlr_gff.contains("Family=CNL"));
    assert!(nlr_gff.contains("HasCtermLRR=true"));
    assert!(nlr_gff.contains("Complete=true"));

    let comparison: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(output.join("genome.comparison.summary.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(comparison["evaluation_rule"], "NLR-Locus-Accuracy-Rule-V2");
    assert_eq!(comparison["reference_loci_total"], 1);
    let shared_prediction = comparison["shared_prediction_loci"].as_u64().unwrap();
    let prediction_total = comparison["prediction_loci_total"].as_u64().unwrap();
    assert!(shared_prediction <= prediction_total);
    assert_eq!(
        comparison["prediction_only_potential"].as_u64().unwrap(),
        prediction_total - shared_prediction
    );
}

#[test]
fn combined_mode_is_deterministic_across_threads_and_batches() {
    let tmp = tempfile::TempDir::new().unwrap();
    let (genome, gff, _) = write_fixture(tmp.path());
    let single = tmp.path().join("single");
    let parallel = tmp.path().join("parallel");
    assert!(run_combined(&genome, &gff, &single, 1, 1).status.success());
    assert!(run_combined(&genome, &gff, &parallel, 4, 3)
        .status
        .success());
    for suffix in [
        ".nlr.txt",
        ".nlr.bed",
        ".gff.genes.tsv",
        ".gff.domains.tsv",
        ".gff.nlr.gff3",
        ".comparison.loci.tsv",
        ".comparison.pairs.tsv",
    ] {
        assert_eq!(
            std::fs::read(single.join(format!("genome{suffix}"))).unwrap(),
            std::fs::read(parallel.join(format!("genome{suffix}"))).unwrap(),
            "different output for {suffix}"
        );
    }
}

#[test]
fn combined_mode_requires_plant_class_allows_dna_flags_and_requires_gff_for_hmm() {
    let tmp = tempfile::TempDir::new().unwrap();
    let (genome, gff, _) = write_fixture(tmp.path());
    let missing_plant = Command::new(env!("CARGO_BIN_EXE_fastnlr"))
        .args([
            "-i",
            genome.to_str().unwrap(),
            "--gff",
            gff.to_str().unwrap(),
            "-o",
            tmp.path().join("missing-plant").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!missing_plant.status.success());
    assert!(String::from_utf8_lossy(&missing_plant.stderr).contains("--plant-class"));

    let checkpoint = tmp.path().join("ckpt");
    let allowed = Command::new(env!("CARGO_BIN_EXE_fastnlr"))
        .args([
            "-i",
            genome.to_str().unwrap(),
            "--gff",
            gff.to_str().unwrap(),
            "-o",
            tmp.path().join("allowed").to_str().unwrap(),
            "--plant-class",
            "dicot",
            "--checkpoint",
            checkpoint.to_str().unwrap(),
            "--motif-accept-p",
            "0.000001",
            "--motif-prelim-p",
            "0.01",
            "--progress",
            "off",
        ])
        .output()
        .unwrap();
    assert!(
        allowed.status.success(),
        "combined mode should accept DNA flags: {}",
        String::from_utf8_lossy(&allowed.stderr)
    );
    assert!(checkpoint.join("manifest.json").is_file());

    let hmm_without_gff = Command::new(env!("CARGO_BIN_EXE_fastnlr"))
        .args([
            "-i",
            genome.to_str().unwrap(),
            "-o",
            tmp.path().join("out2").to_str().unwrap(),
            "--hmm",
            gff.to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!hmm_without_gff.status.success());
    assert!(String::from_utf8_lossy(&hmm_without_gff.stderr).contains("--gff"));
}

#[test]
fn malformed_gff_falls_back_to_dna_only_success() {
    let tmp = tempfile::TempDir::new().unwrap();
    let (genome, _, _) = write_fixture(tmp.path());
    let bad_gff = tmp.path().join("broken.gff3");
    std::fs::write(&bad_gff, "##gff-version 3\nnot-a-valid-record\n").unwrap();
    let output = tmp.path().join("fallback");
    let result = run_combined(&genome, &bad_gff, &output, 1, 1);
    assert!(
        result.status.success(),
        "GFF3 parse failure should fall back to DNA-only: {}",
        String::from_utf8_lossy(&result.stderr)
    );
    let stderr = String::from_utf8_lossy(&result.stderr);
    assert!(stderr.contains("DNA-only"));
    assert!(output.join("genome.nlr.txt").is_file());
    assert!(output.join("genome.summary.json").is_file());
    assert!(!output.join("genome.gff.summary.json").exists());
    assert!(!output.join("genome.comparison.summary.json").exists());
}

#[test]
fn direct_protein_mode_is_removed() {
    let tmp = tempfile::TempDir::new().unwrap();
    let protein = tmp.path().join("proteins.faa");
    std::fs::write(&protein, ">p1\nMKT\n").unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_fastnlr"))
        .args([
            "--protein",
            "-i",
            protein.to_str().unwrap(),
            "-o",
            tmp.path().join("out").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("--protein"));

    let protein_without_flag = Command::new(env!("CARGO_BIN_EXE_fastnlr"))
        .args([
            "-i",
            protein.to_str().unwrap(),
            "-o",
            tmp.path().join("out2").to_str().unwrap(),
        ])
        .output()
        .unwrap();
    assert!(!protein_without_flag.status.success());
    assert!(String::from_utf8_lossy(&protein_without_flag.stderr).contains("genome FASTA"));
}

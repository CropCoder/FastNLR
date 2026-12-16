/**
 * Shared TypeScript contracts for Tauri commands and desktop state.
 * Author: Jiwen Zhao (https://github.com/CropCoder)
 */
export type InputMode = "genome" | "combined" | "annotation";

export type JobStatus =
  | "Pending"
  | "Running"
  | "Completed"
  | "Failed"
  | "Canceled";

export type JobPhase =
  | "Pending"
  | "ParsingAnnotation"
  | "Scanning"
  | "Writing"
  | "GenomeScanning"
  | "GenomeWriting"
  | "AnnotationParsing"
  | "AnnotationScanning"
  | "AnnotationWriting"
  | "Comparing"
  | "Completed"
  | "Failed"
  | "Canceled";

export type HistoryStatus = JobStatus | "Interrupted";

export interface RuntimeInfo {
  version: string;
  os: string;
  arch: string;
  logicalCpus: number;
}

export interface InputInfo {
  path: string;
  name: string;
  prefix: string;
  sizeBytes: number;
  compressed: boolean;
}

export interface JobSnapshot {
  id: number;
  kind: "Genome" | "Combined" | "Annotation";
  status: JobStatus;
  phase: JobPhase;
  scanned: number;
  estimated_total: number;
  error: string | null;
  warning: string | null;
}

export interface OutputFile {
  name: string;
  path: string;
  sizeBytes: number;
  isDir: boolean;
}

export interface GenomeLocus {
  name: string;
  seq: string;
  start: number;
  end: number;
  strand: string;
  class: string;
  family: string;
  has_stop: boolean;
  motif_count: number;
}

export interface ChromosomeStats {
  motifs: number;
  nlrs: number;
  length?: number;
}

export interface GenomeSummary {
  sequence_count: number;
  assembly_sequence_count?: number;
  motif_sequence_count?: number;
  motif_total: number;
  nlr_total: number;
  per_chromosome: Record<string, ChromosomeStats>;
  motif_counts: Record<string, number>;
  nlr_type_counts: Record<string, number>;
  nlr_family_counts: Record<string, number>;
  loci: GenomeLocus[];
}

export interface AnnotationRecord {
  geneId: string;
  geneName: string;
  geneBiotype: string;
  transcriptId: string;
  transcriptName: string;
  seqid: string;
  geneStart: number;
  geneEnd: number;
  strand: string;
  cdsCount: number;
  cdsLengthBp: number;
  proteinLength: number;
  class: string;
  nterm: string;
  hasNbarc: boolean;
  hasTir: boolean;
  hasLrrAny: boolean;
  hasCtermLrr: boolean;
  complete: boolean;
  isNlr: boolean;
  domainCount: number;
  domains: string;
  family: string;
  internalStopCount: number;
  hasInternalStop: boolean;
  trailingPartialBases: number;
  phaseConsistent: boolean;
}

export interface AnnotationDomain {
  geneId: string;
  transcriptId: string;
  seqid: string;
  strand: string;
  source: string;
  model: string;
  modelName: string;
  category: string;
  proteinStart: number;
  proteinEnd: number;
  cdsStart: number;
  cdsEnd: number;
  genomicStart: number;
  genomicEnd: number;
  genomicSegments: string;
  bitscore: number | null;
  pvalue: number | null;
  passed: boolean;
}

export interface AnnotationSummary {
  proteinsScanned: number;
  nlrTotal: number;
  completeNlrTotal: number;
  genesWithCds: number;
  skippedGenes: number;
  elapsed: string | null;
  modelLabels: string[];
  modelLibraryVersion: string;
  modelCount: number;
  typeCounts: Record<string, number>;
  completeTypeCounts: Record<string, number>;
  familyCounts: Record<string, number>;
  records: AnnotationRecord[];
  domains: AnnotationDomain[];
}

export interface ComparisonCounts {
  prediction_loci_total: number;
  reference_loci_total: number;
  shared_prediction_loci: number;
  shared_reference_loci: number;
  prediction_only_potential: number;
  reference_only_missed: number;
  prediction_supported_rate: number | null;
  potential_rate: number | null;
  reference_detected_rate: number | null;
  missed_rate: number | null;
  shared_overlap_pair_count: number;
  shared_prediction_loci_reciprocal50: number;
  shared_reference_loci_reciprocal50: number;
  prediction_only_potential_reciprocal50: number;
  reference_only_missed_reciprocal50: number;
  prediction_supported_rate_reciprocal50: number | null;
  potential_rate_reciprocal50: number | null;
  reference_detected_rate_reciprocal50: number | null;
  missed_rate_reciprocal50: number | null;
  shared_prediction_family_agree: number;
  shared_reference_family_agree: number;
  shared_prediction_family_agreement_rate: number | null;
  shared_reference_family_agreement_rate: number | null;
}

export interface ComparisonSummary extends ComparisonCounts {
  schema_version: string;
  evaluation_rule: string;
  primary_overlap: string;
  matching_unit: string;
  sensitivity_overlap: string;
  type_rule: string;
  result1_source: string;
  result2_source: string;
  reference_note: string;
  per_sequence: Record<string, ComparisonCounts>;
}

export interface ComparisonLocusRow {
  arm: "result1" | "result2";
  locus_id: string;
  seqid: string;
  start0: number;
  end0: number;
  length_bp: number;
  strand: string;
  class: string;
  family: string;
  complete: boolean;
  status: "shared" | "potential" | "missed";
  reciprocal50_status: "shared" | "potential" | "missed";
  overlap_pair_count: number;
  reciprocal50_pair_count: number;
  overlapping_locus_ids: string;
  overlapping_families: string;
  family_agree_any: boolean;
}

export interface ComparisonPairRow {
  seqid: string;
  result1_id: string;
  result2_id: string;
  result1_start0: number;
  result1_end0: number;
  result2_start0: number;
  result2_end0: number;
  overlap_bp: number;
  result1_length_bp: number;
  result2_length_bp: number;
  reciprocal50: boolean;
  family_match: boolean;
}

export interface ComparisonResults {
  summary: ComparisonSummary;
  loci: ComparisonLocusRow[];
  pairs: ComparisonPairRow[];
}

export interface RunResults {
  mode: InputMode;
  prefix: string;
  outputDir: string;
  outputs: OutputFile[];
  genome: GenomeSummary | null;
  annotation: AnnotationSummary | null;
  comparison: ComparisonResults | null;
  warning: string | null;
}

export interface GenomeDraftFields {
  inputPath: string;
  outputDir: string;
  plantClass: "monocot" | "dicot" | "";
  threads: number;
  flank: number;
  seqsPerThread: number;
  checkpointDir: string;
  motifAcceptP: string;
  motifPrelimP: string;
  tirAcceptP: string;
  flexibleSeed: string;
  noFlexibleSeed: boolean;
  requirePloop: boolean;
  relaxedSeed: string;
  keepPartialLoci: boolean;
  motFile: string;
  storeFile: string;
  motifCategories: string;
  extraSeeds: string;
  extraSignatures: string;
}

export interface GenomeDraft extends GenomeDraftFields {
  mode: "genome";
}

export interface CombinedDraft extends GenomeDraftFields {
  mode: "combined";
  gffPath: string;
  batch: number;
  hmmFiles: string[];
}

/** Read-only compatibility shape for history created before joint mode. */
export interface AnnotationDraft {
  mode: "annotation";
  inputPath: string;
  gffPath: string;
  outputDir: string;
  threads: number;
  batch: number;
  hmmFiles: string[];
}

export type RunDraft = GenomeDraft | CombinedDraft | AnnotationDraft;

export interface AppSettings {
  defaultThreads: number;
  defaultOutputDir: string;
}

export interface RunHistoryEntry {
  id: string;
  mode: InputMode;
  inputPath: string;
  inputName: string;
  outputDir: string;
  prefix: string;
  status: HistoryStatus;
  phase: JobPhase | "Interrupted";
  startedAt: string;
  finishedAt: string | null;
  scanned: number;
  estimatedTotal: number;
  resultCount: number | null;
  error: string | null;
  warning: string | null;
  draft: RunDraft;
}

export interface ActiveRun {
  jobId: number;
  historyId: string;
  mode: InputMode;
  inputName: string;
  prefix: string;
  outputDir: string;
  startedAt: string;
}

export interface PersistedAppState {
  settings: AppSettings;
  history: RunHistoryEntry[];
}

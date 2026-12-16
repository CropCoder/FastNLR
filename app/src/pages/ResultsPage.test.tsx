/**
 * Desktop result loading and table tests.
 * Author: Jiwen Zhao (https://github.com/CropCoder)
 */
import { fireEvent, render, screen, waitFor } from "@testing-library/react";
import { MemoryRouter, Route, Routes } from "react-router-dom";
import { beforeEach, describe, expect, it, vi } from "vitest";
import { ResultsPage } from "./ResultsPage";
import { useAppStore } from "../store/appStore";
import type {
  ComparisonSummary,
  RunHistoryEntry,
  RunResults,
} from "../types";

const loadResults = vi.fn();

vi.mock("../lib/bridge", () => ({
  loadResults: (...args: unknown[]) => loadResults(...args),
  revealPath: vi.fn(),
}));

const entry: RunHistoryEntry = {
  id: "run-1",
  mode: "genome",
  inputPath: "/data/genome.fa",
  inputName: "genome.fa",
  outputDir: "/data/results",
  prefix: "genome",
  status: "Completed",
  phase: "Completed",
  startedAt: "2026-11-09T08:00:00Z",
  finishedAt: "2026-11-09T08:01:00Z",
  scanned: 10,
  estimatedTotal: 10,
  resultCount: 2,
  error: null,
  warning: null,
  draft: {
    mode: "genome",
    inputPath: "/data/genome.fa",
    outputDir: "/data/results",
    plantClass: "dicot",
    threads: 4,
    flank: 2000,
    seqsPerThread: 1000,
    checkpointDir: "",
    motifAcceptP: "0.00001",
    motifPrelimP: "0.0001",
    tirAcceptP: "",
    flexibleSeed: "3",
    noFlexibleSeed: false,
    requirePloop: false,
    relaxedSeed: "",
    keepPartialLoci: false,
    motFile: "",
    storeFile: "",
    motifCategories: "",
    extraSeeds: "",
    extraSignatures: "",
  },
};

const results: RunResults = {
  mode: "genome",
  prefix: "genome",
  outputDir: "/data/results",
  outputs: [
    {
      name: "genome.summary.json",
      path: "/data/results/genome.summary.json",
      sizeBytes: 1024,
      isDir: false,
    },
  ],
  genome: {
    sequence_count: 1,
    motif_total: 9,
    nlr_total: 2,
    per_chromosome: { chr1: { motifs: 9, nlrs: 2, length: 250_000_000 } },
    motif_counts: { "1": 2, "6": 2, "4": 2 },
    nlr_type_counts: { "CC-NBARC-LRR": 2 },
    nlr_family_counts: { CNL: 2 },
    loci: [
      {
        name: "nlr_1",
        seq: "chr1",
        start: 100,
        end: 900,
        strand: "+",
        class: "CC-NBARC-LRR",
        family: "CNL",
        has_stop: false,
        motif_count: 5,
      },
      {
        name: "nlr_2",
        seq: "chr1",
        start: 1200,
        end: 2100,
        strand: "-",
        class: "CC-NBARC-LRR",
        family: "CNL",
        has_stop: false,
        motif_count: 4,
      },
    ],
  },
  annotation: null,
  comparison: null,
  warning: null,
};

if (entry.draft.mode !== "genome") {
  throw new Error("fixture draft must be genome mode");
}
const genomeDraft = entry.draft;

const comparisonSummary: ComparisonSummary = {
  schema_version: "fastnlr-comparison-v1",
  evaluation_rule: "NLR-Locus-Accuracy-Rule-V2",
  primary_overlap: "same_seqid_1bp",
  matching_unit: "unique_multi_to_many",
  sensitivity_overlap: "reciprocal_50pct",
  type_rule: "location_only_family_separate",
  result1_source: "dna_motif_assembly",
  result2_source: "gff3_hmm_longest_cds",
  reference_note:
    "Result2 is an internal GFF3-HMM-derived reference, not an independent experimental gold standard.",
  prediction_loci_total: 2,
  reference_loci_total: 1,
  shared_prediction_loci: 1,
  shared_reference_loci: 1,
  prediction_only_potential: 1,
  reference_only_missed: 0,
  prediction_supported_rate: 0.5,
  potential_rate: 0.5,
  reference_detected_rate: 1,
  missed_rate: 0,
  shared_overlap_pair_count: 1,
  shared_prediction_loci_reciprocal50: 1,
  shared_reference_loci_reciprocal50: 1,
  prediction_only_potential_reciprocal50: 1,
  reference_only_missed_reciprocal50: 0,
  prediction_supported_rate_reciprocal50: 0.5,
  potential_rate_reciprocal50: 0.5,
  reference_detected_rate_reciprocal50: 1,
  missed_rate_reciprocal50: 0,
  shared_prediction_family_agree: 1,
  shared_reference_family_agree: 1,
  shared_prediction_family_agreement_rate: 1,
  shared_reference_family_agreement_rate: 1,
  per_sequence: {},
};

describe("ResultsPage", () => {
  beforeEach(() => {
    loadResults.mockResolvedValue(results);
    useAppStore.setState({
      initialized: true,
      history: [entry],
      activeRun: null,
    });
  });

  it("loads result metrics and switches to the locus table", async () => {
    render(
      <MemoryRouter initialEntries={["/results/run-1"]}>
        <Routes>
          <Route path="/results/:historyId" element={<ResultsPage />} />
        </Routes>
      </MemoryRouter>,
    );

    await waitFor(() => expect(loadResults).toHaveBeenCalled());
    expect(screen.getByText(/2 NLR candidates/i)).toBeInTheDocument();
    expect(
      screen.getByRole("button", { name: /Chromosome map/i }),
    ).toBeInTheDocument();
    fireEvent.click(screen.getByRole("button", { name: /NLR loci/i }));
    expect(await screen.findByText("nlr_1")).toBeInTheDocument();
    expect(screen.getAllByText("chr1").length).toBeGreaterThan(0);
  });

  it("renders GFF3 annotation gene and domain tables", async () => {
    const annotationEntry: RunHistoryEntry = {
      ...entry,
      id: "run-gff",
      mode: "annotation",
      inputName: "genome.fa",
      draft: {
        mode: "annotation",
        inputPath: "/data/genome.fa",
        gffPath: "/data/annotation.gff3",
        outputDir: "/data/results",
        threads: 4,
        batch: 1000,
        hmmFiles: [],
      },
    };
    useAppStore.setState({ history: [annotationEntry] });
    loadResults.mockResolvedValue({
      mode: "annotation",
      prefix: "genome",
      outputDir: "/data/results",
      outputs: [],
      genome: null,
      annotation: {
        proteinsScanned: 1,
        nlrTotal: 1,
        completeNlrTotal: 1,
        genesWithCds: 1,
        skippedGenes: 0,
        elapsed: "1.00s",
        modelLabels: ["PF00931(NB-ARC)"],
        modelLibraryVersion: "FastNLR-Pfam-HMM-23-2026-11-11",
        modelCount: 23,
        typeCounts: { "CC-NBARC-LRR": 1 },
        completeTypeCounts: { "CC-NBARC-LRR": 1 },
        familyCounts: { CNL: 1 },
        records: [
          {
            geneId: "g1",
            geneName: "RPM1",
            geneBiotype: "protein_coding",
            transcriptId: "t1",
            transcriptName: "",
            seqid: "chr1",
            geneStart: 1,
            geneEnd: 100,
            strand: "+",
            cdsCount: 1,
            cdsLengthBp: 90,
            proteinLength: 30,
            class: "CC-NBARC-LRR",
            nterm: "CC",
            hasNbarc: true,
            hasTir: false,
            hasLrrAny: true,
            hasCtermLrr: true,
            complete: true,
            isNlr: true,
            domainCount: 3,
            domains: "PF00931:5-20",
            family: "CNL",
            internalStopCount: 0,
            hasInternalStop: false,
            trailingPartialBases: 0,
            phaseConsistent: true,
          },
        ],
        domains: [
          {
            geneId: "g1",
            transcriptId: "t1",
            seqid: "chr1",
            strand: "+",
            source: "hmm",
            model: "PF00931",
            modelName: "NB-ARC",
            category: "NBARC",
            proteinStart: 5,
            proteinEnd: 20,
            cdsStart: 13,
            cdsEnd: 60,
            genomicStart: 13,
            genomicEnd: 60,
            genomicSegments: "chr1:13-60",
            bitscore: 100,
            pvalue: 1e-20,
            passed: true,
          },
        ],
      },
      comparison: null,
      warning: null,
    });

    render(
      <MemoryRouter initialEntries={["/results/run-gff"]}>
        <Routes>
          <Route path="/results/:historyId" element={<ResultsPage />} />
        </Routes>
      </MemoryRouter>,
    );

    await waitFor(() => expect(loadResults).toHaveBeenCalledWith({
      mode: "annotation",
      outputDir: "/data/results",
      prefix: "genome",
    }));
    expect(screen.getByText("Complete NLR")).toBeInTheDocument();
    expect(screen.getByText(/23 models/i)).toBeInTheDocument();
    fireEvent.click(await screen.findByRole("button", { name: /NLR genes/i }));
    expect(await screen.findByText("g1")).toBeInTheDocument();
    fireEvent.click(screen.getByRole("button", { name: /Domain hits/i }));
    expect(await screen.findByText("PF00931")).toBeInTheDocument();
  });

  it("renders joint DNA/GFF3 comparison metrics and locus/pair lists", async () => {
    const combinedEntry: RunHistoryEntry = {
      ...entry,
      id: "run-combined",
      mode: "combined",
      draft: {
        ...genomeDraft,
        mode: "combined",
        gffPath: "/data/annotation.gff3",
        batch: 250,
        hmmFiles: [],
      },
    };
    useAppStore.setState({ history: [combinedEntry] });
    loadResults.mockResolvedValue({
      ...results,
      mode: "combined",
      annotation: {
        proteinsScanned: 12,
        nlrTotal: 1,
        completeNlrTotal: 1,
        genesWithCds: 12,
        skippedGenes: 0,
        elapsed: "1.20s",
        modelLabels: ["PF00931(NB-ARC)"],
        modelLibraryVersion: "FastNLR-Pfam-HMM-23-2026-11-11",
        modelCount: 23,
        typeCounts: { "CC-NBARC-LRR": 1 },
        completeTypeCounts: { "CC-NBARC-LRR": 1 },
        familyCounts: { CNL: 1 },
        records: [],
        domains: [],
      },
      comparison: {
        summary: comparisonSummary,
        loci: [
          {
            arm: "result1",
            locus_id: "chr1_nlr1",
            seqid: "chr1",
            start0: 100,
            end0: 900,
            length_bp: 800,
            strand: "+",
            class: "CC-NBARC-LRR",
            family: "CNL",
            complete: true,
            status: "shared",
            reciprocal50_status: "shared",
            overlap_pair_count: 1,
            reciprocal50_pair_count: 1,
            overlapping_locus_ids: "g1",
            overlapping_families: "CNL",
            family_agree_any: true,
          },
          {
            arm: "result1",
            locus_id: "chr1_nlr2",
            seqid: "chr1",
            start0: 1200,
            end0: 2100,
            length_bp: 900,
            strand: "-",
            class: "CC-NBARC-LRR",
            family: "CNL",
            complete: true,
            status: "potential",
            reciprocal50_status: "potential",
            overlap_pair_count: 0,
            reciprocal50_pair_count: 0,
            overlapping_locus_ids: "",
            overlapping_families: "",
            family_agree_any: false,
          },
        ],
        pairs: [
          {
            seqid: "chr1",
            result1_id: "chr1_nlr1",
            result2_id: "g1",
            result1_start0: 100,
            result1_end0: 900,
            result2_start0: 120,
            result2_end0: 850,
            overlap_bp: 730,
            result1_length_bp: 800,
            result2_length_bp: 730,
            reciprocal50: true,
            family_match: true,
          },
        ],
      },
      warning: null,
    });

    render(
      <MemoryRouter initialEntries={["/results/run-combined"]}>
        <Routes>
          <Route path="/results/:historyId" element={<ResultsPage />} />
        </Routes>
      </MemoryRouter>,
    );

    await waitFor(() => expect(loadResults).toHaveBeenCalled());
    expect(screen.getByText("DNA + GFF3 comparison")).toBeInTheDocument();
    expect(screen.getByText("Result1 · DNA")).toBeInTheDocument();
    expect(screen.getByText("Shared (1 bp)")).toBeInTheDocument();
    expect(screen.getByRole("button", { name: /Comparison/i })).toBeInTheDocument();

    fireEvent.click(screen.getByRole("button", { name: /Comparison/i }));
    expect(await screen.findByText("chr1_nlr2")).toBeInTheDocument();

    fireEvent.click(screen.getByRole("button", { name: /Overlap pairs/i }));
    expect(await screen.findByText("g1")).toBeInTheDocument();
    expect(screen.getByText("chr1_nlr1")).toBeInTheDocument();
  });

  it("shows a DNA-only fallback warning without comparison tabs", async () => {
    const fallbackWarning =
      "GFF3 stage failed; DNA-only results retained and comparison skipped.";
    const fallbackEntry: RunHistoryEntry = {
      ...entry,
      id: "run-fallback",
      mode: "combined",
      warning: fallbackWarning,
      draft: {
        ...genomeDraft,
        mode: "combined",
        gffPath: "/data/annotation.gff3",
        batch: 250,
        hmmFiles: [],
      },
    };
    useAppStore.setState({ history: [fallbackEntry] });
    loadResults.mockResolvedValue({
      ...results,
      mode: "combined",
      annotation: null,
      comparison: null,
      warning: fallbackWarning,
    });

    render(
      <MemoryRouter initialEntries={["/results/run-fallback"]}>
        <Routes>
          <Route path="/results/:historyId" element={<ResultsPage />} />
        </Routes>
      </MemoryRouter>,
    );

    await waitFor(() => expect(loadResults).toHaveBeenCalled());
    expect(screen.getByText(fallbackWarning)).toBeInTheDocument();
    expect(
      screen.queryByRole("button", { name: /Comparison/i }),
    ).not.toBeInTheDocument();
    expect(screen.getByRole("button", { name: /NLR loci/i })).toBeInTheDocument();
  });
});

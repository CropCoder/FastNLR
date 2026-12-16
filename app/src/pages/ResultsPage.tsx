/**
 * Genome and GFF3 annotation result overview, tables, and output browser.
 * Author: Jiwen Zhao (https://github.com/CropCoder)
 */
import type { ColumnDef } from "@tanstack/react-table";
import {
  AlertCircle,
  Boxes,
  Dna,
  FileJson,
  Files,
  FolderOpen,
  Layers3,
  Map,
  RefreshCw,
  RotateCcw,
  Table2,
  type LucideIcon,
} from "lucide-react";
import { useEffect, useState } from "react";
import { useNavigate, useParams } from "react-router-dom";
import { DataTable } from "../components/DataTable";
import { ChromosomePanorama } from "../components/ChromosomePanorama";
import { DistributionChart } from "../components/DistributionChart";
import { EmptyState } from "../components/EmptyState";
import { MetricCard } from "../components/MetricCard";
import { PageHeader } from "../components/PageHeader";
import { loadResults, revealPath } from "../lib/bridge";
import { formatBytes, formatDate } from "../lib/format";
import { useAppStore } from "../store/appStore";
import type {
  GenomeLocus,
  AnnotationDomain,
  AnnotationRecord,
  ComparisonLocusRow,
  ComparisonPairRow,
  RunResults,
} from "../types";

const locusColumns: ColumnDef<GenomeLocus>[] = [
  { accessorKey: "name", header: "Locus" },
  { accessorKey: "seq", header: "Sequence" },
  {
    accessorKey: "start",
    header: "Start",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  {
    accessorKey: "end",
    header: "End",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  { accessorKey: "strand", header: "Strand" },
  {
    accessorKey: "class",
    header: "Architecture",
    cell: ({ getValue }) => <span className="table-code">{String(getValue())}</span>,
  },
  { accessorKey: "family", header: "Family" },
  { accessorKey: "motif_count", header: "Motifs" },
  {
    accessorKey: "has_stop",
    header: "Stop",
    cell: ({ getValue }) => (getValue() ? "Yes" : "No"),
  },
];

const annotationColumns: ColumnDef<AnnotationRecord>[] = [
  { accessorKey: "geneId", header: "Gene" },
  { accessorKey: "transcriptId", header: "Transcript" },
  { accessorKey: "seqid", header: "Sequence" },
  {
    accessorKey: "geneStart",
    header: "Start",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  {
    accessorKey: "geneEnd",
    header: "End",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  { accessorKey: "strand", header: "Strand" },
  {
    accessorKey: "proteinLength",
    header: "Length",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  {
    accessorKey: "class",
    header: "Architecture",
    cell: ({ getValue }) => <span className="table-code">{String(getValue())}</span>,
  },
  { accessorKey: "family", header: "Family" },
  { accessorKey: "nterm", header: "N-terminus" },
  {
    accessorKey: "complete",
    header: "Complete",
    cell: ({ getValue }) => (getValue() ? "Yes" : "No"),
  },
  {
    accessorKey: "hasCtermLrr",
    header: "C-terminal LRR",
    cell: ({ getValue }) => (getValue() ? "Yes" : "No"),
  },
  { accessorKey: "domainCount", header: "Domains" },
  {
    accessorKey: "domains",
    header: "Domain layout",
    cell: ({ getValue }) => (
      <span className="domain-layout" title={String(getValue())}>
        {String(getValue())}
      </span>
    ),
  },
];

const domainColumns: ColumnDef<AnnotationDomain>[] = [
  { accessorKey: "geneId", header: "Gene" },
  { accessorKey: "transcriptId", header: "Transcript" },
  { accessorKey: "source", header: "Source" },
  {
    accessorKey: "model",
    header: "Model",
    cell: ({ row }) => (
      <span>
        {row.original.model}
        <small className="cell-subtitle">{row.original.modelName}</small>
      </span>
    ),
  },
  { accessorKey: "category", header: "Category" },
  { accessorKey: "proteinStart", header: "Protein start" },
  { accessorKey: "proteinEnd", header: "Protein end" },
  { accessorKey: "genomicStart", header: "Genome start" },
  { accessorKey: "genomicEnd", header: "Genome end" },
  {
    accessorKey: "bitscore",
    header: "Bitscore",
    cell: ({ getValue }) =>
      getValue() == null ? "—" : Number(getValue()).toFixed(1),
  },
  {
    accessorKey: "pvalue",
    header: "p-value",
    cell: ({ getValue }) =>
      getValue() == null ? "—" : Number(getValue()).toExponential(2),
  },
  {
    accessorKey: "passed",
    header: "Passed",
    cell: ({ getValue }) => (
      <span className={`pass-mark ${getValue() ? "yes" : "no"}`}>
        {getValue() ? "Yes" : "No"}
      </span>
    ),
  },
];

const comparisonColumns: ColumnDef<ComparisonLocusRow>[] = [
  {
    accessorKey: "arm",
    header: "Arm",
    cell: ({ getValue }) =>
      getValue() === "result1" ? "Result1 · DNA" : "Result2 · GFF3",
  },
  { accessorKey: "locus_id", header: "Locus / gene" },
  { accessorKey: "seqid", header: "Sequence" },
  {
    accessorKey: "start0",
    header: "Start (0-based)",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  {
    accessorKey: "end0",
    header: "End (0-based)",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  { accessorKey: "strand", header: "Strand" },
  {
    accessorKey: "class",
    header: "Architecture",
    cell: ({ getValue }) => <span className="table-code">{String(getValue())}</span>,
  },
  { accessorKey: "family", header: "Family" },
  {
    accessorKey: "status",
    header: "1 bp status",
    cell: ({ getValue }) => <span className="pass-mark">{String(getValue())}</span>,
  },
  { accessorKey: "reciprocal50_status", header: "50% status" },
  { accessorKey: "overlap_pair_count", header: "Pairs" },
  { accessorKey: "overlapping_locus_ids", header: "Overlapping IDs" },
  {
    accessorKey: "family_agree_any",
    header: "Family agree",
    cell: ({ getValue }) => (getValue() ? "Yes" : "No"),
  },
];

const pairColumns: ColumnDef<ComparisonPairRow>[] = [
  { accessorKey: "seqid", header: "Sequence" },
  { accessorKey: "result1_id", header: "Result1 locus" },
  { accessorKey: "result2_id", header: "Result2 gene" },
  {
    accessorKey: "overlap_bp",
    header: "Overlap bp",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  {
    accessorKey: "result1_start0",
    header: "R1 start",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  {
    accessorKey: "result1_end0",
    header: "R1 end",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  {
    accessorKey: "result2_start0",
    header: "R2 start",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  {
    accessorKey: "result2_end0",
    header: "R2 end",
    cell: ({ getValue }) => Number(getValue()).toLocaleString(),
  },
  {
    accessorKey: "reciprocal50",
    header: "Reciprocal 50%",
    cell: ({ getValue }) => (getValue() ? "Yes" : "No"),
  },
  {
    accessorKey: "family_match",
    header: "Family match",
    cell: ({ getValue }) => (getValue() ? "Yes" : "No"),
  },
];

type ResultTab =
  | "overview"
  | "comparison"
  | "pairs"
  | "panorama"
  | "loci"
  | "genes"
  | "domains"
  | "files";

const resultTabs = (results: RunResults): Array<{
  value: ResultTab;
  label: string;
  icon: LucideIcon;
}> => {
  const tabs: Array<{ value: ResultTab; label: string; icon: LucideIcon }> = [
    { value: "overview", label: "Overview", icon: Layers3 },
  ];
  if (results.comparison) {
    tabs.push(
      { value: "comparison", label: "Comparison", icon: Layers3 },
      { value: "pairs", label: "Overlap pairs", icon: Table2 },
    );
  }
  if (results.genome) {
    tabs.push(
      { value: "panorama", label: "Chromosome map", icon: Map },
      {
        value: "loci",
        label: results.annotation ? "DNA loci" : "NLR loci",
        icon: Table2,
      },
    );
  }
  if (results.annotation) {
    tabs.push(
      {
        value: "genes",
        label: results.genome ? "GFF3 genes" : "NLR genes",
        icon: Table2,
      },
      { value: "domains", label: "Domain hits", icon: Boxes },
    );
  }
  tabs.push({ value: "files", label: "Output files", icon: Files });
  return tabs;
};

function formatRate(value: number | null): string {
  return value == null ? "NA" : `${(value * 100).toFixed(1)}%`;
}

export function ResultsPage() {
  const navigate = useNavigate();
  const { historyId } = useParams();
  const history = useAppStore((state) => state.history);
  const activeRun = useAppStore((state) => state.activeRun);
  const updateHistory = useAppStore((state) => state.updateHistory);
  const setPendingDraft = useAppStore((state) => state.setPendingDraft);
  const setActiveRun = useAppStore((state) => state.setActiveRun);
  const entry = history.find((item) => item.id === historyId);
  const [results, setResults] = useState<RunResults | null>(null);
  const [loading, setLoading] = useState(true);
  const [error, setError] = useState<string | null>(null);
  const [tab, setTab] = useState<ResultTab>("overview");
  const [reloadKey, setReloadKey] = useState(0);

  useEffect(() => {
    if (activeRun?.historyId === historyId) setActiveRun(null);
  }, [activeRun?.historyId, historyId, setActiveRun]);

  useEffect(() => {
    if (!entry) return;
    let disposed = false;
    setLoading(true);
    setError(null);
    void loadResults({
      mode: entry.mode,
      outputDir: entry.outputDir,
      prefix: entry.prefix,
    })
      .then((value) => {
        if (disposed) return;
        setResults(value);
        const count = value.genome?.nlr_total ?? value.annotation?.nlrTotal ?? 0;
        updateHistory(entry.id, { resultCount: count });
      })
      .catch((reason) => {
        if (!disposed) setError(String(reason));
      })
      .finally(() => {
        if (!disposed) setLoading(false);
      });
    return () => {
      disposed = true;
    };
  }, [entry?.id, reloadKey]);

  if (!entry) {
    return (
      <div className="page">
        <PageHeader
          eyebrow="Results"
          title="Run record not found"
          description="The local history record may have been removed."
        />
        <section className="panel">
          <EmptyState
            icon={<AlertCircle size={30} />}
            title="No matching run"
            description="Choose a completed run from History."
            action={
              <button className="btn primary" onClick={() => navigate("/history")}>
                Open History
              </button>
            }
          />
        </section>
      </div>
    );
  }

  if (loading) {
    return (
      <div className="page">
        <PageHeader
          eyebrow="Results"
          title={entry.inputName}
          description="Loading the machine-readable result set..."
        />
        <div className="result-skeleton">
          <div />
          <div />
          <div />
        </div>
      </div>
    );
  }

  if (error || !results) {
    return (
      <div className="page">
        <PageHeader
          eyebrow="Results"
          title={entry.inputName}
          description={`Output directory: ${entry.outputDir}`}
        />
        <section className="panel">
          <EmptyState
            icon={<AlertCircle size={30} />}
            title="Results could not be loaded"
            description={error || "The generated summary files are missing or incomplete."}
            action={
              <div className="inline-actions">
                <button className="btn secondary" onClick={() => setReloadKey((value) => value + 1)}>
                  <RefreshCw size={16} />
                  Retry
                </button>
                <button className="btn ghost" onClick={() => void revealPath(entry.outputDir)}>
                  <FolderOpen size={16} />
                  Open folder
                </button>
              </div>
            }
          />
        </section>
      </div>
    );
  }

  const genome = results.genome;
  const annotation = results.annotation;
  const comparison = results.comparison;
  const warning = results.warning ?? entry.warning;
  const resultCount = genome?.nlr_total ?? annotation?.nlrTotal ?? 0;
  const headerEyebrow =
    entry.mode === "genome"
      ? "Genome results"
      : entry.mode === "combined"
        ? "DNA + GFF3 comparison"
        : "Legacy GFF3 annotation";
  const headerDescription =
    entry.mode === "combined"
      ? `DNA ${genome?.nlr_total ?? 0} · GFF3 ${annotation?.nlrTotal ?? 0} · shared ${
          comparison?.summary.shared_prediction_loci ?? 0
        } · completed ${formatDate(entry.finishedAt || entry.startedAt)}`
      : `${resultCount.toLocaleString()} NLR candidates · completed ${formatDate(entry.finishedAt || entry.startedAt)}`;
  const chromosomeNlrs = genome
    ? Object.fromEntries(
        Object.entries(genome.per_chromosome)
          .map(([name, value]) => [name, value.nlrs] as const)
          .sort((left, right) => right[1] - left[1])
          .slice(0, 20),
      )
    : {};

  return (
    <div className="page results-page">
      <PageHeader
        eyebrow={headerEyebrow}
        title={entry.inputName}
        description={headerDescription}
        actions={
          <div className="inline-actions">
            <button className="btn secondary" onClick={() => void revealPath(entry.outputDir)}>
              <FolderOpen size={16} />
              Open output folder
            </button>
            <button
              className="btn ghost"
              onClick={() => {
                setPendingDraft(entry.draft);
                navigate("/new");
              }}
            >
              <RotateCcw size={16} />
              Run again
            </button>
          </div>
        }
      />

      {warning ? <div className="alert warning">{warning}</div> : null}

      <nav className="tab-bar" aria-label="Result views">
        {resultTabs(results).map(({ value, label, icon: Icon }) => (
          <button
            key={value}
            type="button"
            className={tab === value ? "active" : ""}
            onClick={() => setTab(value as ResultTab)}
            title={label}
          >
            <Icon size={16} />
            {label}
          </button>
        ))}
      </nav>

      {tab === "overview" ? (
        <>
          {comparison ? (
            <div className="metrics-grid comparison-overview-grid">
              <MetricCard
                label="Result1 · DNA"
                value={comparison.summary.prediction_loci_total.toLocaleString()}
                detail="six-frame motif loci"
                icon={<Dna size={19} />}
                accent="mint"
              />
              <MetricCard
                label="Result2 · GFF3"
                value={comparison.summary.reference_loci_total.toLocaleString()}
                detail="HMM-confirmed NLR genes"
                icon={<Layers3 size={19} />}
                accent="iris"
              />
              <MetricCard
                label="Shared (1 bp)"
                value={comparison.summary.shared_prediction_loci.toLocaleString()}
                detail={`${formatRate(comparison.summary.prediction_supported_rate)} of Result1`}
                icon={<Boxes size={19} />}
                accent="sun"
              />
              <MetricCard
                label="Result1-only"
                value={comparison.summary.prediction_only_potential.toLocaleString()}
                detail={`${formatRate(comparison.summary.potential_rate)} potential`}
                icon={<Table2 size={19} />}
                accent="coral"
              />
              <MetricCard
                label="Result2-only"
                value={comparison.summary.reference_only_missed.toLocaleString()}
                detail={`${formatRate(comparison.summary.missed_rate)} missed`}
                icon={<AlertCircle size={19} />}
                accent="coral"
              />
            </div>
          ) : genome ? (
            <div className="metrics-grid">
              <MetricCard
                label="NLR candidates"
                value={resultCount.toLocaleString()}
                detail="assembled loci"
                icon={<Dna size={19} />}
                accent="mint"
              />
              <MetricCard
                label="Motif hits"
                value={genome.motif_total.toLocaleString()}
                detail="accepted sequence motifs"
                icon={<Layers3 size={19} />}
                accent="iris"
              />
              <MetricCard
                label="Sequences"
                value={genome.sequence_count.toLocaleString()}
                detail="chromosomes and contigs"
                icon={<Table2 size={19} />}
                accent="sun"
              />
              <MetricCard
                label="Families"
                value={Object.keys(genome.nlr_family_counts).length}
                detail="NLR family classes"
                icon={<Boxes size={19} />}
                accent="coral"
              />
            </div>
          ) : annotation ? (
            <div className="metrics-grid">
              <MetricCard
                label="NLR candidates"
                value={resultCount.toLocaleString()}
                detail="classified NLR genes"
                icon={<Dna size={19} />}
                accent="mint"
              />
              <MetricCard
                label="Complete NLR"
                value={annotation.completeNlrTotal.toLocaleString()}
                detail="NB-ARC plus C-terminal LRR"
                icon={<Boxes size={19} />}
                accent="sun"
              />
              <MetricCard
                label="Genes translated"
                value={annotation.proteinsScanned.toLocaleString()}
                detail="longest CDS transcript per gene"
                icon={<Layers3 size={19} />}
                accent="iris"
              />
              <MetricCard
                label="Elapsed"
                value={annotation.elapsed ?? "—"}
                detail={`${annotation.modelCount ?? annotation.modelLabels.length} models · ${
                  annotation.modelLibraryVersion || "unknown library"
                }`}
                icon={<RefreshCw size={19} />}
                accent="coral"
              />
            </div>
          ) : null}

          {comparison ? (
            <div className="metrics-grid comparison-rates-grid">
              <MetricCard
                label="Result2 detected"
                value={formatRate(comparison.summary.reference_detected_rate)}
                detail={`${comparison.summary.shared_reference_loci} / ${comparison.summary.reference_loci_total} shared`}
                icon={<Layers3 size={19} />}
                accent="iris"
              />
              <MetricCard
                label="Reciprocal 50%"
                value={`${comparison.summary.shared_prediction_loci_reciprocal50} / ${comparison.summary.prediction_loci_total}`}
                detail={`${formatRate(
                  comparison.summary.prediction_supported_rate_reciprocal50,
                )} of Result1`}
                icon={<Boxes size={19} />}
                accent="sun"
              />
              <MetricCard
                label="Family agreement · R1"
                value={formatRate(
                  comparison.summary.shared_prediction_family_agreement_rate,
                )}
                detail={`${comparison.summary.shared_prediction_family_agree} / ${comparison.summary.shared_prediction_loci}`}
                icon={<RefreshCw size={19} />}
                accent="mint"
              />
              <MetricCard
                label="Family agreement · R2"
                value={formatRate(
                  comparison.summary.shared_reference_family_agreement_rate,
                )}
                detail={`${comparison.summary.shared_reference_family_agree} / ${comparison.summary.shared_reference_loci}`}
                icon={<RefreshCw size={19} />}
                accent="coral"
              />
            </div>
          ) : null}

          <div className="charts-grid">
            {genome ? (
              <DistributionChart
                title={annotation ? "DNA families" : "NLR families"}
                subtitle="Biological family classification"
                values={genome.nlr_family_counts}
              />
            ) : null}
            {annotation ? (
              <DistributionChart
                title={genome ? "GFF3 families" : "NLR families"}
                subtitle="Biological family classification"
                values={annotation.familyCounts}
              />
            ) : null}
            <DistributionChart
              title="Domain architectures"
              subtitle="Detected domain combinations"
              values={annotation?.typeCounts ?? genome?.nlr_type_counts ?? {}}
            />
            {comparison ? (
              <DistributionChart
                title="Comparison outcome"
                subtitle="Unique loci under 1 bp primary matching"
                values={{
                  "Shared Result1": comparison.summary.shared_prediction_loci,
                  "Result1-only": comparison.summary.prediction_only_potential,
                  "Shared Result2": comparison.summary.shared_reference_loci,
                  "Result2-only": comparison.summary.reference_only_missed,
                }}
              />
            ) : null}
            {genome ? (
              <DistributionChart
                title="DNA loci by sequence"
                subtitle="Top chromosomes and contigs"
                values={chromosomeNlrs}
                horizontal
              />
            ) : null}
            {!genome && annotation ? (
              <article className="panel chart-card result-summary-card">
                <div className="chart-heading">
                  <div>
                    <h3>Domain model set</h3>
                    <p>Models used for GFF3-guided protein classification</p>
                  </div>
                </div>
                <div className="model-tags">
                  {annotation.modelLabels.map((label) => (
                    <span key={label}>{label}</span>
                  ))}
                </div>
              </article>
            ) : null}
          </div>
        </>
      ) : null}

      {tab === "panorama" && genome ? (
        <section className="panel panorama-panel">
          <div className="section-heading panorama-section-heading">
            <span className="section-number">02</span>
            <div>
              <h2>Chromosome panorama</h2>
              <p>
                Physical NLR distribution across assembled chromosomes and contigs.
                Density curves use a smoothed kernel over locus midpoints.
              </p>
            </div>
          </div>
          <ChromosomePanorama
            chromosomes={genome.per_chromosome}
            loci={genome.loci}
          />
        </section>
      ) : null}

      {tab === "comparison" && comparison ? (
        <>
          <div className="metrics-grid comparison-rates-grid">
            <MetricCard
              label="Result1 shared"
              value={`${comparison.summary.shared_prediction_loci} / ${comparison.summary.prediction_loci_total}`}
              detail={formatRate(comparison.summary.prediction_supported_rate)}
              icon={<Layers3 size={19} />}
              accent="mint"
            />
            <MetricCard
              label="Result1-only potential"
              value={`${comparison.summary.prediction_only_potential} / ${comparison.summary.prediction_loci_total}`}
              detail={formatRate(comparison.summary.potential_rate)}
              icon={<Table2 size={19} />}
              accent="sun"
            />
            <MetricCard
              label="Result2 shared"
              value={`${comparison.summary.shared_reference_loci} / ${comparison.summary.reference_loci_total}`}
              detail={formatRate(comparison.summary.reference_detected_rate)}
              icon={<Boxes size={19} />}
              accent="iris"
            />
            <MetricCard
              label="Result2-only missed"
              value={`${comparison.summary.reference_only_missed} / ${comparison.summary.reference_loci_total}`}
              detail={formatRate(comparison.summary.missed_rate)}
              icon={<AlertCircle size={19} />}
              accent="coral"
            />
          </div>
          <div className="alert info">{comparison.summary.reference_note}</div>
          <section className="panel table-panel">
            <div className="section-heading">
              <span className="section-number">03</span>
              <div>
                <h2>Unique locus comparison</h2>
                <p>
                  {comparison.summary.evaluation_rule}: same sequence, at least 1 bp overlap.
                  Reciprocal 50% coverage and family agreement are reported separately.
                </p>
              </div>
            </div>
            <DataTable
              data={comparison.loci}
              columns={comparisonColumns}
              searchPlaceholder="Filter by arm, locus, sequence, family, or status"
            />
          </section>
        </>
      ) : null}

      {tab === "pairs" && comparison ? (
        <section className="panel table-panel">
          <div className="section-heading">
            <span className="section-number">03</span>
            <div>
              <h2>Overlap pairs</h2>
              <p>
                Multi-to-many pairs under the primary 1 bp rule. Unique-locus totals are never
                expanded from this table.
              </p>
            </div>
          </div>
          <DataTable
            data={comparison.pairs}
            columns={pairColumns}
            searchPlaceholder="Filter by sequence, locus, gene, or match status"
          />
        </section>
      ) : null}

      {tab === "loci" ? (
        <section className="panel table-panel">
          <div className="section-heading">
            <span className="section-number">03</span>
            <div>
              <h2>{annotation ? "DNA assembled NLR loci" : "Assembled NLR loci"}</h2>
              <p>Sort and filter the complete DNA result table.</p>
            </div>
          </div>
          {genome ? (
            <DataTable
              data={genome.loci}
              columns={locusColumns}
              searchPlaceholder="Filter by locus, sequence, family, or architecture"
            />
          ) : null}
        </section>
      ) : null}

      {tab === "genes" && annotation ? (
        <section className="panel table-panel">
          <div className="section-heading">
            <span className="section-number">03</span>
            <div>
              <h2>{genome ? "GFF3 classified NLR genes" : "Classified NLR genes"}</h2>
              <p>Sort and filter the complete GFF3-guided result table.</p>
            </div>
          </div>
          <DataTable
            data={annotation.records}
            columns={annotationColumns}
            searchPlaceholder="Filter by gene, transcript, family, or architecture"
          />
        </section>
      ) : null}

      {tab === "domains" && annotation ? (
        <section className="panel table-panel">
          <div className="section-heading">
            <span className="section-number">03</span>
            <div>
              <h2>Domain evidence</h2>
              <p>Passed and failed HMM hits with protein, CDS, and genomic coordinates.</p>
            </div>
          </div>
          <DataTable
            data={annotation.domains}
            columns={domainColumns}
            searchPlaceholder="Filter by gene, transcript, model, category, or source"
          />
        </section>
      ) : null}

      {tab === "files" ? (
        <section className="panel files-panel">
          <div className="section-heading">
            <span className="section-number">04</span>
            <div>
              <h2>Generated files</h2>
              <p>Open individual outputs or reveal the complete result directory.</p>
            </div>
          </div>
          <div className="output-file-list">
            {results.outputs.map((file) => (
              <button
                className="output-file"
                key={file.path}
                onClick={() => void revealPath(file.path)}
              >
                <span className="file-icon">
                  {file.name.endsWith(".json") ? <FileJson size={19} /> : <Files size={19} />}
                </span>
                <span>
                  <strong>{file.name}</strong>
                  <small title={file.path}>{file.path}</small>
                </span>
                <span>{file.isDir ? "Folder" : formatBytes(file.sizeBytes)}</span>
              </button>
            ))}
          </div>
        </section>
      ) : null}
    </div>
  );
}

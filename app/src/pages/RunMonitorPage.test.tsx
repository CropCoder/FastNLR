/**
 * Joint-run monitor tests.
 * Author: Jiwen Zhao (https://github.com/CropCoder)
 */
import { render, screen } from "@testing-library/react";
import { MemoryRouter } from "react-router-dom";
import { beforeEach, describe, expect, it, vi } from "vitest";
import { RunMonitorPage } from "./RunMonitorPage";
import { useAppStore } from "../store/appStore";

vi.mock("../lib/bridge", () => ({
  cancelJob: vi.fn(),
}));

describe("RunMonitorPage", () => {
  beforeEach(() => {
    useAppStore.setState({
      initialized: true,
      activeRun: {
        jobId: 7,
        historyId: "run-joint",
        mode: "combined",
        inputName: "genome.fa",
        prefix: "genome",
        outputDir: "/data/results",
        startedAt: new Date().toISOString(),
      },
      history: [
        {
          id: "run-joint",
          mode: "combined",
          inputPath: "/data/genome.fa",
          inputName: "genome.fa",
          outputDir: "/data/results",
          prefix: "genome",
          status: "Running",
          phase: "AnnotationScanning",
          startedAt: new Date().toISOString(),
          finishedAt: null,
          scanned: 25,
          estimatedTotal: 100,
          resultCount: null,
          error: null,
          warning: null,
          draft: {
            mode: "combined",
            inputPath: "/data/genome.fa",
            gffPath: "/data/annotation.gff3",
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
            batch: 250,
            hmmFiles: [],
          },
        },
      ],
    });
  });

  it("shows all joint-run phases and gene-level progress", () => {
    render(
      <MemoryRouter>
        <RunMonitorPage />
      </MemoryRouter>,
    );

    expect(screen.getAllByText("AnnotationScanning").length).toBeGreaterThan(0);
    expect(
      screen.getByText(/25 genes processed of approximately 100/i),
    ).toBeInTheDocument();
    expect(screen.getByText("GenomeScanning")).toBeInTheDocument();
    expect(screen.getByText("GenomeWriting")).toBeInTheDocument();
    expect(screen.getByText("AnnotationParsing")).toBeInTheDocument();
    expect(screen.getByText("Comparing")).toBeInTheDocument();
    expect(screen.getByText("DNA + GFF3 joint analysis writing to /data/results")).toBeInTheDocument();
  });
});

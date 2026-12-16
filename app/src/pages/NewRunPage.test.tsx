/**
 * Annotation form behavior tests.
 * Author: Jiwen Zhao (https://github.com/CropCoder)
 */
import { fireEvent, render, screen } from "@testing-library/react";
import { MemoryRouter } from "react-router-dom";
import { beforeEach, describe, expect, it, vi } from "vitest";
import { NewRunPage, newRunTestHelpers } from "./NewRunPage";
import { useAppStore } from "../store/appStore";

vi.mock("../lib/bridge", () => ({
  inspectInput: vi.fn(),
  listenForFileDrop: vi.fn().mockResolvedValue(() => undefined),
  pickDirectory: vi.fn(),
  pickGenome: vi.fn(),
  pickGff: vi.fn(),
  pickFiles: vi.fn(),
  hasExistingResults: vi.fn(),
  startRun: vi.fn(),
}));

describe("NewRunPage", () => {
  beforeEach(() => {
    useAppStore.setState({
      initialized: true,
      runtime: {
        version: "2.1.0",
        os: "linux",
        arch: "x86_64",
        logicalCpus: 8,
      },
      settings: { defaultThreads: 8, defaultOutputDir: "" },
      history: [],
      activeRun: null,
      pendingDraft: null,
    });
  });

  it("reveals GFF3 annotation controls when a GFF path is supplied", () => {
    render(
      <MemoryRouter>
        <NewRunPage />
      </MemoryRouter>,
    );

    expect(screen.getByText("Launch a new NLR analysis")).toBeInTheDocument();
    fireEvent.change(screen.getByLabelText(/GFF3 annotation/i), {
      target: { value: "/data/annotation.gff3" },
    });
    fireEvent.click(screen.getByRole("button", { name: /Advanced parameters/i }));

    expect(screen.getByText("Custom HMM files")).toBeInTheDocument();
    expect(screen.getByText("Keep partial loci")).toBeInTheDocument();
    expect(screen.getByLabelText(/Plant class/i)).toBeInTheDocument();
    expect(screen.getByText("DNA + GFF3 joint annotation")).toBeInTheDocument();
  });

  it("maps genome form values to the backend draft contract", () => {
    const values = {
      ...newRunTestHelpers.baseDefaults(),
      inputPath: "/data/genome.fa",
      outputDir: "/data/results",
      plantClass: "dicot" as const,
      threads: 8,
      motifCategories: "21=CC",
      extraSeeds: "21,4",
    };
    const draft = newRunTestHelpers.formToDraft(values);
    expect(draft.mode).toBe("genome");
    if (draft.mode === "genome") {
      expect(draft.inputPath).toBe("/data/genome.fa");
      expect(draft.plantClass).toBe("dicot");
      expect(draft.threads).toBe(8);
      expect(draft.extraSeeds).toBe("21,4");
    }
  });

  it("rejects a TIR probability looser than motif acceptance", () => {
    const values = {
      ...newRunTestHelpers.baseDefaults(),
      inputPath: "/data/genome.fa",
      outputDir: "/data/results",
      plantClass: "dicot" as const,
      motifAcceptP: "0.000001",
      motifPrelimP: "0.00001",
      tirAcceptP: "0.00001",
    };
    const result = newRunTestHelpers.formSchema.safeParse(values);
    expect(result.success).toBe(false);
    if (!result.success) {
      expect(
        result.error.issues.some((issue) => issue.path[0] === "tirAcceptP"),
      ).toBe(true);
    }
  });

  it("maps optional GFF3 form values to the combined draft contract", () => {
    const values = {
      ...newRunTestHelpers.baseDefaults(),
      inputPath: "/data/genome.fa",
      gffPath: "/data/annotation.gff3",
      outputDir: "/data/results",
      plantClass: "dicot" as const,
      threads: 8,
      batch: 250,
      hmmFiles: ["/data/custom.hmm"],
    };
    const draft = newRunTestHelpers.formToDraft(values);
    expect(draft.mode).toBe("combined");
    if (draft.mode === "combined") {
      expect(draft.inputPath).toBe("/data/genome.fa");
      expect(draft.gffPath).toBe("/data/annotation.gff3");
      expect(draft.plantClass).toBe("dicot");
      expect(draft.batch).toBe(250);
      expect(draft.hmmFiles).toEqual(["/data/custom.hmm"]);
      expect(draft.flank).toBe(2000);
    }
  });

  it("requires plant class when GFF3 is supplied", () => {
    const result = newRunTestHelpers.formSchema.safeParse({
      ...newRunTestHelpers.baseDefaults(),
      inputPath: "/data/genome.fa",
      gffPath: "/data/annotation.gff3",
      outputDir: "/data/results",
      plantClass: "",
    });
    expect(result.success).toBe(false);
    if (!result.success) {
      expect(result.error.issues.some((issue) => issue.path[0] === "plantClass")).toBe(
        true,
      );
    }
  });

  it("converts legacy GFF3 drafts to a joint form that requires plant class", () => {
    const form = newRunTestHelpers.draftToForm({
      mode: "annotation",
      inputPath: "/data/genome.fa",
      gffPath: "/data/annotation.gff3",
      outputDir: "/data/results",
      threads: 4,
      batch: 250,
      hmmFiles: [],
    });
    expect(form.gffPath).toBe("/data/annotation.gff3");
    expect(form.plantClass).toBe("");
    expect(newRunTestHelpers.formSchema.safeParse(form).success).toBe(false);
  });
});

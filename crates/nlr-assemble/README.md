# nlr-assemble

> Three-step assembly plus redundancy absorption for motif hits.

`nlr-assemble` turns a flat, coordinate-sorted list of motif hits on one contig into named NLR
loci. It implements the `findSeeds → mergeSeeds → elongate` algorithm: find the motif
combinations that are diagnostic for an NLR, merge compatible seeds that describe the same
gene, then extend both ends along the translation direction while the domain order stays
consistent. Forward- and reverse-strand hits are assembled independently, so motifs from
opposite strands can never share a seed or locus. A final post-processing stage absorbs fully
nested loci and short trailing NB-ARC segments that arise from tandem-repeat structures.

The crate depends only on `nlr-core`; it performs no I/O and is fully deterministic.

## Position in the workspace

| | |
|---|---|
| Layer | 3 |
| Depends on | `nlr-core` |
| Used by | `nlr-cli` |
| Input | all motif hits of a single contig |
| Output | named `MotifList` values, one per locus |

## Algorithm

### Step 1 — `find_seeds`

Walk the sorted hits and accumulate a candidate motif-id sequence while consecutive hits stay
within `distance_within_motif_combination`. After each extension the sequence is tested against
the seeding strategy:

| Mode | Trigger |
|---|---|
| exact | the id sequence matches one of `SEED_COMBINATIONS`; this is the fallback when flexible seeding is disabled |
| relaxed (`--relaxed-seed n`) | a consecutive run containing at least `n` NB-ARC motifs |
| flexible (CLI default, `n = 3`) | at least `n` NB-ARC motifs appear in strictly increasing rank order (optionally requiring the P-loop); combined with exact matches |

The first match closes the seed and the walk resumes from the next hit.

### Step 2 — `merge_seeds`

Seeds are sorted and then merged pairwise while `MotifList::can_be_merged_with` holds: same
strand, at least one of the four `dna_start` endpoint combinations within
`distance_between_motif_combinations`, and a monotonically non-decreasing rank order once the
combined list is deduplicated and sorted (LRR motifs may tie). Merging is what collapses
multiple seeds belonging to the same gene into a single locus.

### Step 3 — `elongate`

Each merged seed grows outward from its first and last motif while the next hit is within
`distance_for_elongating` and continues the domain order:

- forward direction: `rank(candidate) < rank(current first motif)`;
- reverse direction: `rank(candidate) > rank(current last motif)`, or equal rank for an LRR motif.

A motif containing a stop codon is only admitted when it is an NB-ARC motif. Every motif
consumed by a locus is recorded in a `used` set keyed by `(id, dna_start)`, and a seed whose
motifs have already been used is skipped, so a hit belongs to at most one locus.

### Step 4 — `absorb_redundant_loci`

After elongation, a same-strand locus fully nested inside another is merged into the outer locus.
A downstream locus containing only NB-ARC/linker/unknown motifs is merged into an upstream locus
ending in LRR when it lies within the elongation distance. The outer locus boundaries are retained.

### Naming

Candidate loci are sorted in the crate-wide translation-direction order before naming, and each
receives `{seq_id}_nlr{N}` with `N` starting at 1. Naming is therefore stable across runs and
independent of thread scheduling.

## Public API

| Item | Description |
|---|---|
| `AssembleParams` | tuning parameters, see below |
| `assemble(seq_id, motifs, params, def) -> Vec<MotifList>` | runs assembly, redundancy absorption and naming, then returns the loci |

### `AssembleParams`

| Field | Default | Meaning |
|---|---|---|
| `distance_within_motif_combination` | 500 | maximum difference between adjacent motif `dna_start` values inside one seed |
| `distance_for_elongating` | 2 500 | maximum `dna_start` difference while extending a seed |
| `distance_between_motif_combinations` | 10 000 | maximum `dna_start` difference for merging two seeds |
| `relaxed_seed_min_nbarc` | `None` | enables relaxed seeding with the given NB-ARC count |

## Example

```rust
use nlr_assemble::{assemble, AssembleParams};
use nlr_core::AnnotatorSignatureDefinition;

let def = AnnotatorSignatureDefinition::new();
let params = AssembleParams::default();

let loci = assemble("chr1", motifs, &params, &def);
for locus in &loci {
    println!("{} {}..{}", locus.name, locus.span().0, locus.span().1);
}
```

## Guarantees

- **Determinism.** The input is sorted on entry and every intermediate vector is sorted before
  iteration, so identical input always yields identical locus names and contents.
- **Single-strand loci.** Seeding and elongation operate on one strand at a time; every emitted
  locus contains motifs from exactly one strand.
- **No double assignment.** The `(id, dna_start)` used-set prevents a motif from being claimed by
  two loci on the same strand.
- **No implicit library assumptions.** All rank/category/seed rules come from
  `AnnotatorSignatureDefinition`, so external motif libraries change behaviour through the
  definition rather than through this crate.

## Performance notes

Assembly is linear-ish in the number of hits per contig, with a quadratic component in
`merge_seeds` (seeds are merged from the front of a sorted vector). Contigs are independent, and
`nlr-cli` assembles them in parallel.

## Testing

```bash
cargo test -p nlr-assemble
```

`tests/assemble.rs` covers seeding on exact combinations, seed merging, elongation in both
directions, stop-codon handling, locus naming, and forward/reverse-strand isolation at the
coordinate-sort boundary.

## License

GPL-3.0-only. See the workspace [LICENSE](../../LICENSE).

Part of [FastNLR](../../README.md) — maintained by Jiwen Zhao ([@CropCoder](https://github.com/CropCoder)).

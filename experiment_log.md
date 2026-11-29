# Experiment log

One entry per working session. Record what changed, why, what happened, and what it changed
about the next decision. The IMLO packet asks for exactly this, and the "story behind the
work" is 35 of the 100 points, so a thin log costs marks directly.

Template:

```
## YYYY-MM-DD — short title
Who: 
Changed: 
Why: 
Result: 
Decision: 
```

---

## 2026-11-28 — data prepared, topic locked

Who: Prachya, (partner)

Changed: Dropped the earlier measles data-quality topic and locked NullCal-gLM. Built the
synthetic probe suite (2,210 sequences, seed 2026). Downloaded the Kircher satMutMPRA data
(GRCh38, .tsv) and prepared it against hg38.

Why: The measles topic was too broad and the question not fundamental enough. NullCal-gLM
attaches to a specific, verified 2026 finding about gLM composition shortcuts, and the fix
is inference-only, so there is no training risk in the time available.

Result: 44,647 rows across 29 experiments and 21 regulatory elements. Every row maps to an
element and 100% of SNV reference alleles match the hg38 forward strand, so coordinates and
orientation are correct. SNVs split GC_loss 14,082 / GC_neutral 13,046 / GC_gain 12,042,
plus 5,477 deletions. Found that every GC-neutral SNV is a transversion, so GC class is
confounded with substitution type.

Decision: Restrict the primary contrast to transversions, so GC change is not confounded
with transition/transversion. Choose one primary experiment per element before looking at
any result and record it in `predictions.md`.

---

## Next entry

## 2026-11-29 — dataset closed and verified

Who: Prachya

Changed: Committed the hg38 reference (`data/elements_hg38.fasta`, construct +-5 bp) and
added `scripts/build_reference.py`, which rebuilds it from the `context_11` column of a
prepared variants table and can cross-check that against the UCSC REST API. Gave
`prepare_kircher.py` a `--reference` option so it no longer needs the network. Added
`scripts/shuffle.py`, the k-let preserving Euler shuffle, with self-tests.

Why: The MPRA table had been prepared once in a browser, so nothing in the repository
proved the submitted code reproduces it, and the pipeline depended on a live API that a
judge running the archive offline would not have.

Result: Re-ran the pipeline from the raw portal file with no network access and compared
it to the earlier copy cell by cell: 4 differing cells out of 580,411, all of them a
sequence-context string clipped by one base at an element edge on deletion rows. Every SNV
matches in every column. SNV reference-allele match against hg38 is 1.000 in all 29
experiments. Full detail in `data/VERIFICATION.md`.

The shuffle's uniformity test is the one worth noting: over 20,000 draws it hits all 12
valid rearrangements of a test sequence evenly (chi-square 5.2, 11 degrees of freedom). A
biased shuffler would quietly bias the null baseline and break the cancellation argument.

Decision: Data work is finished. Next is scoring: load a genomic language model, score the
construct sequences and their shuffles, and compute calibrated variant scores. Fill in
`predictions.md` before any scoring run.

## 2026-11-30 — merged the two codebases and implemented the k-level decomposition

What: Adopted the teammate's `src/nullcal/` package as the project's codebase and merged
the earlier reference-build work into it. Generalised the shuffle to any k and moved it
into the package. Implemented Proposal 4, the nested k-level decomposition. Added
GC-stratified evaluation. Replaced the asserted K with a measured one. Amended
`predictions.md` with five dated entries, before any gLM scoring run.

Why: Three things were open. First, two codebases meant two shuffles that could drift
apart. Second, the headline comparison was confounded: GC-changing substitutions are
functional more often than GC-preserving ones (26.1% against 19.5%, chi-square 149.5,
p = 2.2e-34, same direction in 28 of 29 experiments), so a pooled AUROC pays any score
that tracks GC — which is exactly what the correction removes. Third, "subtract a
dinucleotide null" is a decades-old control; on its own it is a thin contribution.

The decomposition is what turns that last point around. The preserving sets nest, so

    Delta = part_mono + part_di + part_tri + part_order

holds exactly, and each term is attributable to one level of sequence statistics. The
claim becomes "we measured how far up the k-hierarchy a gLM's variant scores are
explained", which is a statement about the model rather than about our correction.

Result: Ten tests pass, six of them new. The end-to-end check is the one worth naming: a
scorer that only counts GC puts 100% of its score in `part_mono` and exactly zero in
`part_di`, `part_tri` and `part_order`, which tests the mathematics and the background
plumbing at once. Compute cost rises from 1+2K to 1+3K forward passes per position, about
47% at the same K.

Decision: Commit `predictions.md` before running `scripts/03_score_glm.py`. Run the smoke
test first to fix K per model from the measured noise-to-signal ratio rather than assuming
K = 32.

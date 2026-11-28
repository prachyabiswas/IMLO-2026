
# NullCal-gLM

**Sequences that only count nucleotides: compositional shortcuts in genomic language models, and a training-free null calibration**

IMLO Fall 2026 submission. Submission deadline 6 December 2026, 11:59 pm AoE.

## Research question

For labs triaging human non-coding variants, does subtracting a dinucleotide-matched
shuffled baseline from zero-shot genomic language model (gLM) scores improve agreement
with MPRA-measured variant effects compared with raw log-likelihood scores, and does the
improvement concentrate in substitutions that change GC content?

## Background

Genomic language models are used to score non-coding variants without task-specific
training. A 2026 audit (Cheng and Zhang, *The Mechanistic Invariance Test*,
arXiv:2604.06549) reported that gLM likelihoods correlate strongly with raw AT/GC content
and that the models separate functional motif arrangements from scrambled controls only
weakly. That audit evaluated bacterial sigma-70 promoters and synthetic sequences, proposed
no correction, and did not test human sequence.

This project does three things the audit did not:

1. States a precise condition under which a shuffle-based correction removes a
   composition shortcut, and proves it.
2. Measures the shortcut on real human regulatory variants with measured effects.
3. Tests a training-free correction and an abstention rule, with ablations.

## Method

For a sequence `x`, let `S(x)` be the model's log-likelihood. Generate `K` shuffles of `x`
that preserve its exact dinucleotide counts (Euler / Altschul-Erickson algorithm), and define

```
S_null(x) = S(x) - mean_k S(shuffle_k(x))
```

**Claim.** If `S(x) = f(dinucleotide counts of x) + g(x)`, then `S_null` removes `f`
exactly, in expectation and per sample, because every shuffle has identical dinucleotide
counts. The residual is the part of the score that depends on order beyond dinucleotides.

This does not teach a model positional logic. It isolates whatever positional signal the
model already has, so the shortcut no longer inflates or masks it.

**Variant score.** For a variant, the calibrated effect is `S_null(alt) - S_null(ref)`.

**Strand handling.** Averaging the forward and reverse-complement scores is reported as a
*stability* measure for variant scoring (a substitution changes both strands), not as a fix
for strand-blindness: averaging forces the two orientation scores to be equal by
construction, so it cannot be evaluated by the orientation-preference test.

**Abstention.** Defer a variant when its calibrated score does not separate from its own
shuffle null distribution at a conformal quantile threshold. Report a risk-coverage curve.

## Data

| Dataset | Source | Role |
|---|---|---|
| Kircher et al. (2019) saturation mutagenesis MPRA | [satMutMPRA portal](https://kircherlab.bihealth.org/satMutMPRA/) | 44,647 measured variant effects in 21 human regulatory elements (29 experiments) |
| Synthetic probe suite | `scripts/make_synthetic_suite.py` | 2,210 sequences testing composition, motif identity, position, spacing, strand |

See `data/README.md` for how to obtain and prepare both, and `data/VERIFICATION.md` for the
rebuild check: the MPRA table was prepared by two independent routes and compared cell by
cell, 4 differing cells out of 580,411, all of them clipped sequence context at an element
edge on deletion rows.

## Repository layout

```
predictions.md          pre-registered predictions (commit BEFORE running experiments)
experiment_log.md       dated log: what changed, why, what happened
scripts/
  shuffle.py            k-let preserving Euler shuffle, with self-tests
  build_reference.py    builds and cross-checks data/elements_hg38.fasta
  prepare_kircher.py    portal download -> annotated variant table
  make_synthetic_suite.py
data/
  elements_hg38.fasta   committed hg38 reference, so the pipeline runs offline
  synthetic_suite.csv   2,210 probe sequences
  VERIFICATION.md       how the dataset was checked, and against what
  (the prepared MPRA tables are gitignored; see data/README.md)
```

## Reproducing the data

```bash
pip install -r requirements.txt

# synthetic suite (no download needed)
python scripts/make_synthetic_suite.py --out data --seed 2026

# Kircher MPRA: download GRCh38 / .tsv from the portal first, then (no network needed)
python scripts/prepare_kircher.py --input GRCh38_ALL.tsv --out data \
    --reference data/elements_hg38.fasta --flank 5

# checks
python scripts/shuffle.py                       # six self-tests on the shuffle
```

## Citation and data terms

- Kircher M, Xiong C, Martin B, et al. "Saturation mutagenesis of twenty disease-associated
  regulatory elements at single base-pair resolution." *Nature Communications* 10, 3583
  (2019). doi:10.1038/s41467-019-11526-w. Raw data: GEO GSE126550. Released under the
  Fort Lauderdale principle; the source publication must be cited for any use.
- Cheng B, Zhang J. "The Mechanistic Invariance Test: Genomic Language Models Fail to Learn
  Positional Regulatory Logic." arXiv:2604.06549 (2026).
- Jiang M, Anderson J, Gillespie J, Mayne M. "uShuffle: a useful tool for shuffling
  biological sequences while preserving the k-let counts." *BMC Bioinformatics* 9, 192 (2008).
- Reference sequence retrieved from the UCSC Genome Browser REST API (hg38).


# NullCal-gLM

**Sequences that only count nucleotides: compositional shortcuts in genomic language models, and a training-free null calibration**

[![tests](https://github.com/prachyabiswas/IMLO-2026/actions/workflows/tests.yml/badge.svg)](https://github.com/prachyabiswas/IMLO-2026/actions/workflows/tests.yml)
[![licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)

IMLO Fall 2026 submission. Submission deadline 6 December 2026, 11:59 pm AoE.

## Research question

Zero-shot genomic language model (gLM) variant scores are known to perform poorly on
saturation-mutagenesis data. **Why?**

We answer by splitting the score itself. A nested hierarchy of count-preserving shuffles
(mononucleotide ⊂ dinucleotide ⊂ trinucleotide) divides any gLM variant score into four
parts that sum exactly to the observed value: what mononucleotide composition explains,
what dinucleotide composition adds, what trinucleotide composition adds, and what is left
over for order and position.

**Headline result (HyenaDNA, 21 elements, 29,404 SNVs).** About three-quarters of the
score magnitude is k-let composition — 34.6% mono, 30.5% di, 10.8% tri — against **23.2%**
for order and position. These are *median per-element shares*, so they sum to 0.99 rather
than exactly 1.0; the four parts themselves sum to the observed score exactly, per variant
(see `results/PROVENANCE.md`). The raw score's AUROC is 0.495, indistinguishable from chance, which is what a
score made mostly of composition should give. On GC-changing substitutions the composition
share rises to 75.3% and the raw score falls *below* chance, to 0.483.

The comparison is made **within GC strata**, not pooled. In this dataset GC-changing
substitutions are functional more often than GC-preserving ones — **20.6% against 16.0%**
on the 21 primary elements (`results/composition_and_ceiling.json`), the same direction in
28 of 29 experiments — so a pooled metric rewards any score that tracks GC, exactly the
signal the correction removes. Comparing inside a stratum removes that confound, and keeps
the result interpretable whichever way it falls.

> The rates 26.1% / 19.5% quoted in `predictions.md` are the same quantity computed over
> **all 39,140 rows** of `data/variants.tsv`, which include the replicate and
> reverse-orientation elements used only for the ceiling. The analysis set is the 21
> primary elements (29,404 SNVs), so **20.6% / 16.0% are the figures the paper must use**.
> Both are correct on their own row set; only one matches the analysis.

## Background

Genomic language models are used to score non-coding variants without task-specific
training. A 2026 audit (Cheng and Zhang, *The Mechanistic Invariance Test*,
arXiv:2604.06549) reported that gLM likelihoods correlate strongly with raw AT/GC content
and that the models separate functional motif arrangements from scrambled controls only
weakly. That audit evaluated bacterial sigma-70 promoters and synthetic sequences, proposed
no correction, and did not test human sequence.

Two 2025 papers establish the failure this project explains. Tang, Somia, Yu and Koo
(*Genome Biology* 26:203) scored zero-shot gLMs on the CAGI5 subset of this same Kircher
dataset and reported Pearson *r* of 0.064 for HyenaDNA and 0.002 for GPN, against 0.510
for supervised Enformer. Tomaz da Silva et al. (*Nature Genetics* 57:2589) occupy the same
post-hoc, no-retraining slot as this work, on the same dataset, and beat the reconstruction
score — using a *distance*-matched background rather than a composition-matched one.

What is new here is not that the score fails, nor that one can subtract a background from
a language-model score (inverse-folding stability scores already carry a global
amino-acid-frequency term). It is the **decomposition**: an exact, additive split of the
score by the order of sequence statistics it depends on. Nobody has reported how much of
a gLM variant score is composition. This repository reports that number.

1. States a precise condition under which a shuffle-based correction removes a
   composition shortcut, and proves it.
2. Measures the shortcut on real human regulatory variants with measured effects.
3. Tests a training-free correction and an abstention rule, with ablations — and reports
   where both fail. The dinucleotide-level correction did **not** reach its pre-registered
   accuracy threshold, and a random-shift control that should not have helped did. See
   `predictions.md`.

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

**The same object, older than it looks.** Because `S` is a log-likelihood, the correction
is a log-odds score against a composition-matched background:

```
S_null(x) = log [ P(x) / geometric-mean_k P(shuffle_k(x)) ]
```

That is the form a BLOSUM substitution matrix has had since 1992 — `log(observed /
expected under the background)`, which is why a W-W match scores +11 and an A-A match
+4 — and the form a BLAST E-value has had since 1990. What is new here is the setting:
the unit scored is a whole regulatory sequence, so the background cannot be looked up in
a table and has to be generated by shuffling.

**k-level decomposition.** The preserving sets nest — trinucleotide inside dinucleotide
inside mononucleotide — so the score splits into parts that sum to it exactly:

```
Delta = part_mono + part_di + part_tri + part_order
      = m1       + (m2-m1) + (m3-m2)  + (Delta-m3)
```

where `mK` is the mean score change over backgrounds preserving K-lets. This answers a
sharper question than "did the correction help": it measures how far up the hierarchy of
sequence statistics a model's variant scores are explained, and what is left over for
genuine positional grammar. See `src/nullcal/decompose.py`.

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
paper/PAPER.md          paper scaffold: every real number in place, prose to be rewritten
predictions.md          pre-registered predictions (commit BEFORE running experiments)
experiment_log.md       dated log: what changed, why, what happened
figures/                committed: the submission needs them
src/nullcal/
  shuffle.py            k-let preserving Euler shuffle at any k, matched backgrounds
  decompose.py          the nested k-level decomposition
  nullcal.py            background construction and the per-variant score columns
  scorers.py            HyenaDNA, Caduceus-Ph, Caduceus-PS, and a composition mock
  composition.py        gLM-free baselines: GC, CpG, Markov 0/1/2
  evaluate.py           per-element metrics, bootstrap, BH FDR, GC strata, abstention
  cost.py               Proposal 3: GPU-second scaling, cloud cost estimates, decision rule
  synthetic.py          synthetic probe suite whole-sequence scoring and BH evaluation
  window_sweep.py       fixed-window sensitivity sweep (`w`) for context reach
  data.py               loading, element reconstruction, primary-experiment choices
scripts/
  00_smoke_test.py      model check, K chosen by measurement, run-time estimate
  01_prepare_data.py .. 05_figures.py    the pipeline, in order
  06_figure_decomposition.py   headline figures, runs from committed data alone
  07_cost_and_decision_rule.py   Proposal 3 cost table and decision rule JSON/TSV
  08_score_synthetic.py          score and evaluate the 2,210-seq synthetic suite
  09_p11_composition_vs_gain.py  test P11 (composition share vs d_auroc across elements)
  10_window_sweep.py             sweep fixed window half-width w across elements
  11_build_scorecard.py          extract summary_hyena.tsv and compile P1-P11 scorecard
  12_figure_schematic.py         draw NullCal & k-level decomposition schematic (fig0)
  build_reference.py    builds and cross-checks data/elements_hg38.fasta (GRCh38 route)
  prepare_kircher.py    portal download -> annotated variant table (GRCh38 route)
  make_synthetic_suite.py
tests/test_core.py      CPU tests: shuffle counts, nesting, uniformity, decomposition
data/
  elements.fa           21 element sequences, GRCh37, the primary build
  variants.tsv          29,404 SNVs with measured effects
  elements_hg38.fasta   GRCh38 reference for the independent cross-check
  VERIFICATION.md       how the dataset was checked, and against what
results/                small summary tables are committed; large tensors are not
```

## Running it

```bash
pip install -r requirements.txt
python -m pytest -q tests                       # CPU tests, no model weights needed

# headline figures, from committed results -- no model, no GPU, runs in seconds
python scripts/06_figure_decomposition.py

# gLM-free baselines and the replicate ceiling (CPU)
python scripts/02_composition_and_ceiling.py

# GPU: check the model, measure K, estimate the run
python scripts/00_smoke_test.py --model caduceus_ps

# GPU: score, then evaluate (CPU)
python scripts/03_score_glm.py --model caduceus_ps --K 32
python scripts/04_evaluate.py
```

**Frozen experimental parameters:**
- **Genome build:** `GRCh37` (`data/elements.fa`, `data/variants.tsv`; GRCh38 lift-over reverses `MSMB`, kept only as cross-check in `data/elements_hg38.fasta`).
- **Shuffles per site & level:** `K = 32` (measured via `00_smoke_test.py` for `< 10%` null-mean noise/signal).
- **Variant quality filters:** minimum MPRA barcode count `10` (Amendment A2; drops `505` SNVs) and exclusion of `i = 0` boundary positions (Amendment A3; `61` SNVs).
- **Random seeds:** `2026` for scoring (`03_score_glm.py`) and synthetic suite generation (`make_synthetic_suite.py`); `0` for per-element tie-breaking and bootstrap CIs (`evaluate.py`).

Order matters in one place: `predictions.md` must be committed before
`03_score_glm.py` is run. A metric chosen after seeing the numbers is not
pre-registered, and the commit dates show which came first.

The GRCh38 cross-check route is separate and optional:

```bash
python scripts/make_synthetic_suite.py --out data --seed 2026
python scripts/prepare_kircher.py --input GRCh38_ALL.tsv --out data \
    --reference data/elements_hg38.fasta --flank 5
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

# Pre-registered predictions — NullCal-gLM (IMLO Fall 2026)

**Frozen:** 2026-11-29, before any genomic-language-model (gLM) scoring was run.
Composition-only baselines (no gLM) were computed on the same day, after this file
was written. Any change after gLM scoring must be logged in the "Amendments"
section at the bottom with a date and reason; the original text stays.

> Draft prepared with AI assistance (see AI-use note). Authors: review, edit to
> match your own expectations, and commit/timestamp it (e.g. git commit, or
> e-mail it to yourself) **before** running `scripts/03_score_glm.py`.

## Data and units (fixed)

- Kircher et al. 2019 saturation-mutagenesis MPRA, GRCh37 table from the
  official portal repository. SNVs only (deletions excluded).
- Primary set: 21 elements, one measurement per locus (`PRIMARY_ELEMENTS` in
  `src/nullcal/data.py`), 29,404 SNVs.
- Functional variant: p < 1e-5 and |log2 effect| ≥ 0.1 (n = 4,039).
  Non-functional: p > 0.1 (n = 17,202). Others are excluded from AUROC.
- Unit of replication for confidence intervals: the element (bootstrap over the
  21 elements, 2,000 resamples). Headline = median per-element value.

## Scores compared (fixed)

For each model M ∈ {HyenaDNA-small-32k (causal), Caduceus-Ph (masked, not
RC-equivariant), Caduceus-PS (masked, RC-equivariant)}:

1. `raw`: Δ = log p(alt sequence) − log p(ref sequence) (causal), or masked
   marginal log p(alt|context) − log p(ref|context) (masked), forward strand.
2. `strand`: mean of forward and reverse-complement Δ.
3. `mono-null`: strand score minus the mean Δ of the same substitution in K
   mononucleotide-shuffled backgrounds.
4. `nullcal` (proposed): strand score minus the mean Δ of the same
   substitution, with its trinucleotide context fixed, in K
   dinucleotide-preserving (Altschul–Erickson) shuffled backgrounds; reported
   as z = (Δ − mean_null) / sd_null.
5. `random-shift` control: strand score minus the null mean of a *different*,
   randomly chosen position of the same element (tests whether any subtraction
   helps).

K = 32 for all elements. Variant ranking uses |score| (direction of an
expression change is not predicted from likelihood).

Baselines without a gLM: GC-change indicator, CpG gain/loss, 1st/2nd-order
Markov Δ fit on the element itself.

## Predictions (falsifiable)

P1 (shortcut exists). For HyenaDNA and Caduceus-Ph, |raw Δ| is larger for
GC-changing substitutions than GC-preserving ones: the median |raw Δ| ratio
(GC-changing / GC-preserving) is ≥ 1.3.

P2 (calibration removes it). For `nullcal`, the same ratio falls to between 0.8
and 1.2 for every model.

P3 (accuracy). Median per-element AUROC (functional vs non-functional) of
`nullcal` exceeds `raw` by ≥ 0.02 for at least 2 of the 3 models, and the
bootstrap 95% CI of the paired difference excludes 0 for at least one model.

P4 (dinucleotide > mononucleotide). `nullcal` ≥ `mono-null` in median AUROC for
all 3 models.

P5 (control). `random-shift` does not beat `strand` by more than 0.01 AUROC.

P6 (strand, negative control). For Caduceus-PS, |raw − strand| is ≤ 1e-3 of
the score scale (it is RC-equivariant by construction), so strand
symmetrization changes its AUROC by < 0.005. For HyenaDNA and Caduceus-Ph,
forward-vs-RC Spearman of Δ is < 0.9.

P7 (abstention). Abstaining on variants with |z| < 1.0 raises precision among
the top-10% ranked accepted variants by ≥ 5 percentage points over the same
model's `raw` score at equal coverage.

P8 (honest ceiling). All gLM zero-shot AUROCs stay below 0.70; our claim is
about removing a confound and knowing when not to trust a score, not about
matching supervised predictors.

## What would count as failure

If P3 and P7 both fail, the paper reports a negative result: the composition
shortcut is real (P1) but correcting it does not improve variant ranking on
human MPRA data. That outcome is still reported in full.

## Amendments
### 2026-11-30 — before any gLM scoring run

No `scripts/03_score_glm.py` run has been executed. The predictions above are
unchanged; the entries below add decisions that were open on 2026-11-29 and one
new pair of predictions. Reason for each is given. Authors: review, edit to your
own expectations, then commit **before** scoring.

**A1. Primary metric is now AUROC computed within GC strata.**
P3 compares `nullcal` against `raw` pooled over all variants. In this dataset
GC-changing substitutions are functional more often than GC-preserving ones
(26.1% against 19.5%; chi-square = 149.5, p = 2.2e-34; same direction in 28 of
29 experiments). A pooled AUROC therefore pays any score that tracks GC, which
is precisely the signal `nullcal` removes by design. The pooled comparison stays
in the report for continuity, but the headline comparison is now made inside
each stratum, where every variant moves GC the same way.
Implementation: `evaluate.summarize_by_gc`, written to
`results/summary_by_gc_<model>.tsv`.

**A2. Minimum barcode count: 10.**
505 SNVs (1.7% of the primary set) are measured from fewer than 10 barcodes; the
lowest is 1. Those are measurements in name only. The threshold is fixed at 10
and applied before any metric is computed.

**A3. Variants at position i = 0 are reported and excluded.**
The causal scorer sums token log-probabilities from index 1, so the 61 variants
at the first position of an element are invisible on the forward strand and are
half-counted after strand averaging. They are excluded from the primary metrics
and their count is reported.

**A4. K is chosen from a measurement, not asserted.**
`scripts/00_smoke_test.py` now measures the spread of the score change across
composition-matched backgrounds and reports the ratio of null-mean noise,
sd/sqrt(K), to the typical signal. K is the smallest value in {2, 4, 8, 16, 32}
that brings that ratio below 0.10 for the model in question. The chosen K is
recorded per model in `results/` before scoring. This replaces the flat "K = 32"
above, which was a guess; the measured value may be smaller or larger.

**A5. New predictions P9 and P10.**

P9 (the confound-free form of P3). Within both GC strata separately, the median
per-element AUROC of `nullcal` is at least that of `raw` for at least 2 of the 3
models. P9 is the prediction the paper leads with; P3 is kept as the pooled
comparison it was.

P10 (k-level decomposition). Each variant's strand-averaged score is split
across nested preserving sets — mononucleotide inside dinucleotide inside
trinucleotide — into four parts that sum to it exactly:

    part_mono  = m1                  explained by base composition alone
    part_di    = m2 - m1             added by dinucleotide structure
    part_tri   = m3 - m2             added by trinucleotide structure
    part_order = Delta - m3          true positional information

We predict that `part_order` carries less than 25% of the total absolute score
for every model: that is, most of a zero-shot gLM's variant signal is explained
at or below the trinucleotide level. If `part_order` is large, the models know
more about sequence grammar than we expect and the paper says so.
Implementation: `src/nullcal/decompose.py`, written to
`results/decomposition_<model>.tsv`.

**What A5 costs.** Three levels of background instead of two: the number of
forward passes per position goes from 1 + 2K to 1 + 3K, about 47% more compute
at the same K.

**What would count as failure, updated.** If P9 fails in both strata and P10
shows `part_order` near zero, the result is that these models score variants
with little beyond composition. With the replicate ceiling at 0.958 and the
composition-only baseline at 0.536 both already measured, that is a bounded,
interpretable negative result and is reported as the main finding.

### 2026-11-30 (later) — K measured, before the scoring run started

A4 fixed the *rule* for choosing K (smallest K in {2,4,8,16,32} with null-mean
noise under 10% of the typical signal). This entry records the *value* that rule
returned, measured on a Kaggle T4 before `03_score_glm.py` was started.

HyenaDNA, 12 positions of HBB, probe K = 16:

```
median |strand delta| (signal)      : 0.6891
median sd across backgrounds (noise): 0.3646

   K   noise(K)   noise/signal
   2   0.2578        0.374
   4   0.1823        0.265
   8   0.1289        0.187
  16   0.09115       0.132
  32   0.06445       0.094   <- smallest K under target
```

**K = 32.** This is the value the original file assumed, so P1-P8 are unaffected.
It also contradicts the working assumption of the past day, that K = 8 would do:
at K = 8 the null mean still carries 19% of the signal. The measured run time at
K = 32 is 2.1 h for HyenaDNA over all 21 elements (9,831 positions), not the
2-14 h that had been guessed from assumed throughput, so there was never a reason
to trade accuracy for time.

Also measured on the same probe, relevant to P6: HyenaDNA's forward-vs-RC
correlation of the raw delta is **0.6916**, against the predicted < 0.9. This is
12 positions of one element, not the full test, and does not settle P6.

Caduceus-Ph and Caduceus-PS require `mamba_ssm`, which is not in the Kaggle image.
The run attempts the install and skips those models if it fails; if they are
skipped, the structural RC-equivariance control of P6 is unavailable and the paper
must say so rather than quietly dropping it.

### 2026-11-30 (later still) — correction to the run-time estimate

The 2.1 h figure recorded above is wrong, and the error is worth writing down
because it nearly caused a second bad decision.

`00_smoke_test.py` probed on HBB, the **shortest** of the 21 elements (187 bp,
against a median of 486 and a maximum of 601), then multiplied the measured
per-position cost by the total number of positions. For a causal model every
forward pass reads the whole sequence, so one position of a 600 bp element costs
about three times one position of a 187 bp element. The work scales as sum(L^2),
not sum(L), and the estimator understated it by **2.73x**.

Corrected estimate for HyenaDNA at K = 32: **about 5.7 h**, not 2.1 h. The
scoring run started at 05:50 was still going at 08:50 and was roughly halfway,
which matches the corrected figure.

Nothing about K changes: the noise-to-signal measurement that chose K = 32 was
made per position and is unaffected. What changes is only the schedule.

The estimator has been fixed to weight each element by its length.

### 2026-11-30 — why Evo 2 is not in the model set

Evo 2 is the model a reader will ask about: it is the current open-weights
frontier and set a new state of the art on BRCA1 noncoding SNVs without
task-specific training. It is not included here, and the reason is hardware,
not preference.

Evo 2's own documentation states that the 40B, 20B and **1B** checkpoints
require FP8 via Transformer Engine for numerical accuracy, which needs a GPU of
compute capability >= 8.9 (Ada or Hopper). Only the 7B checkpoints run in
bfloat16 without it. NVIDIA's BioNeMo documentation is more explicit: below 8.9,
without FP8, "the output that you get from scoring sequences with sensitive
checkpoints may not be biologically meaningful", and it names the 7B checkpoint
as the one that does not suffer from this.

Our compute is a Kaggle Tesla T4, compute capability 7.5.

- evo2_1b: needs FP8. Would run, but the scores are documented as possibly not
  biologically meaningful. Excluded on those grounds, not on compute.
- evo2_7b: runs without FP8, but in bfloat16, which needs compute capability
  >= 8.0. In fp16 the weights alone are about 14 GB on a 16 GB card.
- Unofficial Transformers ports exist but have no FP8 path, which reproduces the
  first problem.
- The NVIDIA hosted API would need roughly 5.7 million sequence scorings for the
  full design (29,404 variants x 97 backgrounds x 2 strands).

So the paper reports three models that run correctly on commodity hardware, and
states this limitation plainly rather than reporting numbers we cannot defend.

There is a positive reading worth making in the discussion: a diagnostic that
only runs on an H100 is one most labs cannot apply. This one runs on a free T4.

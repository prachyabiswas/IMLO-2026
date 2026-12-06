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

**A3. Variants at position i = 0 are reported.**

> **Checked 6 December 2026.** The mechanism is confirmed: the causal scorer sums
> next-token log-probabilities from index 1 (`scorers.py`, `seq_logprob`), so a
> variant at i = 0 is invisible on the forward strand. The 61 such variants exist
> in the 21 analysis elements and 47 of them carry functional/non-functional
> labels. **No code was found that removes them from the metrics**, so the claim
> below that they are "excluded from the primary metrics" is not demonstrably
> implemented. The paper now states the mechanism rather than an exclusion.
> Either implement the filter and recompute, or keep the paper's wording.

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

### 2026-11-30 (evening) — first scoring run complete: HyenaDNA, K = 32

The HyenaDNA run finished in 16,055 s (4.46 h) on a Kaggle Tesla T4, covering
all 21 elements and 29,404 SNVs. Both Caduceus checkpoints failed to load:
`mamba-ssm` could not build a wheel under pip's default build isolation. A
re-run with `--no-build-isolation` is queued. Everything below is therefore
**HyenaDNA only**, and any prediction quantified over "all 3 models" is scored
provisionally.

Measured run time also confirms the estimator fix in 9d1295a: HBB (L = 187)
took 1.9 min and UC88 (L = 591) took 18.9 min. (591/187)^2 = 9.99, and
1.9 x 9.99 = 19.0 min. Cost scales as L^2, as the corrected estimator assumes.

**Headline numbers (median per-element, bootstrap over 21 elements):**

| score | AUROC | 95% CI | d_AUROC vs raw | 95% CI | wins |
|---|---|---|---|---|---|
| raw | 0.495 | 0.454–0.541 | — | — | — |
| strand | 0.494 | 0.456–0.518 | -0.000 | -0.004–0.013 | 10/21 |
| mono_null | 0.497 | 0.461–0.512 | 0.012 | -0.023–0.029 | 12/21 |
| random_shift | 0.506 | 0.473–0.523 | 0.015 | -0.011–0.028 | 11/21 |
| nullcal (di) | 0.503 | 0.483–0.529 | 0.006 | -0.021–0.036 | 11/21 |
| tri_null | 0.514 | 0.494–0.553 | 0.023 | 0.004–0.049 | 15/21 |

**k-level decomposition (share of total |score|):**

| stratum | part_mono | part_di | part_tri | part_order |
|---|---|---|---|---|
| all | 0.346 | 0.305 | 0.108 | 0.232 |
| gc_preserving | 0.277 | 0.298 | 0.122 | 0.274 |
| gc_changing | 0.352 | 0.304 | 0.097 | 0.222 |

**By GC stratum (AUROC):** gc_preserving (n = 9,795) raw 0.500, tri_null 0.503.
gc_changing (n = 19,609) raw 0.483, tri_null 0.522.

Other measured quantities: GC ratio raw 1.174 -> nullcal 1.071; forward-vs-RC
Spearman 0.813; abstention at |z| < 1 gives coverage 0.43 with precision@10%
of 0.143 for nullcal against 0.087 for raw at the same coverage.

**Scoring the pre-registered predictions (HyenaDNA):**

- **P1 — FAILED.** Predicted a GC-changing / GC-preserving |raw Δ| ratio of
  >= 1.3. Measured 1.174. The shortcut is real but weaker than we asserted.
- **P2 — passed**, but weakly informative: nullcal gives 1.071, inside the
  0.8–1.2 band, yet raw at 1.174 was already inside it because P1 failed.
- **P3 — FAILED.** Predicted nullcal beats raw by >= 0.02 AUROC with a CI
  excluding 0. Measured +0.006, CI -0.021–0.036. The pre-registered
  dinucleotide-level correction does not improve accuracy. The
  trinucleotide-level score added in the amendment above does: +0.023, CI
  0.004–0.049, winning on 15 of 21 elements.
- **P4 — passed.** nullcal 0.503 >= mono_null 0.497.
- **P5 — FAILED.** Predicted the random-shift control would not beat `strand`
  by more than 0.01 AUROC. Measured 0.506 against 0.494, a gap of 0.012, and
  larger than nullcal's own gain. Part of what we attributed to
  composition matching is ordinary variance reduction from averaging over K
  backgrounds. This is the single most important negative finding and it must
  be reported in the paper, not buried.
- **P6 — passed** (HyenaDNA half). Forward-vs-RC Spearman 0.813 < 0.9. The
  Caduceus-PS half is pending.
- **P7 — passed.** +5.6 percentage points (0.087 -> 0.143), against a
  threshold of 5.
- **P8 — passed.** Highest AUROC observed is 0.514, far below 0.70.
- **P9 — passed** for HyenaDNA, with small margins: nullcal >= raw in both
  strata (0.503 vs 0.500; 0.501 vs 0.483).
- **P10 — passed.** part_order share 0.232 < 0.25.

Three failures out of ten, including P3, which was the accuracy claim. The
"what would count as failure" clause required P3 *and* P7 to fail for a full
negative result; P7 passed, so that clause is not triggered. But P3 and P5
together mean the paper cannot claim that composition-matched calibration
improves zero-shot variant effect prediction at the dinucleotide level.

### 2026-11-30 (evening) — change of primary claim, with reasons

The result above, plus a literature review that should have been done earlier,
changes what this paper argues. Recorded here because it is a change of claim
after seeing data, and must be visible as such.

What the literature already establishes:

- Tang, Somia, Yu and Koo (Genome Biology 2025, 26:203) evaluated zero-shot
  gLMs on the CAGI5 saturation-mutagenesis MPRA, which is the Kircher data, on
  four elements. HyenaDNA reached Pearson r of 0.064 in HepG2 and 0.021 in
  K562; GPN reached 0.002; the best gLM, NT 2.5B, reached 0.125. Supervised
  Enformer reached 0.510 and 0.685. They also showed a CLS-token probe is only
  marginally better than bag-of-dinucleotide frequencies, and they used 300
  dinucleotide-shuffled backgrounds — but only for global importance analysis,
  never for variant scores.
- Tomaz da Silva et al. (Nature Genetics 2025, 57:2589–2602) occupy the same
  methodological slot as us: post-hoc, no retraining, any pretrained gLM, and
  evaluated on the Kircher data (nine promoters, 8,635 variants). Their variant
  influence score beats the reconstruction score we are correcting. Their
  background is distance-matched, not composition-matched.
- A composition correction of a zero-shot score already exists on the protein
  side: inverse-folding stability scores carry a term for the frequency of the
  substituted amino acid, using a global position-independent background.

So "subtract a composition background from a language-model score" is not new,
and "zero-shot gLM variant scores are poor on this dataset" is not new either.
Our AUROC of 0.495 is an independent replication of a known result, extended
from 4 elements to 21.

What is new is the decomposition. Nobody has reported how much of a gLM
variant score is composition. We now have the number: 76% of the score
magnitude is mononucleotide, dinucleotide and trinucleotide composition, and
only 23% is order and position. The nested shuffle hierarchy makes the four
parts sum exactly to the observed score, so the split is an identity, not a
regression fit.

Primary claim, from this point on:

> Prior work shows **that** zero-shot gLM variant scores fail on saturation
> mutagenesis data. We show **why**: about three-quarters of the score is
> k-let composition, which carries no variant-specific functional information.
> The composition share is higher, and the raw score drops below chance
> (0.483), precisely on the GC-changing substitutions that are enriched for
> true function.

Demoted to a secondary result: NullCal as an accuracy improvement. It will be
reported with its failures (P3, P5) stated plainly.

Not changed: the decomposition identity, the shuffle machinery, K = 32, the GC
stratification, the element-level bootstrap, and every number above. Only the
claim built on top of them has changed.

### 2026-11-30 (late) — two corrections to how the decomposition is reported

**1. The shares are medians, and medians of ratios do not sum to one.** The four
parts of the decomposition sum to the observed score exactly, per variant, and
`check_sums` enforces it. But `decomposition_hyena.tsv` reports the median
across the 21 elements of each level's share, and those medians sum to 0.9918
(all), 0.9712 (gc_preserving) and 0.9744 (gc_changing). Any sentence of the form
"76% of the score is composition" must be labelled as a median per-element
share. Renormalising the shares to sum to 1.0 would be a different claim and is
not done.

**2. The run's result files are now echoed to stdout.** `04_evaluate.py` prints
every result file under 64 kB verbatim between BEGIN/END markers at the end of a
run. Recovering the first run's tables from a hosted output browser was slow and
would have been easy to get wrong; the log should be a faithful copy of the
small files, not a rounded summary of them.

`results/summary_by_gc_hyena.tsv` and `results/decomposition_hyena.tsv` are now
committed, with their recovery and verification recorded in
`results/PROVENANCE.md`. All 18 AUROC values agree with the log to three
decimal places.

### 2026-12-01 — Caduceus scored, evaluation crashed, and a numerical warning

Both Caduceus checkpoints scored all 21 elements. The run took 37,696 s
(10.47 h) and stayed inside Kaggle's 12 h limit. `mamba-ssm` built with
`--no-build-isolation` and the `tie_weights` wrapper let both models load.

Measured per-element times (BCL11A, L = 600, as the common reference):

| model | readout | BCL11A | whole run |
|---|---|---|---|
| HyenaDNA | causal, 776 seq/position | 18.5 min | 4.46 h |
| Caduceus-Ph | masked, 194 seq/position | 12.9 min | 3.07 h |
| Caduceus-PS | masked, RC-equivariant | 26.0 min | 6.17 h |

Caduceus-PS costs almost exactly twice Caduceus-Ph, which is what
reverse-complement equivariance by parameter sharing should cost: the model
carries both strands through the network.

**`04_evaluate.py` then crashed**: `ValueError: Input contains NaN` inside
`roc_auc_score`. The deltas are saved; only the evaluation failed.

Two things follow, and the second matters more than the first.

**1. Non-finite scores are now handled and counted, not silently dropped.**
`per_element` excludes non-finite scores from each metric and reports `n_bad`
and `frac_bad` per element; `04_evaluate.py` prints the rate per score column
before any metric and warns above 5%. A metric computed on the surviving rows
of a mostly-NaN run would look publishable and mean nothing.

**2. The likely cause is dtype, and the two model families were not run the
same way.** HyenaDNA was scored in float32; both Caduceus runs used `--fp16`.
Mamba in half precision is a plausible source of non-finite values, and
HyenaDNA produced none. Until the rate is known, Caduceus's numbers are
provisional. If the rate is small the affected variants are dropped and
reported; if it is large the models must be rescored in float32, which on the
measured times would cost roughly 6 h and 12 h.

**On the load report.** Both checkpoints logged `lm_head.weight` and the
sixteen `mixer.mamba_rev` projections as MISSING and newly initialised. This is
expected rather than alarming: Caduceus ties its LM head to the token
embeddings and ties the reverse Mamba to the forward one, so those tensors are
absent from the checkpoint by design and are filled by `tie_weights()`. The
wrapper added in bc4b7c0 still calls the original `tie_weights(self)`, so the
tying happens. This should nonetheless be verified directly before the numbers
are quoted, since a randomly initialised LM head would make every masked
marginal meaningless.

### 2026-12-01 — Caduceus evaluated: PS works, Ph does not, and the finding replicates

The 21-element deltas from both Caduceus runs were evaluated in a separate
CPU notebook that takes the scoring run's output as an input, so no model was
re-scored. The two checkpoints behaved completely differently.

**Caduceus-Ph is unusable: every score is non-finite.**

| file | rows | raw | strand | mono_null | random_shift | nullcal | tri_null |
|---|---|---|---|---|---|---|---|
| scores_caduceus_ph | 29,404 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 | 1.00 |
| scores_caduceus_ps | 29,404 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 | 0.00 |

(fraction non-finite). Not a few bad positions: 100% against 0%. The load
report is the likely explanation. Both checkpoints list `lm_head` as missing
and newly initialised, but Caduceus-PS ties its head through the
reverse-complement-equivariant wrapper and so receives real weights, while
Caduceus-Ph's head is left as it was initialised. Without a pretrained masked
head there is no masked marginal to compute, which is a property of the
released checkpoint rather than a bug in this code. **This must be verified
against the checkpoint's config before it is stated in the paper.** Until then
Caduceus-Ph is excluded and the reason is recorded here, not quietly dropped.

**Caduceus-PS: the structural negative control passes exactly.**

`raw` and `strand` are identical to every digit (0.4917547834843907) in all
three GC strata, and the paired difference is exactly 0.0. The
forward-vs-reverse-complement Spearman of the raw delta is **1.0**. Caduceus-PS
is reverse-complement equivariant by parameter sharing, so strand
symmetrisation cannot change its score, and it does not. This is the cleanest
evidence we have that the scoring pipeline does what it claims: where there
must be no difference, there is none.

**Caduceus-PS, median per-element AUROC (n = 29,404, 21 elements):**

| score | AUROC | d vs raw | 95% CI | wins |
|---|---|---|---|---|
| raw | 0.4918 | — | — | — |
| strand | 0.4918 | 0.0000 | exact | 0 |
| mono_null | 0.5009 | 0.0117 | -0.0107 to 0.0296 | 12 |
| random_shift | 0.5116 | **-0.0033** | -0.0548 to 0.0230 | 10 |
| nullcal | 0.5266 | 0.0202 | -0.0127 to 0.0534 | 12 |
| tri_null | 0.5449 | 0.0219 | -0.0247 to 0.0589 | 13 |

The paired difference and the difference of medians disagree for
`random_shift` (AUROC higher than raw, paired difference negative). The paired
value is the one that matters, and it says **the negative control does not help
on Caduceus-PS** — unlike on HyenaDNA, where it gained 0.015 and beat the
dinucleotide correction. P5 therefore passes here and fails there.

**On GC-changing variants, one correction is significant:**

| stratum | score | AUROC | d vs raw | 95% CI | wins |
|---|---|---|---|---|---|
| gc_changing | mono_null | 0.5204 | 0.0224 | **0.0070 to 0.0481** | 16/21 |
| gc_changing | nullcal | 0.5250 | 0.0257 | -0.0009 to 0.0657 | 12/21 |
| gc_changing | tri_null | 0.5481 | 0.0253 | -0.0055 to 0.0648 | 14/21 |

This is the first interval in the project that excludes zero on a stratum that
matters, and it is the mononucleotide level, not the dinucleotide one.

**Abstention (P7) passes clearly:** coverage 0.529, precision@10% of 0.2029 for
nullcal against 0.1000 for raw at the same coverage — a gain of 10.3
percentage points against a threshold of 5.

**Predictions scored for Caduceus-PS:** P1 passes (the GC shortcut is present
at the predicted strength, unlike HyenaDNA where it failed at 1.174), P2
passes, P5 passes, P6 passes on its PS half (equivariance confirmed), P7
passes, P10 passes (order share 0.2161 < 0.25).

### The decomposition replicates across architectures

This is the result the paper rests on, and it now has two models behind it.

| stratum | model | mono | di | tri | order | order, renormalised |
|---|---|---|---|---|---|---|
| all | HyenaDNA | 0.3464 | 0.3051 | 0.1083 | 0.2321 | **0.2340** |
| all | Caduceus-PS | 0.3080 | 0.3057 | 0.0933 | 0.2161 | **0.2341** |
| gc_preserving | HyenaDNA | 0.2770 | 0.2985 | 0.1219 | 0.2739 | 0.2820 |
| gc_preserving | Caduceus-PS | 0.2921 | 0.3020 | 0.1060 | 0.2447 | 0.2590 |
| gc_changing | HyenaDNA | 0.3520 | 0.3036 | 0.0972 | 0.2216 | 0.2274 |
| gc_changing | Caduceus-PS | 0.3593 | 0.3095 | 0.0835 | 0.2135 | 0.2211 |

A causal implicit-convolution model and a masked bidirectional state-space
model, scored by different readouts, put the same share of their variant score
in order and position.

Two cautions for the write-up. The agreement on the pooled stratum (0.2340
against 0.2341) is closer than 21 elements can support and should be presented
as a coincidence of rounding, not as precision. **The durable claim is the
direction**: in both models the order share is *higher* on GC-preserving
variants and *lower* on GC-changing ones, so composition dominates most
exactly where the GC shortcut is available. That pattern is a prediction the
mechanism makes, and both models show it.

### 2026-12-01 (later) — why Caduceus-Ph fails, as far as the code shows

Caduceus's own `tie_weights`, read from the checkpoint's `modeling_caduceus.py`:

```python
def tie_weights(self):
    """Tie weights, accounting for RCPS."""
    self.maybe_weight_tie_mamba()
    if self.config.rcps:
        self.lm_head.set_weight(self.get_input_embeddings().weight)
    else:
        super().tie_weights()
```

The two checkpoints take different branches. Caduceus-PS has `rcps=True`, so
its head is filled explicitly from the input embeddings and is a real
pretrained head. Caduceus-Ph has `rcps=False` and falls through to the
transformers base method. The class never references `tie_word_embeddings`.
The `mamba_rev` tensors in both load reports are benign: the model ties the
reverse Mamba's projections to the forward ones when
`bidirectional_weight_tie` is set.

That explains why PS works. It does **not** yet prove why Ph produced
non-finite scores for every variant, and the paper must not claim it does.
Two candidate explanations remain:

1. **The head.** Ph's `lm_head` never receives usable weights, so the masked
   marginal is computed from an untrained or uninitialised projection.
2. **Numerics.** Ph was run in float16, as PS was, but Ph combines forward and
   reverse Mamba outputs by addition (`bidirectional_strategy: add`) while PS
   uses the RCPS channel split. Addition of two Mamba outputs is the more
   likely place for a half-precision overflow to become inf and then NaN.

**The deciding experiment is small.** Score Caduceus-Ph on one short element
(HBB, L = 187) in float32 and count non-finite values. Finite means the cause
was precision and the model can be recovered by rescoring in float32; still
NaN means the head, and Ph is excluded on a property of the released
checkpoint. The scoring itself takes about three minutes; the cost is the
`mamba-ssm` build the run has to pay first, about 75 minutes unattended.

Until that runs, the paper reports two models and records Ph as excluded with
both candidate reasons stated, rather than asserting either.

### 2026-12-01 — correction: which functional rate belongs to the analysis set

Two different values for P(functional | GC stratum) are committed in this
repository, and until now the wrong one was quoted in the README.

| row set | n | GC-preserving | GC-changing |
| --- | --- | --- | --- |
| all of `data/variants.tsv` | 39,140 | 0.1947 | 0.2606 |
| the 21 primary elements | 29,404 | **0.1599** | **0.2057** |

Both are correct on their own row set. The full file includes the replicate and
reverse-orientation elements (SORT1.2, LDLR.2, PKLR-48h, ZRSh-13h2, TERT-GBM,
TERT-GSc, TERT-GAa), which exist only to measure the experimental ceiling and
are not scored. `scripts/02_composition_and_ceiling.py` computes the rate on
`prim`, the primary subset, and writes 0.1599 / 0.2057 to
`results/composition_and_ceiling.json`.

The entry of 2026-11-30 above quotes 26.1% / 19.5% with chi-square 149.5. That
computation is reproducible and was not wrong, but it answers a question about a
row set the paper does not analyse. **The paper must use 20.6% against 16.0%.**
The README has been corrected and now states both with the reason.

The direction and the argument are unchanged: GC-changing substitutions are
functional more often, so a pooled metric rewards any score that tracks GC, and
the comparison stays inside GC strata.

Recorded here rather than fixed silently, because a reviewer recomputing either
number from the committed data would find the other one and be entitled to
distrust everything else.

### 2026-12-01 — pre-registration: does composition share predict where the correction helps?

Written **before** the analysis is run, on data already collected. This is a new
prediction on existing deltas, not a new experiment, and is labelled as such.

The mechanism says the correction removes a composition shortcut. If an
element's score is mostly composition, there is more shortcut to remove, so
nulling should help more there. If an element's score is mostly order, there is
little to remove and nulling should do little.

**P11.** Across the 21 elements, the per-element gain `d_auroc` of `nullcal`
over `raw` correlates **positively** with the per-element composition share
(`part_mono + part_di + part_tri`), equivalently **negatively** with the
`part_order` share. Threshold: Spearman rho <= -0.3 against the order share, in
both HyenaDNA and Caduceus-PS.

**What would count as failure.** |rho| < 0.3 in either model, or opposite signs
across the two models. Either outcome is reported.

**Why it matters.** If P11 holds, the composition share is a label-free
diagnostic: it predicts, without ground truth, whether a zero-shot score can be
trusted on a given element. That is a usable tool rather than a measurement, and
it recovers a conditional form of the accuracy claim that P3 killed — not
"calibration improves prediction", but "calibration improves prediction exactly
where the decomposition says it will".

Evidence that already points this way, and which P11 generalises from a
two-bin split to a continuous relationship: in both models the order share is
higher on GC-preserving variants and lower on GC-changing ones, and the only
interval excluding zero on Caduceus-PS is `mono_null` on GC-changing variants
(+0.0224, 16/21).

### 2026-12-01 — the Caduceus-Ph diagnostic answers one question and raises a better one

Kaggle `notebooka6dd48a6c3` version 4: Caduceus-Ph, three elements (HBB, HBG1,
TERT-HEK), 2,160 SNVs, K = 32, **float32**. Successful, 5,034.3 s, of which
about 4,320 s was the `causal-conv1d` and `mamba-ssm` build and about 11
minutes was scoring. Full-precision tables in
`results/diagnostic_caduceus_ph_fp32/`.

**The question asked.** In float16 every Caduceus-Ph score was non-finite
(1.0000 on all six columns) while Caduceus-PS had none. Two explanations were
recorded as open on 2026-12-01: an LM head that never receives pretrained
weights, or a float16 overflow in Ph's additive bidirectional path. The
deciding experiment was to rescore in float32 and count.

**The answer: precision caused the NaNs.**

```
--- caduceus_ph: non-finite score rate per column ---
raw=0.0000 strand=0.0000 mono_null=0.0000 random_shift=0.0000 nullcal=0.0000 tri_null=0.0000
```

Zero on every column, against 1.0000 on every column in float16. The first
candidate explanation is settled and the paper may state it.

**But the finite scores are degenerate, so the head hypothesis survives too.**
This was not the predicted outcome and is the more important half.

| element | raw | mono_null | random_shift | nullcal | tri_null |
| --- | --- | --- | --- | --- | --- |
| HBB | 0.4382 | 0.4730911983032874 | 0.4730911983032874 | 0.4730911983032874 | 0.4730911983032874 |
| HBG1 | 0.4523 | 0.5041061089448187 | 0.5041061089448187 | 0.5041061089448187 | 0.5041061089448187 |
| TERT-HEK | 0.5319 | 0.4988325514641304 | 0.4988325514641304 | 0.4988325514641304 | 0.4976543923912345 |

Three corrections built from different shuffle levels, plus a random-shift
control that is supposed to be a *negative* control, agreeing to sixteen
decimal places on every element. That can only happen if all the background
means are the same number. The decomposition says the same thing from the
other side: `part_di` is **exactly 0.0** and `part_mono` is 0.99989.

A model whose score is invariant to shuffling at mono, di and tri level is not
reading the sequence. That is what an LM head without pretrained weights would
produce — the hypothesis recorded earlier from `tie_weights` branching on
`config.rcps`. Float16 hid it behind NaNs; float32 exposed it.

**Caution on the decomposition rows.** They are medians over three elements, so
they can only land on 0, 0.5 or 1 when the per-element values are degenerate.
The 0.0 / 0.5 / 1.0 pattern across GC strata is partly that coarseness and is
not independent evidence. The exact 0.0 for `part_di` on the pooled row and the
identical AUROCs are.

**Decision.** Caduceus-Ph stays excluded, and the full 21-element float32 rerun
is **cancelled**: at roughly six GPU hours it would produce finite numbers that
are still meaningless. The paper gains the ability to state the exclusion as a
demonstrated property of the released checkpoint, with the degeneracy as the
evidence and the precision finding as a secondary observation, instead of
listing two unresolved candidate causes.

`fwd_rc_spearman_raw` is -0.3974 here, as expected: Ph is not
reverse-complement equivariant, while PS gives exactly 1.0.

**One thing this does not establish.** We have not read Ph's loaded head
weights directly. The evidence is behavioural — invariance to shuffling at
every level — and the paper should say so in those terms rather than asserting
that the head is random. Reading the tensor is a five-minute check and would
close it properly.

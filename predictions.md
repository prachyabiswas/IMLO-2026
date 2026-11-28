# Pre-registered predictions

**Commit this file before running the main experiments.** The commit timestamp is the
evidence that the predictions came first. Once committed, do not edit a prediction; add a
dated entry under "Amendments" instead.

> Every number below is a DRAFT placeholder. Replace each one with the value the team
> actually commits to, then commit. These are our research decisions, not borrowed ones.

---

## Fixed before any result is examined

**Primary experiment per element.** Five elements have more than one experiment. The
primary experiment for each is:

| Element | Experiments available | Primary (chosen) |
|---|---|---|
| TERT | TERT-HEK, TERT-GBM, TERT-GAa, TERT-GSc | TERT-HEK |
| SORT1 | SORT1, SORT1.2, SORT1-flip | SORT1 |
| LDLR | LDLR, LDLR.2 | LDLR |
| PKLR | PKLR-24h, PKLR-48h | PKLR-24h |
| ZRS | ZRSh-13, ZRSh-13h2 | ZRSh-13 |

The others are reported as robustness checks, not as independent elements.

**Inclusion rule.** SNVs only (`is_snv == true`), `ref_matches_hg38 == true`,
`tags >= ___` (fill in). Deletions are excluded from the primary analysis.

**Composition-controlled comparison.** Because every GC-neutral SNV is a transversion, the
primary contrast is:

- GC-changing transversions (A<->C, G<->T)
- versus GC-neutral transversions (A<->T, C<->G)

Transitions are analysed separately so that substitution type is not confounded with GC change.

**Models.** Primary: HyenaDNA (`hyenadna-small-32k`), autoregressive, character-level.
Secondary: ____ (fill in once confirmed to run on the available GPU).

**Shuffles.** K = 20 dinucleotide-preserving shuffles per sequence, seed 2026.

**Context window.** Element sequence with ___ bp of hg38 flank on each side (the prepared
FASTA provides 100 bp).

**Primary metric.** Spearman correlation between the model score and the MPRA `effect_log2`,
computed within each element and then summarised across elements.

---

## Predictions

Mark each as supported / not supported / inconclusive after the experiments, without editing
the original text.

**P1 — the shortcut is present in raw scores.**
Across all primary-experiment SNVs, the raw HyenaDNA variant score correlates with
`delta_gc` at |Spearman rho| > ____ . After null calibration this falls below ____ .

**P2 — calibration helps where composition changes, and does not hurt elsewhere.**
For GC-changing transversions, the Spearman correlation with MPRA effect improves in at
least ___ of the ___ primary elements, with a median gain of at least ____ . For GC-neutral
transversions, the median change is no worse than ____ .

**P3 — the synthetic AT titration separates the two scores.**
On `at_titration`, raw score versus AT fraction gives |Pearson r| > ____ . The calibrated
score gives |Pearson r| < ____ .

**P4 — motif identity survives calibration.**
On `motif_vs_scrambled`, the calibrated score still distinguishes the real motif from its
scramble for at least ___ of the 4 motifs (paired test, p < ____ ), showing that calibration
removes composition rather than all signal.

**P5 — abstention buys accuracy.**
Deferring the ___% of variants whose calibrated score is least separated from its own
shuffle null raises the Spearman correlation on the retained variants by at least ____ .

---

## What would falsify the central claim

- If P1 fails, there is no composition shortcut to remove on this data, and the project
  becomes a negative result: the audit's finding does not transfer to human MPRA scoring.
- If P2 fails while P1 holds, the shortcut exists but removing it does not improve agreement
  with measured effects, which would mean the shortcut is not what limits the score.
- If P4 fails, the correction removes real signal along with composition.

All three outcomes are reportable. Record whichever happens.

---

## Amendments

(Dated entries only. Never rewrite a prediction above.)

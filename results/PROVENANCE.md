# Provenance of the committed result tables

## `summary_by_gc_hyena.tsv`, `decomposition_hyena.tsv`

Produced by `scripts/04_evaluate.py` during the HyenaDNA scoring run of
2026-11-30 (Kaggle, Tesla T4 x2, 16,055 s wall clock, K = 32, 21 elements,
29,404 SNVs).

These two files were recovered from the run's output browser rather than
downloaded, so their provenance is stated explicitly:

- Values were read at full double precision from the output viewer, not
  retyped from the rounded tables printed in the log.
- Every AUROC in `summary_by_gc_hyena.tsv` was then checked against the
  log's own printout at three decimal places. All 18 agree exactly.
- Row and column counts were checked: 19 x 13 and 4 x 6 respectively.

`scripts/04_evaluate.py` now echoes every small result file verbatim between
BEGIN/END markers at the end of a run, so later runs need no recovery step.

## A note on the decomposition shares

The four parts of the decomposition sum to the observed score **exactly**, per
variant; `check_sums` in `src/nullcal/decompose.py` raises if they do not, and
`tests/test_core.py` covers it.

The shares in `decomposition_hyena.tsv` are a different quantity: the **median
across the 21 elements** of each level's share of the total absolute score.
Medians of ratios do not have to sum to one, and these do not:

| stratum | HyenaDNA | Caduceus-PS |
| --- | --- | --- |
| all | 0.9918 | 0.9231 |
| gc_preserving | 0.9712 | 0.9447 |
| gc_changing | 0.9744 | 0.9658 |

The shortfall differs between the models, which matters when the two are compared. The raw
median composition share is 0.7597 for HyenaDNA and 0.7070 for Caduceus-PS; renormalised
they are 0.7660 and 0.7659. Quoting the raw pair unlabelled would read as a failure to
replicate when it is an artefact of the median shortfall.

So "about three-quarters of the score is composition" is a statement about
median per-element shares, not an exact partition of a single number. The
paper must say which it means. Reporting 0.346 + 0.305 + 0.108 = 0.759 against
0.232 for order is correct as long as it is labelled as medians; renormalising
to make them sum to 1.0 would be a second, different claim and is not done
here.

## `summary_hyena.tsv` and `predictions_scorecard.tsv`

Built by `scripts/11_build_scorecard.py`:
- `summary_hyena.tsv` is extracted losslessly at full double precision from the
  `stratum == "all"` rows of `summary_by_gc_hyena.tsv` (both come from the same
  deterministic `summarize(df, SCORES, ref="raw")` call).
- `predictions_scorecard.tsv` compiles P1–P11 alongside measured HyenaDNA and
  Caduceus-PS values from `predictions.md`, `summary_by_gc_*.tsv`, and
  `decomposition_*.tsv`.

## HyenaDNA recovery and new experiments (2026-12-03)

Re-run on Kaggle T4 x2 (commit `45d577c` on `feature/audit-improvements`):
- `summary_by_gc_hyena.tsv` and `decomposition_hyena.tsv` matched the 2026-11-30
  committed tables to `0.00e+00` (exact double precision across all columns).
- Added full HyenaDNA evaluation tables: `glm_report.json`, `summary_hyena.tsv`,
  `per_element_auroc_hyena.tsv`, `risk_coverage_hyena.tsv`, `fdr_hyena.tsv`,
  `p11_elements_hyena.tsv`, and `p11_summary_hyena.tsv`.
- Added HyenaDNA synthetic suite (`K = 16`, 2,210 seqs): `synthetic_scores_hyena.tsv.gz`,
  `synthetic_summary_hyena.tsv`, `synthetic_report_hyena.json` (re-evaluated with
  positive vs. inverted sign check on `motif_vs_scrambled`).
- Added HyenaDNA window-width sweep (`K = 16`, `HBB`, `HBG1`, `TERT-HEK`):
  `window_sweep_hyena.tsv`.

## Caduceus-PS recovery and integration (2026-12-03)

Recovered from Kaggle GPU run (`caduceus_ps_all_results/`) and integrated alongside the
HyenaDNA evaluation tables:
- `decomposition_caduceus_ps.tsv` matched the 2026-11-30 committed table to `0.00e+00`, and
  overlapping rounded rows of `summary_by_gc_caduceus_ps.tsv` matched within `4.92e-05`.
- Merged `glm_report.json` so both top-level keys (`"hyena"`, `"caduceus_ps"`) are present
  together. Note: the raw Kaggle `glm_report.json["caduceus_ps"]["predictions"]` flags
  recorded `P5 = false` (from an unpaired `auroc["random_shift"] <= auroc["strand"] + 0.01`
  check prior to fixing `scripts/04_evaluate.py` to use the paired median difference
  `d = -0.0033`) and `P6 = false` (prior to checking RC equivariance `sym_gap <= 1e-3` for
  `caduceus_ps`); `scripts/11_build_scorecard.py` and `predictions_scorecard.tsv` reflect the
  corrected paired/model-specific criteria.
- Added full Caduceus-PS evaluation tables: `summary_caduceus_ps.tsv`, full 18-row
  `summary_by_gc_caduceus_ps.tsv` (`all`, `gc_preserving`, `gc_changing` with CIs),
  `per_element_auroc_caduceus_ps.tsv`, `risk_coverage_caduceus_ps.tsv`, `fdr_caduceus_ps.tsv`,
  `p11_elements_caduceus_ps.tsv`, `p11_summary_caduceus_ps.tsv`, and
  `window_sweep_caduceus_ps.tsv`.
- Added Caduceus-PS synthetic probe suite (`K = 8`, `pll_stride = 4`, `--fp16 --gpus 2`,
  `7,013.69 s` wall time): `synthetic_scores_caduceus_ps.tsv.gz`,
  `synthetic_summary_caduceus_ps.tsv`, and `synthetic_report_caduceus_ps.json`.

## Still external / optional

- Raw per-variant score tables (`scores_*.tsv.gz`) and `results/deltas/` are excluded by
  `.gitignore` and reside only in the Kaggle run artifacts.
- The Caduceus-Ph `lm_head` tensor stdout diagnostic sits in the external Kaggle Cell 3 log.

`scripts/05_figures.py` supports both `glm_report.json` and fallback `summary_by_gc_*.tsv`
tables so all figures render both HyenaDNA and Caduceus-PS side-by-side.

# Choosing which figures to keep

The draft now carries all nine figures. That puts the body at **14 pages against a limit of
10**, so about four pages have to go. This file is for making that cut quickly.

Figures are numbered in document order. `figure_contact_sheet.png` shows all nine at once.

## What each one is doing

| # | File | Section | The claim it carries | Page cost |
|---|---|---|---|---|
| 1 | `figS1_sort1_orientation.png` | The data | The 0.958 ceiling is assay noise, not the construct: the SORT1 enhancer cloned backwards agrees with itself at 0.80, against 0.85 between replicates | ~0.5 |
| 2 | `fig4_auroc_overview.png` | Baseline | Every score in the study sits in a band of width 0.09 around chance while the ceiling stands at 0.96 | ~0.4 |
| 3 | `fig0_method_schematic.png` | Null calibration | The whole method end to end, shuffles and nesting in one frame | ~0.4 |
| 4 | `fig1b_nested_identity.png` | Decomposition | Why the four-part split is attribution and not arithmetic | ~0.5 |
| 5 | `fig1_decomposition.png` | Results | Three-quarters of the score is composition, and two unrelated models agree | ~0.4 |
| 6 | `fig2_order_share.png` | Results | Order share is higher where no GC shortcut exists — the direction the mechanism predicts | ~0.4 |
| 7 | `fig3_paired_auroc.png` | Results | Calibration moves elements both ways; the median gain is residue, not a shift | ~0.4 |
| 8 | `figS2_gc_ratio.png` | Results | The correction does remove the GC magnitude inflation (1.17 and 1.35 down to ~1.06) | ~0.4 |
| 9 | `fig5_risk_coverage.png` | Deployment | Calibrated scores hold higher precision across the coverage range; the gain is from abstaining | ~0.4 |

## Overlaps and dependencies

- **3 and 4 are the same artwork.** Figure 4 is panel B of Figure 3, cropped. Keep one.
  Figure 3 shows the method as a whole and is the better single choice if only one survives;
  Figure 4 is more legible because it is twice the scale.
- **5 and 6 are the same quantity at different cuts.** Figure 5 is the pooled four-part split,
  Figure 6 is the order part alone by GC stratum. Figure 6 is the one that carries the
  mechanism claim, but it means little without Figure 5 first.
- **2 is load-bearing.** It is the only place the GC baseline, both models, and the ceiling
  appear together, and the paper's argument is that comparison. Cutting it costs the most.
- **8 and 9 are the only two positive results in the report.** 8 says the method does what it
  claims mechanically; 9 says a pipeline that keeps these scores can recover something by
  abstaining. Neither is FDR-corrected and both are framed that way in the text.

## Before cutting anything

Each of Figures 1, 3, 6, 7, 8 and 9 has a paragraph of prose written to introduce it. Dropping
the figure means dropping that paragraph too, or the text is left pointing at a figure that is
not there. Search the draft for `Fig. N` and `Figure N` and clear both. After that, renumber:
figure numbers are written literally in the captions and in the prose, so removing Figure 3
leaves 4 through 9 one number too high.

One suggested cut that reaches 10 pages — drop 1, 3, 6 and 7 with their lead paragraphs,
keeping 2, 4, 5, 8, 9. That keeps the baseline comparison, the method, the headline
decomposition, and both positive results. It is one option and not a recommendation; the
choice of what the paper argues is the authors'.

## Do not shrink figures to make room

Earlier drafts were squeezed until the decomposition bars were unreadable. Cut words or cut
whole figures; leave the surviving ones at a size that stays readable at 12 pt double spacing.

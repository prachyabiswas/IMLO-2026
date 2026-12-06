# NullCal-gLM

**Sequences that only count nucleotides: compositional shortcuts in genomic language models, and a training-free null calibration**

[![tests](https://github.com/prachyabiswas/IMLO-2026/actions/workflows/tests.yml/badge.svg)](https://github.com/prachyabiswas/IMLO-2026/actions/workflows/tests.yml)
[![licence: MIT](https://img.shields.io/badge/licence-MIT-blue.svg)](LICENSE)
[![paper](https://img.shields.io/badge/paper-PDF-b24400.svg)](paper/IMLO_Report.pdf)
[![code ZIP](https://img.shields.io/badge/submission-code%20ZIP-555.svg)](IMLO2026_NullCal_code.zip)

IMLO Fall 2026 submission · **Apurbo Kumar** (BUET) · **[Prachya Biswas](https://github.com/prachyabiswas)** (BRAC University) · **[Siddhartha Hrishit Chakraborty](https://github.com/Begula31415)** (BUET)

Zero-shot genomic language models score non-coding variants without task-specific training, and they do it badly. This repository measures **why**: a nested hierarchy of count-preserving shuffles splits any gLM variant score into four parts that sum to it exactly, and roughly three-quarters of the magnitude turns out to be nucleotide composition. The correction that removes it works, and still does not recover accuracy.

**Contents** — [The result](#the-result) · [Research question](#research-question) · [Background](#background) · [Method](#method) · [Data](#data) · [Repository layout](#repository-layout) · [Running it](#running-it) · [Paper and submission](#paper-and-submission) · [Citation and data terms](#citation-and-data-terms)

---

## The result

21 elements, 29,404 SNVs, two architectures that share no design assumptions.

| | HyenaDNA | Caduceus-PS |
|---|---|---|
| Architecture | causal, implicit-convolution | masked, bidirectional, RC-equivariant SSM |
| Mononucleotide share | 34.6% | 30.8% |
| Dinucleotide share | 30.5% | 30.6% |
| Trinucleotide share | 10.8% | 9.3% |
| **Composition, total** | **75.9%** | **70.7%** |
| **Order and position** | **23.2%** | **21.6%** |
| Order share, renormalised | 0.2340 | 0.2341 |
| Raw median AUROC | 0.495 | 0.492 |
| Largest gain from calibration | — | +0.039 |
| Survives BH FDR at q < 0.05 | no | no |

Two models built on opposite principles land on the same split. The largest improvement anywhere in the study is +0.039 AUROC, and after Benjamini–Hochberg correction across the 36 comparisons tested, **nothing reaches q < 0.05**.

Source tables: `results/decomposition_hyena.tsv`, `results/decomposition_caduceus_ps.tsv`, `results/fdr_*.tsv`.

> **On the medians.** These are *median per-element* shares, so they sum to `0.992` and `0.923` rather than `1.0`. Renormalised, the two architectures agree to four decimals — `0.7660` against `0.7659` for composition. Per variant the four parts sum to the observed delta **exactly**; see `results/PROVENANCE.md`.

**What the calibration does and does not buy.** Removing dinucleotide composition reduces GC bias — prediction `P2` passes on both models — but fails to recover useful accuracy, and `P3` fails on both. Both outcomes were written down before the scoring ran.

---

## Research question

Zero-shot gLM variant scores are known to perform poorly on saturation-mutagenesis data. **Why?**

We answer by splitting the score itself. A nested hierarchy of count-preserving shuffles (mononucleotide ⊂ dinucleotide ⊂ trinucleotide) divides any gLM variant score into four parts that sum exactly to the observed value: what mononucleotide composition explains, what dinucleotide composition adds, what trinucleotide composition adds, and what is left over for order and position.

The comparison is made **within GC strata**, not pooled. In this dataset GC-changing substitutions are functional more often than GC-preserving ones — **20.6% against 16.0%** on the 21 primary elements (`results/composition_and_ceiling.json`), the same direction in 28 of 29 experiments — so a pooled metric rewards any score that tracks GC, which is exactly the signal the correction removes. Comparing inside a stratum removes that confound and keeps the result interpretable whichever way it falls.

> The rates 26.1% / 19.5% quoted in `predictions.md` are the same quantity computed over **all 39,140 rows** of `data/variants.tsv`, which include the replicate and reverse-orientation elements used only for the ceiling. The analysis set is the 21 primary elements (29,404 SNVs), so **20.6% / 16.0% are the figures the paper must use**. Both are correct on their own row set; only one matches the analysis.

---

## Background

Genomic language models are used to score non-coding variants without task-specific training. A 2026 audit (Cheng and Zhang, *The Mechanistic Invariance Test*, arXiv:2604.06549) reported that gLM likelihoods correlate strongly with raw AT/GC content and that the models separate functional motif arrangements from scrambled controls only weakly. That audit evaluated bacterial sigma-70 promoters and synthetic sequences, proposed no correction, and did not test human sequence.

Two 2025 papers establish the failure this project explains. Tang, Somia, Yu and Koo (*Genome Biology* 26, article 203) scored zero-shot gLMs on the CAGI5 subset of this same Kircher dataset and reported Pearson *r* of 0.064 for HyenaDNA and 0.002 for GPN, against 0.510 for supervised Enformer. Tomaz da Silva et al. (*Nature Genetics* 57:2589) occupy the same post-hoc, no-retraining slot as this work, on the same dataset, and beat the reconstruction score — using a *distance*-matched background rather than a composition-matched one.

What is new here is not that the score fails, nor that one can subtract a background from a language-model score; inverse-folding stability scores already carry a global amino-acid-frequency term. It is the **decomposition**: an exact, additive split of the score by the order of sequence statistics it depends on. Nobody has reported how much of a gLM variant score is composition. This repository reports that number.

The work does three things:

1. States a precise condition under which a shuffle-based correction removes a composition shortcut, and proves it.
2. Measures the shortcut on real human regulatory variants with measured effects.
3. Tests a training-free correction and an abstention rule, with ablations — and reports where both fail. The dinucleotide-level correction did **not** reach its pre-registered accuracy threshold, and a random-shift control that should not have helped did. See `predictions.md`.

---

## Method

For a sequence `x`, let `S(x)` be the model's log-likelihood. For a fixed order `k`, generate `K` independent shuffles of `x` preserving its exact k-let counts (Euler / Altschul–Erickson algorithm), and define

```
S_null(x) = S(x) - (1/K) * sum_r S(shuffle_k^(r)(x))
```

**Claim.** If `S(x) = f(k-let counts of x) + g(x)`, then `S_null` removes `f` exactly, in expectation and per sample, because every shuffle has identical k-let counts. The residual is the part of the score that depends on order beyond k-lets.

This does not teach a model positional logic. It isolates whatever positional signal the model already has, so the shortcut no longer inflates or masks it.

**Variant score.** For a variant, the calibrated effect is `S_null(alt) - S_null(ref)`.

**The same object, older than it looks.** Because `S` is a log-likelihood, the correction is a log-odds score against a composition-matched background:

```
S_null(x) = log [ P(x) / geometric-mean_r P(shuffle_k^(r)(x)) ]
```

That is the form a BLOSUM substitution matrix has had since 1992 — `log(observed / expected under the background)`, which is why a W-W match scores +11 and an A-A match +4 — and the form a BLAST E-value has had since 1990. What is new here is the setting: the unit scored is a whole regulatory sequence, so the background cannot be looked up in a table and has to be generated by shuffling.

**k-level decomposition.** The preserving sets nest — trinucleotide inside dinucleotide inside mononucleotide — so the score splits into parts that sum to it exactly:

```
Delta = part_mono + part_di + part_tri + part_order
      = m1       + (m2-m1) + (m3-m2)  + (Delta-m3)
```

where `mK` is the mean score change over backgrounds preserving K-lets. This answers a sharper question than "did the correction help": it measures how far up the hierarchy of sequence statistics a model's variant scores are explained, and what is left over for genuine positional grammar. See `src/nullcal/decompose.py`.

**Strand handling.** Averaging the forward and reverse-complement scores is reported as a *stability* measure for variant scoring, since a substitution changes both strands — not as a fix for strand-blindness. Averaging forces the two orientation scores to be equal by construction, so it cannot be evaluated by the orientation-preference test.

**Abstention.** Defer a variant when its calibrated score does not separate from its own shuffle null distribution at a conformal quantile threshold. Report a risk-coverage curve.

---

## Data

| Dataset | Source | Role |
|---|---|---|
| Kircher et al. (2019) saturation mutagenesis MPRA | [satMutMPRA portal](https://kircherlab.bihealth.org/satMutMPRA/) | 44,647 measured variant effects in 21 human regulatory elements (29 experiments) |
| Synthetic probe suite | `scripts/make_synthetic_suite.py` | 2,210 sequences testing composition, motif identity, position, spacing, strand |

See `data/README.md` for how to obtain and prepare both, and `data/VERIFICATION.md` for the rebuild check: the MPRA table was prepared by two independent routes and compared cell by cell, 4 differing cells out of 580,411, all of them clipped sequence context at an element edge on deletion rows.

---

## Repository layout

```
paper/
  IMLO_Report.pdf       the submission draft — the authoritative version
  README.md             format rules, scoring rubric, open items, review findings
  SOURCES.md            every citation with a verified link and which version to cite
  FIGURES.md            what each figure claims, its page cost, which pairs overlap
IMLO2026_NullCal_code.zip   the submission archive (Python only; rebuild before submitting)

predictions.md          pre-registered predictions (committed BEFORE the experiments ran)
experiment_log.md       dated log: what changed, why, what happened
figures/                all 9 paper figures, with a mapping in `figures/README.md`
notebooks/              Kaggle / Colab runners (`01_score_gpu.py`, `02_evaluate_cpu.py`)

src/nullcal/
  shuffle.py            k-let preserving Euler shuffle at any k, matched backgrounds
  decompose.py          the nested k-level decomposition
  nullcal.py            background construction and the per-variant score columns
  scorers.py            HyenaDNA, Caduceus-Ph, Caduceus-PS, NT-500, and a composition mock
  composition.py        gLM-free baselines: GC, CpG, Markov 0/1/2
  evaluate.py           per-element metrics, bootstrap, BH FDR, GC strata, abstention
  cost.py               GPU-second scaling, cloud cost estimates, the decision rule
  synthetic.py          synthetic probe suite scoring and BH evaluation
  window_sweep.py       fixed-window sensitivity sweep (`w`) for context reach
  data.py               loading, element reconstruction, primary-experiment choices

scripts/
  00_smoke_test.py      model check, K chosen by measurement, run-time estimate
  01_prepare_data.py .. 05_figures.py    data, baselines, scoring, evaluation, figures
  06_figure_decomposition.py     headline decomposition figures from committed tables alone
  07_cost_and_decision_rule.py   cost table and decision rule, JSON and TSV
  08_score_synthetic.py          score the 2,210-sequence synthetic suite (--gpus N)
  09_p11_composition_vs_gain.py  test P11: composition share against d_auroc per element
  10_window_sweep.py             sweep fixed window half-width w across elements
  11_build_scorecard.py          compile the P1-P11 pre-registration scorecard
  12_figure_schematic.py         draw the method and decomposition schematic (fig0)
  recover_from_log.py            parse BEGIN/END log blocks into results/ safely
  make_submission_zip.py         package the submission archive, Python-only enforced
  build_reference.py             build and cross-check data/elements_hg38.fasta
  prepare_kircher.py             portal download -> annotated variant table

tests/test_core.py      31 CPU tests: shuffle counts, nesting, uniformity, decomposition
data/
  elements.fa           21 element sequences, GRCh37, the primary build
  variants.tsv          29,404 SNVs with measured effects
  elements_hg38.fasta   GRCh38 reference for the independent cross-check
  VERIFICATION.md       how the dataset was checked, and against what
results/                committed tables, FDR, scorecard, synthetic runs (`.tsv` / `.json`)
                        raw per-variant `scores_*.tsv.gz` and `deltas/` excluded by .gitignore
```

---

## Running it

```bash
pip install -r requirements.txt
python -m pytest -v tests                       # 31 CPU unit tests, no model weights needed

# Rebuild every committed CPU analysis and figure (no model, no GPU, seconds):
python scripts/02_composition_and_ceiling.py
python scripts/07_cost_and_decision_rule.py
python scripts/11_build_scorecard.py
python scripts/05_figures.py
python scripts/06_figure_decomposition.py
python scripts/12_figure_schematic.py

# GPU environment (see requirements-gpu.txt; Mamba needs --no-build-isolation):
python scripts/00_smoke_test.py --model caduceus_ps
python scripts/03_score_glm.py --model caduceus_ps --K 32 --fp16
python scripts/04_evaluate.py                    # + optional scripts/09_p11_composition_vs_gain.py
python scripts/08_score_synthetic.py --model caduceus_ps --K 8 --batch 256 --fp16 --pll-stride 4 --gpus 2
python scripts/10_window_sweep.py --model caduceus_ps --K 16 --fp16 --device cuda
```

**Frozen experimental parameters**

- **Genome build:** `GRCh37` (`data/elements.fa`, `data/variants.tsv`). GRCh38 lift-over reverses `MSMB`, so it is kept only as a cross-check in `data/elements_hg38.fasta`.
- **Shuffles per site and level:** `K = 32`, chosen by measurement in `00_smoke_test.py` for under 10% null-mean noise-to-signal.
- **Variant quality filters:** minimum MPRA barcode count `10` (Amendment A2, drops 505 SNVs) and exclusion of `i = 0` boundary positions (Amendment A3, 61 SNVs).
- **Random seeds:** `2026` for scoring and synthetic suite generation; `0` for per-element tie-breaking and bootstrap CIs.

Order matters in one place: `predictions.md` must be committed before `03_score_glm.py` is run. A metric chosen after seeing the numbers is not pre-registered, and the commit dates show which came first.

The GRCh38 cross-check route is separate and optional:

```bash
python scripts/make_synthetic_suite.py --out data --seed 2026
python scripts/prepare_kircher.py --input GRCh38_ALL.tsv --out data \
    --reference data/elements_hg38.fasta --flank 5
```

---

## Paper and submission

The report is `paper/IMLO_Report.pdf` — 10 body pages, 12 in total, MLA. `paper/README.md` carries the format rules, the judging rubric, and the verification of every number in the draft against `results/`.

The code archive is `IMLO2026_NullCal_code.zip`. IMLO accepts Python only, which `scripts/make_submission_zip.py` enforces twice: once when filtering and once by re-checking the finished archive. **Rebuild and commit it after any change to the code**, or the archive and the repository drift apart.

```bash
python scripts/make_submission_zip.py
```

---

## Citation and data terms

Two different lists serve two purposes. This one is what you are **obliged** to cite if you
use this repository: the data, the models whose weights it runs, and the algorithms it
depends on. The paper's scholarly bibliography is separate — 13 sources, each with a verified
link and a note on which version to cite, in [`paper/SOURCES.md`](paper/SOURCES.md).

**Data**

- Kircher M, Xiong C, Martin B, et al. "Saturation mutagenesis of twenty disease-associated regulatory elements at single base-pair resolution." *Nature Communications* 10, article 3583 (2019). doi:10.1038/s41467-019-11526-w. Raw data: GEO GSE126550. Released under the Fort Lauderdale principle; the source publication must be cited for any use.
- Reference sequence retrieved from the UCSC Genome Browser REST API (hg38).

**Models whose weights this code runs**

- Nguyen E, Poli M, Faizi M, et al. "HyenaDNA: Long-Range Genomic Sequence Modeling at Single Nucleotide Resolution." *Advances in Neural Information Processing Systems* 36 (2023), 43177–201.
- Schiff Y, Kao C-H, Gokaslan A, et al. "Caduceus: Bi-Directional Equivariant Long-Range DNA Sequence Modeling." *Proceedings of the 41st International Conference on Machine Learning*, PMLR 235 (2024), 43632–48.

**Algorithms and prior work this depends on**

- Jiang M, Anderson J, Gillespie J, Mayne M. "uShuffle: a useful tool for shuffling biological sequences while preserving the k-let counts." *BMC Bioinformatics* 9, 192 (2008). The k-let preserving shuffle.
- Cheng B, Zhang J. "The Mechanistic Invariance Test: Genomic Language Models Fail to Learn Positional Regulatory Logic." arXiv:2604.06549 (2026). The audit that motivated this work.

To cite this repository itself, see `CITATION.cff` or use GitHub's **Cite this repository** button.

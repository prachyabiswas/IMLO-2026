# Journal Expansion Roadmap (`NullCal-gLM` v2)

Living checklist for elevating the IMLO 2026 submission into a peer-reviewed journal paper (target tier: *Genome Biology* / *Bioinformatics* / *PLOS Computational Biology* / *Nature Methods* Analysis).

**Execution rule:** Finish **Phase 1 & Phase 2 locally (CPU)** *before* running **Phase 3 on Kaggle GPU**, so every GPU run computes all required ablations, window widths, and controls in a single pass.

---

## Status Overview

| Phase | Scope | Environment | Status |
| --- | --- | --- | --- |
| Phase 1 | Core mathematical & evaluation upgrades (`src/nullcal/`) | Local CPU | `[x]` Done (32/32 tests + HyenaDNA audit) |
| Phase 2 | Datasets, native context flanks & conservation baselines | Local CPU + UCSC/Ensembl/eQTL public data | `[x]` Done (33/33 tests + 21-element ctx2k, conservation, ClinVar, GTEx eQTL) |
| Phase 3 | Multi-architecture & cross-context GPU scoring (`nt500`, `caduceus_ps`, `ctx2k`, ClinVar, eQTL) | Kaggle GPU (T4 / P100 / L4) | `[ ]` Ready (`scripts/03_score_glm.py`, `scripts/17_score_windows.py`) |
| Phase 4 | Readout comparison (embeddings vs. LM head) & mechanistic biology | Kaggle GPU + Local CPU | `[ ]` Not started |
| Phase 5 | Journal manuscript figures, tables & IMRaD rewrite | Local | `[ ]` Not started |

---

## Phase 1 — Mathematical & Statistical Upgrades (Local CPU First)

Do these **before** any new GPU scoring run so the pipeline records everything cleanly and existing unit tests stay green (`pytest tests`).

- [x] **1.1 Separate `nullcal_diff` vs. `1 / s_di` variance scaling** (`src/nullcal/evaluate.py`, `scripts/13_phase1_local_audit.py`)
  - Added `abstention_comparison(df)` comparing `nullcal_diff` (`strand - m_di`) vs. `nullcal` (`(strand - m_di) / s_di`) vs. `raw`.
  - *HyenaDNA finding (`results/scores_hyena.tsv.gz`):* At full coverage, `nullcal_diff` lifts top-10% precision (`0.1145 -> 0.1727`), but at 43.4% coverage `nullcal` (`z`-scored: `0.1429`, AUROC `0.5052`) outperforms unscaled `nullcal_diff` (`0.1250–0.1333`, AUROC `0.4700–0.4746`), proving `1 / s_di` variance scaling contributes materially.
- [x] **1.2 Clarify `random_shift` characterization** (`src/nullcal/nullcal.py`)
  - Updated docstring/comment to accurately reflect that `random_shift` matches element GC and `(Ref -> Alt)` `gc_change` while mismatching the local `[i-w, i+w]` sequence context.
- [x] **1.3 Variance ($R^2$) decomposition & sign-cancellation diagnostics** (`src/nullcal/decompose.py`)
  - Added `variance_decomposition(parts)` (`cov_share_*` and sequential OLS `seq_r2_*` both summing identically to `1.0`) plus `cancellation_ratio` and `oppose_mono_order_frac`.
  - *HyenaDNA finding:* `seq_r2_part_order = 0.1542` (only `15.4%` of score variance, vs. `84.6%` explained by nested `k`-lets) and `cancellation_ratio = 1.52` (`47.9%` of variants have opposing `part_mono` and `part_order` signs).
- [x] **1.4 Richer evaluation metrics & hierarchical weighting** (`src/nullcal/evaluate.py`)
  - Added `auprc`, `auprc_baseline`, `spearman_signed`, `pearson_abs/signed`, and `weighted_element_summary(pe)`.
  - *HyenaDNA finding:* Weighted AUROC stays near chance (`0.4839` raw -> `0.5036` nullcal) and signed `spearman` median is `+0.0053` raw / `+0.0203` nullcal.
- [x] **1.5 True flank vs. core-motif separation (`w = 0` ablation)** (`src/nullcal/shuffle.py`)
  - Relaxed `matched_background` minimum check to `w >= k - 1`, enabling `half_width=0` for `kind="mono"`.
- [x] **1.6 Cross-tokenizer window parity (`w = 5` support)** (`scripts/03_score_glm.py`)
  - Added `--half-width` and `--out-tag` CLI flags to `03_score_glm.py` so single-nt models can be scored at `w = 5` (matching `nt500`) or `w = 0`.
- [x] **1.7 Promoter vs. enhancer & cell-type stratification** (`src/nullcal/data.py`, `src/nullcal/evaluate.py`)
  - Added `ELEMENT_METADATA` and `regulatory_class_summary(df)`.
  - *HyenaDNA finding:* Enhancers (`n = 11`) retain `25.6%` sequential-$R^2$ order variance (`28.2%` $L_1$) and gain AUPRC under NullCal (`0.0995 -> 0.1486`), whereas promoters (`n = 10`) retain only `12.6%` (`21.3%` $L_1$, AUPRC `0.2353 -> 0.2223`).

---

## Phase 2 — Additional Datasets & Baselines (Local CPU + Public Downloads)

Prepare these locally **before** launching Kaggle scoring jobs.

- [x] **2.1 Native genomic context FASTAs for the 21 Kircher loci** (`scripts/14_phase2_context_and_conservation.py`)
  - Extracted `±2,000 bp` GRCh37/hg19 flanks around all 21 `PRIMARY_ELEMENTS` into `data/elements_ctx2k.fa` (`4,187–4,600 bp`, `offset = 2000`) and `data/elements_ctx2k.tsv`, staying under `nt500`'s `6,000 bp` token limit while restoring native context.
- [x] **2.2 Evolutionary conservation & supervised baselines on all 21 elements** (`scripts/14_phase2_context_and_conservation.py`, `results/phase2_baselines_comparison.tsv`)
  - Pulled `100%` coverage of UCSC `phyloP100wayAll` and `phastCons100way` across all `29,404` Kircher SNVs (`data/conservation_21elements.tsv.gz`).
  - Baselines: `phastCons100` reaches `w_auroc = 0.5979`, `w_auprc = 0.4255`, `precision_top10 = 0.3647`; `loeo_cons_seq` reaches median `AUROC = 0.6011` (`w_auroc = 0.6008`), vs. `loeo_seq_only` median `AUROC = 0.5611` (`w_auroc = 0.5439`).
- [x] **2.3 Positive-control dataset: Coding / Splice vs. Non-coding ClinVar SNVs** (`scripts/15_prepare_clinvar_control.py`, `data/clinvar_variants.tsv`, `data/clinvar_windows.fa`)
  - Curated `808` high-confidence (`2+ submitters` / `expert panel`) SNVs in `401 bp` GRCh37 windows: `coding` (`300`: 150 Path / 150 Ben, `gc_win_auroc = 0.5209`), `splice` (`300`: 150 Path / 150 Ben, `gc_win_auroc = 0.4496`), and strictly non-coding `noncoding` (`208`: 58 Path / 150 Ben).
  - *Baseline finding (`results/phase2_clinvar_baselines.tsv`):* `coding` and `splice` have near-chance window-GC confound, whereas `noncoding` Pathogenic SNVs sit in elevated-GC regions (`0.5163` vs `0.4423`, raw `baseline_gc_win_auroc = 0.6789`).
- [x] **2.4 Orthogonal non-coding regulatory benchmark** (`scripts/16_prepare_eqtl_benchmark.py`, `data/eqtl_variants.tsv`, `data/eqtl_windows.fa`, `scripts/17_score_windows.py`)
  - Curated `600` GTEx SuSiE fine-mapped SNVs (`300 GTEx_blood`, `300 GTEx_liver`) in `401 bp` GRCh38 windows comparing high-confidence causal eQTLs (`PIP >= 0.90`, mean `PIP ~ 0.981`) against low-PIP LD-credible-set controls (`PIP <= 0.02, cs_size >= 30`, mean `PIP ~ 0.008`).
  - *Baseline finding (`results/phase2_eqtl_baselines.tsv`):* Strong endogenous GC confounding (`0.5290` vs `0.4400` in Blood, `baseline_gc_win_auroc = 0.7306`; `0.5239` vs `0.4288` in Liver, `baseline_gc_win_auroc = 0.7383`), directly motivating `NullCal` de-biasing beyond plasmid MPRAs.
  - Added `window_variant_score` (`src/nullcal/nullcal.py`) and unified Phase 3 runner (`scripts/17_score_windows.py`) verified with `MockScorer` across `ctx2k`, `clinvar`, and `eqtl`.

---

## Phase 3 — Kaggle GPU Scoring Campaigns

Run only after Phase 1 & Phase 2 scripts pass unit tests locally (`MockScorer` dry runs).

- [ ] **3.1 Scaled & Transformer gLMs on Kircher 21 elements (matched `w = 5`, `--fp16`)**
  - Score **`nt500`** (`InstaDeepAI/nucleotide-transformer-v2-500m-multi-species`, already in `src/nullcal/scorers.py`).
  - Score **`hyena`** and **`caduceus_ps`** at `w = 5` (for apples-to-apples comparison against `nt500`) and run `w = 0` on `hyena` / `caduceus_ps` (at least on a 5–10 element panel if budget-constrained).
  - Add and score at least one **BPE / large / MSA-based model** (priority order: **`GPN-MSA`** or **`DNABERT-2`**, plus **`NT-2.5B`** or **`Evo`** if T4/L4 VRAM permits).
- [ ] **3.2 Native genomic context experiment (`±2 kb` / `±8 kb`)**
  - Score `hyena`, `caduceus_ps`, and `nt500` on padded genomic windows for a focused locus panel (`FOXE1`, `HNF4A`, `TCF7L2`, `SORT1`, `HBB`, `RET`, `BCL11A` — or all 21 elements if runtime allows).
- [ ] **3.3 Positive-control & orthogonal benchmark scoring**
  - Run the nested `k`-level decomposition (`K = 16` or `32`) on **ClinVar coding/splice vs. non-coding** and **lentiMPRA / fine-mapped eQTLs** across `hyena`, `caduceus_ps`, and `nt500`.
  - Measure empirical `0.7 <= |z| <= 1.3` escalation fraction on **Caduceus-PS** (`scores_caduceus_ps.tsv.gz`) and re-run synthetic probes at `K = 32` for both models.

---

## Phase 4 — Mechanism, Readout Comparison & Biology

- [ ] **4.1 Representation vs. LM-head ablation (`logits` vs. `embeddings`)**
  - Decompose **frozen last-hidden-state L2/cosine variant shifts** (and linear probe predictions across layers) alongside **inter-position dependency scores** (Tomaz da Silva et al.) on the same elements to determine whether composition dominates *only* the LM head or *internal representations* too.
- [ ] **4.2 Motif-level biological analysis of `NullCal` winners vs. losers**
  - Run **JASPAR / FIMO** TF-binding motif disruption scores on elements where NullCal improves accuracy (`HNF4A`, `TCF7L2`, `RET`, `IRF6`) vs. degrades (`FOXE1`, `HBB`, `BCL11A` GC-preserving).
- [ ] **4.3 Root-cause tensor audit of `Caduceus-Ph`**
  - Inspect exact layer weights / activations (`lm_head`, norm layers, fp16 overflow site) explaining `NaN` in fp16 and `part_di == 0` in fp32.

---

## Phase 5 — Journal Manuscript & Release

- [ ] **5.1 Restructure from 10-page MLA report to full journal IMRaD format** (Abstract, Introduction, Results, Discussion, Methods, Data/Code Availability).
- [ ] **5.2 Publish clean Zenodo/GitHub release** with reproducible environment lockfile, scripts, and per-variant summary statistics.

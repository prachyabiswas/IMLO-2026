# What is a genomic language model's variant score made of?

**An exact k-level decomposition, and what it says about zero-shot variant effect prediction**

Apurbo Kumar (BUET) · Prachya Biswas (BRAC University) · Siddhartha Hrishit Chakraborty (BUET)

IMLO Fall 2026 · Draft of 2026-12-01

---

> **This is a scaffold, not the submission.**
>
> Every number below is real and traced to a committed artifact. The prose is a
> placeholder: the team rewrites all of it in their own words before submission.
> Do not submit these sentences.
>
> Markers used:
> - `[PENDING]` — a number or claim that depends on a run that has not finished.
> - `[TEAM]` — a decision or a piece of writing assigned to one of the authors. The
>   assignments, priorities and deadline live outside this repository, in the team's
>   working doc.
> - `[CHECK]` — a claim that must be verified against a source before it is submitted.

---

## Abstract

Zero-shot genomic language models (gLMs) score a non-coding variant by the change in
sequence likelihood it induces. On saturation-mutagenesis data these scores are known to
perform near chance, and recent work has established *that* they fail. We ask what the
score is *made of*.

We decompose any gLM variant score exactly, by the order of sequence statistics it depends
on. A nested hierarchy of count-preserving shuffles — mononucleotide inside dinucleotide
inside trinucleotide — splits the score into four parts that sum to the observed value for
every variant, with no fitting and no held-out set. On 21 human regulatory elements and
29,404 single-nucleotide variants, about three-quarters of the score magnitude is k-let
composition and roughly 23% is order and position. Two architectures that share no
component — a causal implicit-convolution model and a masked bidirectional state-space
model — divide their scores almost identically: renormalised, 0.7660 against 0.7659 for
composition and 0.2340 against 0.2341 for order. In both
models the order share is *higher* on GC-preserving substitutions and lower on GC-changing
ones, which is the direction the mechanism predicts, since GC-changing substitutions are
exactly where a composition shortcut is available.

The practical consequence is negative and worth stating plainly: removing the composition
does not recover the task. Across both models and all strata the largest improvement in
median per-element AUROC is 0.026, and the only two intervals that exclude zero are +0.023
and +0.022 — against a measured replicate ceiling of 0.958 on the same elements. The share
of the *score* that is composition is large; the share of the *error* it accounts for is
small. Zero-shot gLM variant scores on this data are not a good signal buried under a
compositional one — the signal is largely absent.

`[TEAM]` Rewrite. Keep the two-move structure: (1) here is what the score is made of,
(2) here is why fixing it does not help.

---

## 1. Introduction

`[TEAM]` Full rewrite. The argument to preserve, in order:

1. gLMs are proposed as zero-shot variant effect predictors. The appeal is that no labels
   are needed.
2. On saturation-mutagenesis MPRA data they perform close to chance. This is established,
   not ours.
3. The open question is *why*. A score near chance can fail in many ways, and the failure
   mode determines whether the approach is fixable.
4. We answer by splitting the score itself into the orders of sequence statistics it
   depends on. The split is an identity, not a model.
5. The answer: about three-quarters composition. And removing it does not help, which
   closes a door the field would otherwise spend effort on.

**Contributions.**

- An exact, additive decomposition of a gLM variant score by k-let order, which holds per
  variant and requires no training (§3).
- The first measurement of how much of a gLM variant score is composition: ~76%, with
  ~23% order, on 21 elements and 29,404 SNVs (§5.1).
- Replication across two architectures with no shared components, agreeing on the order
  share and, more importantly, on its *direction* across GC strata (§5.2).
- A negative result reported with its pre-registration intact: composition-matched
  calibration does not recover the task, and three of ten pre-registered predictions
  failed (§6).

---

## 2. Related work

`[TEAM]` This section decides whether a reviewer believes the paper is novel. Write it
early in the paper and write it honestly. The three papers below must each be named and
distinguished; burying any of them will be read as concealment.

**Zero-shot gLMs fail on this data.** Tang, Somia, Yu and Koo (*Genome Biology* 2025,
26:203) evaluated zero-shot gLMs on the CAGI5 subset of the Kircher saturation-mutagenesis
MPRA — the same data we use — across four elements. HyenaDNA reached Pearson *r* = 0.064 in
HepG2 and 0.021 in K562; GPN reached 0.002; the strongest gLM, NT 2.5B, reached 0.125.
Supervised Enformer reached 0.510 and 0.685 on the same task. They also showed that a
CLS-token probe is only marginally better than bag-of-dinucleotide frequencies. Our AUROC
of 0.495 is an independent replication of their finding, extended from 4 elements to 21.

**The closest prior work, and how we differ.** Tomaz da Silva et al. (*Nature Genetics*
2025, 57:2589–2602) occupy the same methodological slot we do: post-hoc, no retraining,
applicable to any pretrained gLM, evaluated on the Kircher data (nine promoters, 8,635
variants). Their variant influence score beats the reconstruction score we decompose.

The distinction must be stated in the introduction, not left to this section:

| | Tomaz da Silva et al. 2025 | This work |
|---|---|---|
| Background | distance-matched | composition-matched |
| Output | a better variant score | an account of what the score contains |
| Claim | prediction improves | prediction does not improve, and here is why |

We are not competing with their score and we do not beat it. We explain a property of the
score they replace. `[TEAM]` Say this plainly; do not hedge it.

**Shuffles are old.** Altschul and Erickson (1985) introduced k-let-preserving shuffles for
sequence significance testing and already treated the trinucleotide case. We use the
Euler-walk construction. Nothing about the shuffle machinery is new here.

**Shuffles against gLM likelihoods are not new either.** DART-Eval (NeurIPS 2024) compared
gLM likelihoods against dinucleotide-shuffled controls. It evaluated bacterial sigma-70
promoters and synthetic sequences, worked at the level of whole elements rather than single
variants, proposed no correction, and did not test human regulatory sequence.

**Composition correction exists on the protein side.** Inverse-folding stability scores
(`ProteinMPNN-ddG`, `ESMif-ddG`; Dutton et al. 2024; Kassem et al. 2025, arXiv:2506.05596)
already subtract an unfolded-state reference term based on single-residue / amino-acid
frequencies, rather than sequence-specific $k$-let-matched shuffles of the full element.
Subtracting a composition term from a language-model score is therefore not novel in kind;
what is specific here is generating a *sequence-specific* $k$-let-matched ensemble for each
regulatory element when no global residue table exists.

**Log-odds against a background** is the standard form of a biological sequence score —
Gribskov et al. (1987), BLOSUM, Karlin–Altschul. Our calibrated score is of exactly this
form, which we present as a reason to trust it, not as novelty.

**What is new.** Not the shuffles, not the models, not the data, not the observation that
the score fails. What is new is the decomposition: an exact additive split of a gLM variant
score by the order of sequence statistics it depends on, and the resulting measurement.
Nobody has reported how much of a gLM variant score is composition.

---

## 3. Method

### 3.1 Null calibration

Let `S(x)` be a gLM's score for a variant in sequence context `x`. Define

```
S_null(x) = S(x) - (1/K) * sum_k S(shuffle_k(x))
```

where `shuffle_k` preserves the k-let counts of `x` in a fixed window around the variant.

**The condition under which this works.** If the score decomposes as

```
S(x) = f(k-let counts of x) + g(x)
```

then every shuffle shares the same k-let counts, so every shuffle shares the same `f`.
Subtracting their mean cancels `f` exactly and leaves `g`. The correction removes a
composition shortcut precisely when the shortcut is a function of the preserved counts.

**Log-odds form.** `S` is a log-probability, so

```
S_null(x) = log[ P(x) / (prod_k P(shuffle_k(x)))^(1/K) ]
```

a log-odds score against a composition-matched background — the same form as BLOSUM and
BLAST E-values. `[TEAM]` This connection is worth one paragraph: it says the calibrated
score is a normal object, not an invention.

**Compositional bound at single-nucleotide resolution.** Let $c_k(x)$ be the vector of
$k$-let counts in an element of length $L$, and write the compositional part of the score
as $f(c_k(x)/L)$ with Lipschitz constant $M_k$ with respect to the $\ell_1$ norm on
normalized $k$-let frequencies. A single-nucleotide substitution at an interior position
alters at most $k$ overlapping $k$-mers (removing $k$ reference $k$-mers and inserting $k$
alternate $k$-mers), so $\|c_k(\text{alt}) - c_k(\text{ref})\|_1 \le 2k$. Consequently:

```
|f(alt) - f(ref)|  <=  (2k / L) * M_k
```

For $k = 1$ (GC content), $|\Delta\text{GC}| \le 1$, so GC fraction shifts by at most
$1/L$. Across our 21 primary elements ($L = 187\text{–}601\text{ bp}$, median $486\text{ bp}$),
$1/L$ spans **$0.166\%\text{–}0.535\%$** (median **$0.206\%$**) — **$93\times\text{–}301\times$
smaller** (median $243\times$) than a $50\text{ percentage-point}$ whole-sequence AT/GC
sweep (`30%` to `80%`). This bound explains why a dramatic whole-sequence composition effect
shrinks by two orders of magnitude at variant resolution, yet still accounts for roughly
three-quarters of the small raw gLM variant delta when the underlying positional signal $g$
is itself weak.

### 3.2 The nested decomposition

Run the same construction at three levels and define

```
m1 = mean mononucleotide-shuffled score
m2 = mean dinucleotide-shuffled score
m3 = mean trinucleotide-shuffled score
```

Then for `Delta`, the observed score:

```
Delta = m1 + (m2 - m1) + (m3 - m2) + (Delta - m3)
      = part_mono + part_di + part_tri + part_order
```

The four parts sum to `Delta` **exactly, for every variant**. There is no fit, no
regression, no held-out set, and nothing to overfit. `check_sums` in
`src/nullcal/decompose.py` raises if the identity fails, and `tests/test_core.py` covers it.

Because each level's shuffle set is nested inside the previous one, each part is the
*additional* explanatory power of that order of statistic. `part_order` is the remainder:
everything that survives trinucleotide matching.

### 3.3 The fixed window

Shuffles are applied in a fixed window of half-width `w` around the variant. `w = 2` for
single-nucleotide tokenisers: it covers every k-let up to k = 3 that touches the variant
position. For the 6-mer tokeniser of Nucleotide Transformer, `w = 5`, because a token can
span up to five bases either side; `required_half_width` is a scorer attribute and a window
below the minimum raises.

**This choice is load-bearing and must be reported as such.** `part_order = Delta − m3`. A
wider window leaves more real context inside the shuffles, so `m3` moves closer to `Delta`
and `part_order` shrinks. The 23% figure is relative to `w = 2`. Comparing an order share
measured at `w = 2` against one measured at `w = 5` is a confound in the headline number,
not a footnote. §5.4 reports the window sweep that quantifies this.

### 3.4 Evaluation

Metrics are computed **within GC strata**, never pooled. On the 21 primary elements,
GC-changing substitutions are functional more often than GC-preserving ones — 20.6% against
16.0% — so a pooled metric rewards any score that tracks GC, which is the signal the
correction removes. Comparing inside a stratum removes the confound and keeps the result
interpretable whichever way it falls.

Reported statistics are the **median per-element** AUROC and Spearman correlation, with
95% confidence intervals from an element-level bootstrap (21 elements as the resampling
unit). "Wins" counts elements where the corrected score beat the raw one. Non-finite scores
are excluded from each metric and the rate is reported per element; a metric computed on
the surviving rows of a mostly-non-finite run would look publishable and mean nothing.

---

## 4. Experimental setup

**Data.** Kircher et al. saturation-mutagenesis MPRA. 21 primary regulatory elements,
187–601 bp, GC content 0.28–0.78, 29,404 single-nucleotide variants. Labels: 4,039
functional (p < 1e-5 and |effect| >= 0.1), 17,202 non-functional (p > 0.1), the remainder
unlabelled and excluded from AUROC. Preparation and verification: `data/README.md`,
`data/VERIFICATION.md`.

**A measured ceiling.** Four elements have independent replicate measurements. Using one
replicate to predict the other gives a median AUROC of **0.958** (LDLR 0.977, SORT1 0.922,
PKLR 0.963, ZRSh-13 0.953). The task is learnable on this data; 0.5 is not an inherent
limit. This number is what makes the gLM result interpretable rather than merely
disappointing.

**Models.**

| model | readout | sequences per position | precision | wall clock |
|---|---|---|---|---|
| HyenaDNA | causal, both strands | (1+3K) x 4 x 2 = 776 | float32 | 4.46 h |
| Caduceus-PS | masked, RC-equivariant | (1+3K) x 2 = 194 | float16 | 6.17 h |
| Caduceus-Ph | masked | (1+3K) x 2 = 194 | float16 | 3.07 h (excluded) |

K = 32 shuffles per level. Work scales as the sum of squared element lengths.
Caduceus-PS costs almost exactly twice Caduceus-Ph, which is what reverse-complement
equivariance by parameter sharing should cost: the model carries both strands through the
network.

**Caduceus-Ph is excluded, and we can say why.** In float16 every score was non-finite —
100%, against 0% for Caduceus-PS. A float32 diagnostic on three elements (2,160 SNVs)
found two things:

1. *Half precision caused the non-finite values.* In float32 the non-finite rate is zero on
   every score column.
2. *The finite scores are degenerate.* `mono_null`, `random_shift` and `nullcal` are
   identical to sixteen decimal places on all three elements, and the decomposition puts
   `part_di` at exactly 0.0 with `part_mono` at 0.99989. All three shuffle levels return
   the same background mean, so the model's masked marginal does not distinguish a sequence
   from its shuffles — including from a random-shift control that is supposed to be a
   negative control.

A score invariant to shuffling at every level is not reading the sequence. The checkpoint's
own `tie_weights` branches on `config.rcps`: PS (rcps=True) fills its LM head explicitly
from the input embeddings, Ph (rcps=False) falls through to the base method. The behaviour
is what an LM head without pretrained weights would give.

`[CHECK]` The evidence is behavioural, not a direct read of the loaded head tensor. Write
it in those terms — "the score is invariant to shuffling at every level, which is what an
unfilled head would produce" — rather than asserting the head is random. Reading the tensor
is a five-minute check and would let us say it outright.

Full-precision tables: `results/diagnostic_caduceus_ph_fp32/`. The 21-element float32 rerun
was considered and cancelled: it would cost about six GPU hours and produce finite numbers
that are still meaningless.

---

## 5. Results

### 5.1 Composition baselines beat the models

| score | column in `composition_summary.tsv` | median per-element AUROC | 95% CI |
|---|---|---|---|
| GC changed (yes/no) | `comp_gc` | **0.5355** | 0.5234 – 0.5445 |
| Base frequency | `comp_markov0` | 0.5195 | 0.5004 – 0.5613 |
| 1st-order Markov | `comp_markov1` | 0.5112 | 0.4854 – 0.5279 |
| CpG gained or lost | `comp_cpg` | 0.4968 | 0.4556 – 0.5054 |
| 2nd-order Markov | `comp_markov2` | 0.4996 | 0.4916 – 0.5196 |
| HyenaDNA, raw | — | 0.4947 | 0.4540 – 0.5405 |
| Caduceus-PS, raw | — | 0.4918 | 0.4659 – 0.5393 |

A single binary feature — did this substitution change the GC content — separates
functional from non-functional variants better than either gLM's full likelihood score.
`[TEAM]` This belongs in the abstract.

**Multiple-testing control (Benjamini-Hochberg FDR).** Applying BH FDR across the 21
elements (`results/composition_fdr.tsv`) confirms that `comp_gc` passes `q < 0.05` on `4/21`
elements when pooled, but drops to **`0/20`** inside `gc_preserving` and **`0/21`** inside
`gc_changing` (both within-stratum and globally across strata/baselines). Stratifying by GC
completely removes the apparent composition signal.

### 5.2 The decomposition, and its replication

| stratum | model | mono | di | tri | order | order, renormalised |
|---|---|---|---|---|---|---|
| all | HyenaDNA | 0.3464 | 0.3051 | 0.1083 | 0.2321 | **0.2340** |
| all | Caduceus-PS | 0.3080 | 0.3057 | 0.0933 | 0.2161 | **0.2341** |
| GC-preserving | HyenaDNA | 0.2770 | 0.2985 | 0.1219 | 0.2739 | 0.2820 |
| GC-preserving | Caduceus-PS | 0.2921 | 0.3020 | 0.1060 | 0.2447 | 0.2590 |
| GC-changing | HyenaDNA | 0.3520 | 0.3036 | 0.0972 | 0.2216 | 0.2274 |
| GC-changing | Caduceus-PS | 0.3593 | 0.3095 | 0.0835 | 0.2135 | 0.2211 |

Figure 1 (`figures/fig1_decomposition.png`), Figure 2 (`figures/fig2_order_share.png`).

**Two cautions that must survive into the final text.**

1. *The shares are medians across 21 elements, and medians of ratios do not sum to one.*
   The four parts sum to the score exactly *per variant*; the medians do not, and the
   shortfall is not the same for the two models:

   | stratum | HyenaDNA | Caduceus-PS |
   |---|---|---|
   | all | 0.9918 | 0.9231 |
   | GC-preserving | 0.9712 | 0.9447 |
   | GC-changing | 0.9744 | 0.9658 |

   This matters for the headline number. The *raw* median composition share is 0.7597 for
   HyenaDNA and 0.7070 for Caduceus-PS, which look like different answers. Renormalised,
   they are **0.7660 and 0.7659** — the same answer to three decimal places, with order at
   0.2340 and 0.2341. So "about three-quarters is composition" is a statement about the
   **renormalised** share, and the paper must say which it means every time. Quoting 0.76
   for one model and 0.71 for the other, both unlabelled, would look like a failure to
   replicate when it is an artefact of the median shortfall.
2. *The agreement 0.2340 vs 0.2341 is closer than 21 elements can support.* Present it as
   a coincidence of rounding. The durable claim is the **direction**: in both models the
   order share is higher on GC-preserving variants and lower on GC-changing ones.
   Composition dominates most exactly where the GC shortcut is available. That is a
   prediction the mechanism makes, and two architectures show it.

### 5.3 The correction does not recover the task

HyenaDNA, median per-element AUROC, all SNVs:

| score | AUROC | d vs raw | 95% CI | wins |
|---|---|---|---|---|
| raw | 0.4947 | — | — | — |
| strand | 0.4939 | -0.0001 | -0.0036 – 0.0125 | 10 |
| nullcal (di) | 0.5033 | 0.0056 | -0.0213 – 0.0357 | 11 |
| mono_null | 0.4973 | 0.0116 | -0.0233 – 0.0286 | 12 |
| random_shift | 0.5065 | 0.0149 | -0.0113 – 0.0284 | 11 |
| tri_null | 0.5144 | **0.0231** | **0.0039 – 0.0490** | 15 |

Caduceus-PS, median per-element AUROC:

| stratum | score | AUROC | d vs raw | 95% CI | wins |
|---|---|---|---|---|---|
| all | nullcal | 0.5266 | 0.0202 | -0.0127 – 0.0534 | 12 |
| all | random_shift | 0.5116 | **-0.0033** | -0.0548 – 0.0230 | 10 |
| GC-changing | mono_null | 0.5204 | **0.0224** | **0.0070 – 0.0481** | 16/21 |
| GC-changing | tri_null | 0.5481 | 0.0253 | -0.0055 – 0.0648 | 14/21 |

Exactly two intervals in the whole study exclude zero: trinucleotide nulling on HyenaDNA
pooled (+0.0231, CI 0.0039 – 0.0490, 15 of 21 elements) and mononucleotide nulling on
Caduceus-PS GC-changing variants (+0.0224, CI 0.0070 – 0.0481, 16 of 21). The largest
point estimate anywhere is larger — +0.0262, trinucleotide nulling on HyenaDNA
GC-preserving variants — but its interval runs from −0.0430 to +0.0779 and says nothing.

Both supported gains are real and both are small. Against a replicate ceiling of 0.958, a
gain of 0.023 from a base of 0.495 does not make the score usable. Moreover, after
Benjamini–Hochberg FDR correction across each model's `(stratum, score)` family
(`results/fdr_hyena.tsv`, `results/fdr_caduceus_ps.tsv`), HyenaDNA pooled `tri_null` vs `raw`
shifts from uncorrected Wilcoxon $p = 0.0319$ to $q = 0.4485$, and Caduceus-PS `mono_null` in
`gc_changing` shifts from uncorrected Wilcoxon $p = 0.0101$ to $q = 0.1519$ (no calibrated
score remains significant at $q < 0.05$ in any stratum for either model).

**This is the paper's central negative claim.** Three-quarters of the score is composition,
and removing it buys about two AUROC points. The share of the score that is composition and
the share of the error it explains are different quantities, and conflating them is the
mistake the decomposition exposes. The remaining order-dependence is also largely
uninformative about function.

### 5.4 Controls

**The structural negative control passes exactly.** Caduceus-PS is reverse-complement
equivariant by parameter sharing, so strand symmetrisation cannot change its score — and it
does not. `raw` and `strand` are identical to every digit (0.4917547834843907) in all three
GC strata; the forward-vs-reverse-complement Spearman of the raw delta is exactly 1.0.
Where there must be no difference, there is none.

**The random-shift control disagrees across models.** On HyenaDNA it gained +0.0149 pooled
and beat the dinucleotide correction, which it should not have — a pre-registered failure
(P5). On Caduceus-PS the paired difference is −0.0033: it does not help. On HyenaDNA
GC-preserving variants it actively *hurts*, −0.0145 with a CI excluding zero. `[TEAM]` Do
not average these away. Report that the negative control behaves inconsistently and say
what that limits.

**Abstention.** Both models pass pre-registered `P7`: on **HyenaDNA** (`results/glm_report.json`),
abstaining at `|z| < 1` keeps coverage `0.434` and raises top-10% precision from `0.0870`
(`raw`) to `0.1429` (`+5.6 pp`); on **Caduceus-PS** (`predictions.md`), coverage is `0.529`
and precision rises from `0.1000` to `0.2029` (`+10.3 pp`).

**Window sensitivity (both models measured).** Sweeping fixed half-width `w` across `HBB`,
`HBG1`, and `TERT-HEK` (`K = 16`, `results/window_sweep_hyena.tsv`,
`results/window_sweep_caduceus_ps.tsv`) shows `part_order` decaying monotonically as wider
windows trap more local structure inside shuffles: on HyenaDNA, `0.1944` (`w=2`), `0.1606`
(`w=5`), `0.1397` (`w=10`), `0.1210` (`w=20`), and `0.1008` (`w=40`), while `part_mono` rises
from `0.3474` to `0.6610` and `nullcal` AUROC stays flat (`0.482 -> 0.480`). Caduceus-PS
replicates the same decay: `part_order` drops from `0.2002` (`w=2`) through `0.1753` (`w=5`),
`0.1526` (`w=10`), and `0.1323` (`w=20`) to `0.0869` (`w=40`), while `part_mono` rises from
`0.4001` to `0.7449` and `nullcal` AUROC stays near flat (`0.5404 -> 0.5566`). Both models
retain some $>40\text{ bp}$ context dependence, but it carries negligible variant-effect signal.

**Does composition share predict where the score fails (`P11`)? Failed on both models.**
Pre-registered in `predictions.md` (`rho <= -0.3` required). Across the 21 elements
(`results/p11_summary_hyena.tsv`, `results/p11_summary_caduceus_ps.tsv`), Spearman correlation
between `part_order` and `d_auroc` is `+0.0143` ($p = 0.951, q = 0.951$) pooled on HyenaDNA
(`+0.0421` in `gc_preserving`; `+0.2468`, $p = 0.281, q = 0.843$ in `gc_changing`) and
`+0.0234` ($p = 0.920, q = 0.920$) pooled on Caduceus-PS (`-0.3308`, $p = 0.154, q = 0.463$
in `gc_preserving`; `+0.1675`, $p = 0.468, q = 0.702$ in `gc_changing`). Neither model yields
a significant pooled relationship; composition share cannot be used as a label-free predictor
of calibration gain.

**Synthetic probe suite (2,210 sequences; HyenaDNA `K = 16`, Caduceus-PS `K = 8`).** Both
models reproduce the same structural behaviour across `results/synthetic_summary_hyena.tsv`
and `results/synthetic_summary_caduceus_ps.tsv`:
- `at_titration`: HyenaDNA `raw` Pearson $r = +0.6013$ ($q = 1.46 \times 10^{-53}$) collapses to
  `nullcal` $r = +0.0133$ ($q = 0.909$); Caduceus-PS `raw` $r = +0.3741$ ($q = 3.37 \times 10^{-18}$)
  collapses to `nullcal` $r = +0.0471$ ($q = 0.799$). Both pass the synthetic
  composition-removal check (`|r| < 0.15`).
- `strand_flip` `Ebox` palindrome check: max `|fwd - rc| = 9.16e-06` (HyenaDNA) and `0.0`
  (Caduceus-PS, exact RC equivariance).
- `motif_vs_scrambled`: after calibration, HyenaDNA shows `1/4` motifs positive (`GCbox`:
  `+0.868`, `72%` wins, $q = 4.16 \times 10^{-4}$), `1/4` significantly *inverted* (`CCAAT`:
  `-0.604`, `30%` wins, $q = 4.91 \times 10^{-3}$), and no `TATA`/`Inr`, `position_scan`, or
  `spacing` effect ($q \ge 0.601$); Caduceus-PS shows `0/4` BH-significant motifs (`nullcal_diff`
  $q \ge 0.238$), `median_part_order_share_mvs = 0.0228`, and no `position_scan` or `spacing`
  effect ($q \ge 0.961$).

### 5.5 Compute cost, scalability, and clinical decision rule

`[TEAM]` Rewrite in our own words. Numbers trace to `results/cost_and_decision_rule.tsv` and
`results/cost_and_decision_rule.json` (`scripts/07_cost_and_decision_rule.py`).

**Measured runtime and cloud cost estimates.** Scaling from the Kaggle Tesla T4 runs
(29,404 SNVs across 21 elements: HyenaDNA `16,055 s`, Caduceus-PS `22,212 s` at `K = 32`
across 3 nested levels; estimated on-demand T4 cloud rate `$0.35 / GPU-hr`):

| regime | HyenaDNA (s / 1k SNVs) | HyenaDNA (21 el, est. USD) | Caduceus-PS (s / 1k SNVs) | Caduceus-PS (21 el, est. USD) |
|---|---|---|---|---|
| `K = 0` raw (+RC) | 5.63 s | 0.046 h (`$0.02`) | 7.79 s | 0.064 h (`$0.02`) |
| `K = 8` NullCal (di) | 50.66 s | 0.414 h (`$0.14`) | 70.09 s | 0.572 h (`$0.20`) |
| `K = 20` NullCal (di) | 118.21 s | 0.966 h (`$0.34`) | 163.54 s | 1.336 h (`$0.47`) |
| `K = 32` NullCal (di) | 185.76 s | 1.517 h (`$0.53`) | 256.99 s | 2.099 h (`$0.73`) |
| `K = 32` 3-level decomp | 546.01 s | 4.460 h (`$1.56`) | 755.41 s | 6.170 h (`$2.16`) |
| Selective 2-stage gate (di) | 58.18 s | 0.475 h (`$0.17`) | 80.50 s | 0.657 h (`$0.23`) |

For sparse clinical scoring (1 observed alt allele per locus rather than 3 saturation
alts; `1.5x` causal, `3.0x` masked per-SNV cost):
- **Targeted 1,000-SNV regulatory panel (`K = 32` di-NullCal):** `0.077 h` (`$0.03` est.)
  on HyenaDNA; `0.024 h` (`$0.01` est.) under the two-stage gate.
- **50,000-variant clinical WES triage (`K = 32` di-NullCal):** `3.87 h` (`$1.35` est.) on
  HyenaDNA and `10.71 h` (`$3.75` est.) on Caduceus-PS; reduced to `1.21 h` (`$0.42` est.)
  and `3.35 h` (`$1.17` est.) with the selective two-stage gate (`68.7%` compute savings).

**Actionable decision rule.**
1. *Primary triage verdict:* Do not deploy zero-shot HyenaDNA or Caduceus-PS likelihood
   deltas alone for clinical variant classification (AUROCs `0.495` and `0.492`, below the
   single-feature `comp_gc` baseline `0.536` and far below the `0.958` ceiling).
2. *Conditional calibration + abstention gate (when a pipeline already uses gLM scores):*
   Compute `K = 0` raw+RC (`~5.6–7.8 s / 1k` saturated); restrict `K = 8` dinucleotide
   NullCal (`19%` noise/signal) to **GC-changing** variants (`66.7%` of SNVs, where
   mono+dinucleotide shares reach `65.6%` in HyenaDNA and `66.9%` in Caduceus-PS); escalate
   to `K = 32` (`9%` noise/signal) only on borderline candidates near `|z| = 1.0`; and
   **abstain whenever `|z_nullcal| < 1.0`** (keeping `43.4%` coverage on HyenaDNA with
   top-10% precision `0.0870 -> 0.1429`, and `52.9%` coverage on Caduceus-PS with
   `0.1000 -> 0.2029`, both passing P7).

**Failure modes requiring human or automated QC checks.**
1. *Degenerate LM head (`Caduceus-Ph`):* `100%` NaN in `fp16`, or `part_di = 0.0` and
   identical `mono_null` / `random_shift` / `nullcal` in `fp32` (`00_smoke_test.py` requires
   `med_sd > 0`; `04_evaluate.py` flags non-finite rate `> 5%`).
2. *Causal index-0 blindness (`i = 0`):* `61` SNVs at element start are invisible on the
   forward strand of causal gLMs (excluded in Amendment A3).
3. *Strand asymmetry:* Non-equivariant models disagree across strands (`P6`); always average
   forward and RC deltas or use RC-equivariant architectures.
4. *Window-width leakage:* Wider fixed windows (`±w`) retain local motifs in shuffles and
   pull `m3` toward `Delta`; report `required_half_width` explicitly.
5. *Low-barcode assay noise & assembly mismatch:* Filter `< 10` barcodes (`505` SNVs, `1.7%`,
   A2) and verify reference match `1.000` against lift-over inversions (`MSMB`).

---

## 6. What we got wrong

Eleven predictions were frozen before the results they test (`predictions.md`); full
scorecard in `results/predictions_scorecard.tsv`. Three failed (`P1` HyenaDNA, `P3`, `P5`
HyenaDNA):

| ID | Criterion | HyenaDNA | Caduceus-PS | Outcome |
|---|---|---|---|---|
| `P1` | `raw` GC ratio $\ge 1.3$ | `1.174` (FAIL) | `1.354` (PASS) | MIXED (`1/2`) |
| `P2` | `nullcal` GC ratio in `[0.8, 1.2]` | `1.071` (PASS) | `1.063` (PASS) | PASS |
| `P3` | `nullcal d_auroc >= 0.02`, CI excludes 0 | `+0.0056`, lo `-0.0213` (FAIL) | `+0.0202`, lo `-0.0127` (FAIL) | FAIL |
| `P4` | `nullcal >= mono_null` AUROC | `0.5033 >= 0.4973` (PASS) | `0.5266 >= 0.5009` (PASS) | PASS |
| `P5` | `random_shift <= strand + 0.01` | `0.5065 vs 0.4939` (FAIL) | `d = -0.0033` (PASS) | MIXED (`1/2`) |
| `P6` | PS RC-equivariant; Hyena fwd/RC $\rho < 0.9$ | $\rho = 0.813$ (PASS) | `raw == strand`, $\rho = 1.0$ (PASS) | PASS |
| `P7` | Abstention $\|z\| < 1$ top-10% gain $\ge 5\text{ pp}$ | `+5.6 pp` (`0.087 -> 0.143`) (PASS) | `+10.3 pp` (`0.100 -> 0.203`) (PASS) | PASS |
| `P8` | All gLM AUROCs $< 0.70$ | max `0.5144` (PASS) | max `0.5449` (PASS) | PASS |
| `P9` | `nullcal >= raw` in both GC strata | `+0.0178`, `+0.0146` (PASS) | `+0.0390`, `+0.0257` (PASS) | PASS |
| `P10` | `part_order` share $< 0.25$ | `0.2321` (PASS) | `0.2161` (PASS) | PASS |
| `P11` | $\rho(\text{part\_order}, d_{\text{auroc}}) \le -0.3$ | `+0.0143` ($q=0.951$) (FAIL) | `+0.0234` ($q=0.920$) (FAIL) | FAIL |

- **P1** failed for HyenaDNA: the GC shortcut ratio was 1.174, outside the predicted band.
  It passed for Caduceus-PS.
- **P3 failed.** This was the accuracy claim: dinucleotide-level calibration did not reach
  its pre-registered improvement threshold. The paper's original primary claim was
  "calibration improves variant effect prediction." It is not supported and has been
  withdrawn.
- **P5 failed** on HyenaDNA: a random-shift control that should not have helped, did, and
  beat the dinucleotide correction. It passed on Caduceus-PS.

The change of primary claim is dated and reasoned in `predictions.md`, after the data that
forced it. `[TEAM]` Keep this section. A pre-registration with three visible failures is
more credible than ten silent passes, and a reviewer who finds the failures themselves will
trust nothing else in the paper.

---

## 7. Limitations

1. **Two models, one data set.** Both are small gLMs. Nothing here establishes the share
   for a 2.5B-parameter model or for a different task.
2. **The window is a parameter, not a constant.** `part_order` depends on `w`; see §3.3
   and §5.4.
3. **The shares are medians.** They do not sum to one and must not be presented as a
   partition of a single number.
4. **Caduceus-Ph is excluded** on behavioural evidence that its masked marginal is
   invariant to shuffling at every k-level, which we attribute to an LM head that receives
   no pretrained weights. We have not read the head tensor directly (§4).
5. **MPRA is not the genome.** Episomal reporter activity is a proxy for regulatory
   function.
6. **AUROC on a 13.7% positive rate** is a coarse instrument. The Spearman correlations
   against measured effect size are reported alongside and are uniformly near zero.

---

## 8. Conclusion

`[TEAM]` Rewrite. The claim to land, in one sentence: a zero-shot gLM variant score on
this data is about three-quarters k-let composition, the proportion replicates across two
unrelated architectures, and removing the composition does not make the score usable — so
the failure is not a contamination problem to be debiased, and effort is better spent
elsewhere.

---

## Reproducibility

Code, data preparation, pre-registration and result tables: `github.com/prachyabiswas/IMLO-2026`.
`results/PROVENANCE.md` records how each committed table was produced and verified.
Large intermediates (`results/deltas/`, `scores_*.tsv.gz`) are excluded and regenerate from
`scripts/03_score_glm.py` at the pinned commit.

## Author contributions

`[TEAM]` Required. One sentence per author, written by the team.

## Use of AI assistance

`[TEAM]` Required and not optional. State plainly which parts of the work used an AI
assistant and in what role — literature search, code drafting, debugging, analysis design,
draft prose — and that all prose in the submitted paper was written by the authors.
Check the IMLO rules page for the exact required wording before submitting.

## References

`[TEAM]` Convert to the required citation style.

1. Tang, Somia, Yu, Koo. Evaluating the representational power of pre-trained DNA language
   models for regulatory genomics. *Genome Biology* 26:203, 2025.
2. Tomaz da Silva et al. *Nature Genetics* 57:2589–2602, 2025.
3. Altschul, Erickson. Significance of nucleotide sequence alignments: a method for random
   sequence permutation that preserves dinucleotide and codon usage. *Mol Biol Evol*
   2:526–538, 1985.
4. DART-Eval: A comprehensive DNA language model evaluation benchmark on regulatory DNA.
   *NeurIPS Datasets and Benchmarks*, 2024.
5. Kircher et al. Saturation mutagenesis of twenty disease-associated regulatory elements
   at single base-pair resolution. *Nature Communications* 10:3583, 2019.
6. Gribskov, McLachlan, Eisenberg. Profile analysis: detection of distantly related
   proteins. *PNAS* 84:4355–4358, 1987.
7. `[TEAM]` Add: HyenaDNA, Caduceus, Nucleotide Transformer, GPN, Enformer.

# Handoff: what is done, what is left, who does it

Last updated 2026-12-01.

## Deadline

**6 December 2026, 11:59 pm AoE.** AoE is UTC-12, so in Dhaka time that is

> **Monday 7 December 2026, 5:59 pm (UTC+6)**

That is roughly six and a half days from this document, not five. Do not plan to the last
hour: the submission form and the PDF build are the two things that always take longer than
expected.

## Working method

The repository is `github.com/prachyabiswas/IMLO-2026`. Prachya owns `main`.

```bash
# once
# fork on GitHub first, then:
git clone https://github.com/<your-username>/IMLO-2026.git
cd IMLO-2026
git remote add upstream https://github.com/prachyabiswas/IMLO-2026.git
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
pytest -q                      # 22 tests must pass before you change anything

# every working session
git fetch upstream && git rebase upstream/main
git checkout -b <your-name>/<short-task-name>
# ... work ...
pytest -q
git push origin <your-name>/<short-task-name>
# open a pull request against prachyabiswas/IMLO-2026 main
```

One branch per task. Small pull requests. Do not commit to your fork's `main`.

### Rules that are not negotiable

1. **Do not change a number in `results/` by hand.** Every table there was produced by a
   script. If a number looks wrong, open an issue; do not edit the file.
2. **Do not edit past entries in `predictions.md`.** It is an append-only log. Its value is
   that it shows what we believed before we saw the data. Add a new dated section.
3. **Do not delete a failed result.** P1, P3 and P5 failed and stay in the paper.
4. **Every claim in the paper needs a file behind it.** If you cannot name the artifact, the
   claim does not go in.
5. `pytest -q` passes before every push.

---

## Status

**Done.**

- Data pipeline, 21 elements, 29,404 SNVs, verified (`data/VERIFICATION.md`)
- Composition baselines and the measured replicate ceiling (0.958)
- Pre-registration of ten predictions, frozen before any scoring run
- The decomposition method, with the identity enforced in code and covered by tests
- HyenaDNA scored, all 21 elements
- Caduceus-PS scored, all 21 elements; Caduceus-Ph excluded with the reason recorded
- The decomposition replicates across the two architectures
- Headline figures 1 and 2
- Paper scaffold with every real number in place (`paper/PAPER.md`)

**Not done.** Everything in the table below.

---

## Task table

Priority 1 is submission-blocking. Priority 2 raises the grade. Priority 3 only if time.

| # | Task | Owner | Pri | Done when |
|---|---|---|---|---|
| T1 | Rewrite the whole paper in our own words | Apurbo + Siddhartha | 1 | No sentence from `PAPER.md` survives; every `[TEAM]` marker resolved |
| T2 | Author contributions + AI-use disclosure | Apurbo | 1 | Both sections written; IMLO rules page checked for required wording |
| T3 | References in the required style | Siddhartha | 1 | All 11+ entries, consistent, every in-text citation resolves |
| T4 | Figures 3–5 | Siddhartha | 1 | PNGs in `figures/`, regenerable by one command |
| T5 | Per-element predictive test | Prachya | 1 | Pre-registered first, then run; result reported either way |
| T6 | Window sensitivity sweep | Prachya | 2 | Order share plotted against `w`; §3.3 caveat answered |
| T7 | ~~Caduceus-Ph float32 diagnostic~~ | Prachya | — | **Done.** See below; the 21-element rerun is cancelled. |
| T7b | Read Ph's loaded `lm_head` tensor | Prachya | 3 | Five-minute check; turns behavioural evidence into a direct statement |
| T8 | Two literature checks | Apurbo | 2 | Both `[CHECK]` markers resolved with citations |
| T9 | PDF build and submission | Prachya | 1 | PDF renders, under the page limit, submitted before 7 Dec 5:59 pm |
| T10 | Nucleotide Transformer 500M run | Prachya | 3 | Only if T5–T7 are finished |

---

## T1 — Rewrite the paper (Apurbo + Siddhartha)

This is the largest task and the one the grade depends on most. `paper/PAPER.md` has every
number and the argument in the right order. **The prose is a placeholder and must not be
submitted.** Read each section, understand the claim, write it yourself.

Split suggestion: Apurbo takes Abstract, §1 Introduction, §2 Related work, §8 Conclusion.
Siddhartha takes §3 Method, §4 Setup, §5 Results, §6 What we got wrong, §7 Limitations.
Swap and review each other's sections afterwards.

**§2 Related work decides whether a reviewer believes the paper is novel.** Give it real
time. Tomaz da Silva et al. (Nature Genetics 2025) is the closest prior work and must be
named in the introduction, not just §2, with the distinction stated: their background is
distance-matched and produces a better score; ours is composition-matched and produces an
explanation. A reviewer who finds that paper before we mention it will discount everything
else.

Three sentences that must survive rewriting, in substance:

1. The shares are **medians across 21 elements** and do not sum to one.
2. The order share depends on the **window half-width**, which is 2 here.
3. Composition is three-quarters of the **score**, and removing it buys about **0.02**
   AUROC against a ceiling of **0.958** — so the failure is not a debiasing problem.

Drop any one of those and the paper is overclaiming.

## T2 — Contributions and AI-use disclosure (Apurbo)

Both are required and neither is drafted. Check the IMLO rules page for the exact wording
the disclosure must use; do not invent a format. Be accurate about what an AI assistant was
used for: literature search, code drafting, debugging, analysis design and a draft scaffold.
State that all submitted prose was written by the authors — and make that true by finishing
T1.

## T3 — References (Siddhartha)

`paper/PAPER.md` has a starting list. Missing and needed: HyenaDNA, Caduceus, Nucleotide
Transformer, GPN, Enformer. Verify every volume and page number against the actual paper;
two are quoted from memory in the draft and must be checked.

## T4 — Figures 3–5 (Siddhartha)

Figures 1 and 2 exist and run from committed data:

```bash
python scripts/06_figure_decomposition.py
```

`scripts/05_figures.py` draws the rest but needs files that do not exist yet:
`results/glm_report.json`, `results/per_element_auroc_<model>.tsv`,
`results/risk_coverage_<model>.tsv`. These come out of `scripts/04_evaluate.py`. Coordinate
with Prachya (T5) — the same evaluation rerun produces them.

`figures/README.md` maps every paper figure to its file and script. Read it first; the two
scripts used to write colliding names and that has just been fixed.

Target figures, in order of value:

- **Fig 3**: paired per-element AUROC, raw vs calibrated, one line per element, two panels
  (HyenaDNA, Caduceus-PS). Shows the gain is small *and* inconsistent across elements.
- **Fig 4**: the AUROC overview — every score family against chance and against the 0.958
  replicate ceiling. This figure makes the negative result legible: everything clusters at
  0.5, the ceiling sits far to the right.
- **Fig 5**: risk-coverage for the abstention result.

**One trap.** A `glm_report.json` also exists in the log of the Caduceus-Ph float32
diagnostic. It covers 3 elements and its scores are degenerate. Copying it into `results/`
would draw figures that look fine and mean nothing. `05_figures.py` now refuses any model
with fewer than 21 elements and prints why. Do not switch that check off to make a figure
appear.

Style: match `scripts/06_figure_decomposition.py` — serif, no top or right spine, 300 dpi.
No emoji, no chart junk, no 3D.

## T5 — Does composition share predict where the score fails? (Prachya)

The highest-value remaining analysis, and it needs **no GPU**.

The mechanism predicts: elements whose score is mostly composition are the elements where
nulling helps most. So across the 21 elements, `d_auroc` should correlate positively with
composition share and negatively with `part_order` share.

If it holds in both models, the composition share becomes a **label-free diagnostic**:
compute it on any element and it tells you whether the zero-shot score can be trusted there.
That converts the paper from a measurement into a tool, and it rescues a conditional form of
the accuracy claim that P3 killed.

**Order of operations matters.** Write the prediction into `predictions.md` with a date
*before* running it. Then run it. A correlation found first and predicted afterwards is
worth much less, and we have the discipline in place already.

Mechanics: `src/nullcal/evaluate.py` currently aggregates to strata. It needs to emit
per-element decomposition shares and per-element `d_auroc` in one joined table. The deltas
are on Kaggle as the scoring run's output; the CPU-only evaluation notebook
(`notebookc50482d5ba`) already reads them, so no rescoring is needed.

Report the result whichever way it falls. A reported null here is a legitimate finding.

## T6 — Window sensitivity (Prachya)

`part_order = Delta − m3`, so a wider window mechanically shrinks the order share. Right now
23% is a number attached to `w = 2` with no evidence about its stability.

Run `w ∈ {2, 3, 5, 8}` on a subset of about 8 elements, one model. Roughly 1.5 GPU hours.
Plot order share against `w`.

This turns a weakness into a result: the curve estimates how far the model's variant-level
context actually reaches, which is a quantity nobody has reported.

## T7 — Caduceus-Ph float32 diagnostic — DONE

Ran as `notebooka6dd48a6c3` version 4 on three elements. The answer was **both** candidate
causes, not one:

- **Half precision caused the non-finite scores.** In float32 the rate is 0.0000 on every
  column, against 1.0000 in float16.
- **But the finite scores are degenerate.** `mono_null`, `random_shift` and `nullcal` agree
  to sixteen decimal places on every element, and `part_di` is exactly 0.0. All shuffle
  levels return the same background, so the model does not distinguish a sequence from its
  shuffles. That is what an LM head with no pretrained weights would do.

**The 21-element float32 rerun is cancelled.** Six GPU hours for finite numbers that are
still meaningless is not a trade worth making. That compute is better spent on T6.

Details: `results/diagnostic_caduceus_ph_fp32/README.md` and `predictions.md`.

## T7b — read Ph's `lm_head` tensor (Prachya, optional)

Our evidence that the head is unfilled is behavioural, not direct. Loading the checkpoint
and looking at `lm_head.weight` — its norm, or whether it matches the input embeddings the
way PS's does — would let the paper state the cause outright instead of describing the
symptom. Five minutes on CPU. Low priority, high tidiness.

## T8 — Literature checks (Apurbo)

Two open items, both in `paper/PAPER.md` as `[CHECK]`:

1. **Does any protein-side work use a sequence-specific composition background**, rather
   than a global amino-acid frequency? If yes, cite it and narrow our novelty claim in §2.
   If no, we can say the global version is the precedent and ours is not.
2. **Sweep for December 2026 preprints** on gLM variant scoring, composition confounds and
   shuffle-based nulls — bioRxiv and arXiv. If something lands on the same idea, we cite it
   and position against it. Finding it ourselves is survivable; a reviewer finding it is not.

## T9 — PDF and submission (Prachya)

Build the PDF from the finished markdown, check the page limit and formatting rules on the
IMLO site, and submit. Do this on **6 December**, not the 7th. Leave the last hours as
slack.

---

## If time runs short

Cut in this order: T10 first, then T7b, then T6. **Never cut T1, T2, T3 or T9.** A paper
with two models and honest limitations beats a paper with three models and rushed prose,
because the writing is what the judges actually read.

## Questions

Open an issue on `prachyabiswas/IMLO-2026` rather than asking in chat, so the answer is
attached to the repository and the next person can find it.

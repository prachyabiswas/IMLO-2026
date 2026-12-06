# The paper

`IMLO_Report.pdf` is the current submission draft, rewritten by the team on 6 December. It is
the authoritative version, and it is built from LaTeX (MiKTeX pdfTeX).

**The LaTeX source is not in this repository yet.** That is the one file that produces the
submission, and until it is committed there is no shared copy of it and no history of what
changed. Push the `.tex` (and any `.bib`) before doing anything else to the paper.

`NullCal-gLM-IMLO-2026.docx` is the earlier scaffold the team rewrote from, kept for
provenance. The Node script that built it, `build_paper.js`, was removed once the paper moved
to LaTeX; it is still in the history if it is ever wanted.

The scaffold The old
`PAPER.md` scaffold is gone: it was written to an IEEE shape before we had read IMLO's
format page, and following it would have produced the wrong document.

## What IMLO actually requires

Taken from the format page when we read it in early December 2026, not from any paper we were
using as a model. The page could not be re-opened from this session afterwards, so the table
below is the record. Check it against the live page before submitting.

| | |
|---|---|
| Style | MLA, 9th edition |
| Font | 12 pt Times New Roman |
| Spacing | double throughout |
| Margins | 1 inch on every side |
| Header | last name and page number, top right of every page — **currently removed at the team's request; see below** |
| First page | names, school and date at top left, then a centred title |
| Length | **ten pages at most**, counting figures, tables and the AI-use note; Works Cited is the only exception |
| File | one PDF |

The draft is set up this way already. Do not change the page setup to fit more in: at 12 pt
double-spaced a page holds roughly 250 words, so ten pages is about 2,500 words, and the
fix for an overlong draft is cutting words.

Current state: the body runs 14 pages and holds 3,196 words, with Works Cited starting on
page 14. That is four pages over, deliberately; see item 5 below.

## A winner paper does not match this format

One of the winning papers we were given as a model is 7 pages, 4,219 words in total and 3,471
words of body before its references. It averages about 600 words a page. It matches almost
none of the table above:

| The format page asks for | That winner paper has |
|---|---|
| MLA 9th edition | an ACL/NeurIPS LaTeX template |
| 12 pt Times New Roman | 10 pt |
| Double spacing | single spacing |
| One column | two columns |
| Running header, last name and page number | no header |
| "Works Cited" | "References" |
| The problem / What we tried / Results / Deployment | 1 Introduction / 2 Related Work / 3 Theory / 4 Method / 5 Experiments / 6 Analysis / 7 Discussion |
| Ten pages | seven, plus an unnumbered Limitations section and two appendices |

The reason for the mismatch is not known. The format page may have changed between years, that
paper may belong to another track or year, or the format may not be enforced. **Ask the
organisers before deciding.**

What the comparison does settle is that the problem with our draft is not length of writing.
That paper carries 3,471 words of body against our 3,196, and fits them in half the pages,
because a two-column 10 pt single-spaced page holds roughly 600 words where an MLA
double-spaced page holds roughly 250. In the winner's format our draft would be about seven
pages with all nine figures and nothing cut. In MLA it is fourteen. The format is doing all
of the work.

## The section outline is IMLO's, not a conference's

| Section | Pages | What it must answer |
|---|---|---|
| The problem | 1 | Who has it, why it matters, why machine learning fits |
| What we tried | 3–4 | Data, baseline, each change, and what we changed course on |
| Results | 2–3 | Honest evaluation, including what did not work |
| Deployment | 1–2 | Users, running costs, failure modes, whether it is worth deploying |
| Works Cited | extra | Every paper, dataset, model and library used |

Two of these have no equivalent in a normal ML paper and both are easy to underwrite.
**"What we changed course on"** is where P3's failure and the change of primary claim belong.
**Deployment** is a required section, not an optional extra: running costs, failure modes and
a verdict on whether to deploy.

## How it is scored

From IMLO's own call for judges: two judges read each submission independently, about ninety
minutes each, and score it out of 100 across four criteria. A gap wider than ten points sends
the report to a third judge. Schools and countries are hidden from judges.

| Criterion | Points |
|---|---|
| The story behind the work | 35 |
| Real-world feasibility | 30 |
| Technical soundness | 25 |
| Clarity of writing | 10 |

This decides what to protect when cutting. **Deployment is worth 30 points**, nearly as much
as the story, which makes Fig. 9 expensive to lose: it is the only evidence behind the advice
to abstain. Technical soundness at 25 covers the decomposition and the FDR correction. Writing
quality is 10, so a tightly written page that drops an argument is a bad trade.

## Also required

- **Code as one `.zip`** alongside the PDF. Python only, 150 MB max including data. Judges
  do not read the code; they grade the report.
- **An AI-use note** at the end, as the AI policy requires. A draft is in the document;
  check it against the policy page before submitting.

## Before this is submitted

1. **Rewrite every sentence.** The draft carries the argument and the numbers in the right
   order. The prose is a starting point and the team writes its own.
2. **Works Cited is verified.** All thirteen entries were checked against the publishers in
   December 2026. One was wrong and is now fixed: the Tomaz da Silva entry carried the
   *preprint* title ("...DNA language models reveals genomic functional elements") against
   the *journal* citation. The published Nature Genetics title is "Nucleotide Dependency
   Analysis of Genomic Language Models **Detects** Functional Elements" (vol. 57, no. 10,
   2025, pp. 2589–602). Caduceus gained its PMLR volume and page range (235:43632–48) and
   HyenaDNA its page range. Re-verify only if an entry is edited.

   Four sources were added after a second search of 2023–2025 work, all verified: Benegas et
   al. 2023 (GPN, the origin of zero-shot gLM variant scoring), Benegas et al. 2025 (GPN-MSA,
   whose authors concede that human gLM variant prediction underperforms conservation
   scores), Dalla-Torre et al. 2025 (Nucleotide Transformer), and Patel et al. 2024
   (DART-Eval, the nearest precedent for shuffle controls and an independent finding of no
   gain over simple baselines). Note the same preprint-versus-journal title trap as Tomaz da
   Silva: GPN-MSA's bioRxiv title is not its Nature Biotechnology title. The entry here uses
   the published one.
3. **Add in-text page numbers where a specific claim is attributed.** MLA wants (Author
   page). The draft cites by author only. That is acceptable for a whole-work reference, and
   four of the nine sources are articles identified by article number rather than a page
   range, where author-only is correct. But where Tang et al. or Tomaz da Silva are credited
   with a specific finding, find the page and add it. Do not invent page numbers.
4. **The running header is gone, and the format page asks for one.** It read "Kumar", the
   first author's last name, and was removed on request. The format page lists "Last name and
   page number, top right of every page" among its requirements, so the document is now short
   of one stated requirement. Putting it back is a one-line change. If the objection was the
   name rather than the header, `Kumar et al.` or all three surnames both satisfy the rule.
5. **The draft is deliberately over the limit.** All nine figures are in, which puts the body
   at 14 pages against a limit of 10. This is on purpose: the figures are all there so the
   authors can see them in place and cut the ones they do not want. `FIGURES.md` lists what
   each figure claims, what it costs in pages, which pairs overlap, and which paragraph has
   to go with it. `figure_contact_sheet.png` shows all nine at once.

   One table survives, holding the three largest gains with their FDR-corrected q-values,
   because those four numbers are the paper's central negative result and need to be read
   exactly rather than estimated off a bar. The composition-baseline table and the
   decomposition table were both replaced by figures that carry the same numbers.

   Figures are sized to stay legible at 12 pt double spacing. Do not shrink them to make
   room; cut words or cut whole figures instead.

## Review of the 6 December draft

Every number in `IMLO_Report.pdf` was checked against `results/`. Tables 1 to 4 and all eleven
rows of the pre-registered scorecard match the committed files exactly, as do the replicate
ceiling and its four element values, the SORT1 orientation figures, the GC baseline, the window
sweep, the synthetic runs and the package versions. The cost table's USD column is the hours
column times $0.35 in every row. The draft is 10 body pages and 12 in total, which fits.

Five things were still open at the time of review.

1. **Two citation locators are article numbers, not pages.** Tang et al. is Genome Biology 26,
   *article* 203, and Kircher et al. is Nature Communications 10, *article* 3583. The in-text
   `(203)` and `(3583)` therefore point at pages that do not exist. `e2311219120` on the first
   Benegas citation is the same kind of locator. MLA takes no page locator for an
   article-numbered source: delete all three and keep the shortened title on Benegas, which is
   needed to separate his two works. The Works Cited entries themselves are correct.

2. **"yet AUROC stays flat" overstates the window sweep.** The calibrated AUROCs move across
   w: HyenaDNA 0.482 / 0.441 / 0.479 / 0.487 / 0.480 and Caduceus-PS 0.540 / 0.567 / 0.558 /
   0.579 / 0.557. The spread is 0.046 and 0.039, which is as large as the +0.039 the paper
   calls its biggest gain. "No systematic trend with w" is what the data supports.

3. **"61 element-start SNVs" does not trace to a committed artifact.** Every other number in
   the report does. Either point it at the file that produces it or drop the exact count.

4. **The `k` in the NullCal equation is overloaded, and the literal reading is wrong.**
   `shuffle_k` is defined as preserving k-let counts, then the sum runs k = 1 to K, which reads
   as averaging a mononucleotide, a dinucleotide and a trinucleotide shuffle. NullCal draws K
   independent shuffles at one fixed k. Everywhere else in the paper K is unambiguously the
   shuffle count, so one symbol in the method's defining equation contradicts the rest. Fix by
   indexing the shuffles separately, for example `S_null(x) = S(x) - (1/K) sum_{r=1}^{K}
   S(shuffle_k^(r)(x))`, and pin k as the order in the sentence above it.

5. **No tool-usage section, and no statement of scope.** Software is listed in Works Cited,
   which is a bibliography rather than a tool disclosure. Separately, the Deployment section
   names clinical genetics as a user but never says a human reviews the output, and nowhere
   states that the study covers single-nucleotide substitutions only, in one reporter assay's
   cell types, in 21 disease-associated elements. Indels are outside the construction, which
   assumes reference and alternate share a length and a composition baseline. Page 10 holds
   248 words against a full page of about 255, so there is no slack: the closing paragraph
   restates Results and is the cheapest place to find the words.

## The code ZIP

`IMLO2026_NullCal_code.zip` is built by `scripts/make_submission_zip.py` and committed here so
it can be downloaded without rebuilding. 103 files, 5.1 MB against a 150 MB limit, 32 Python
files.

IMLO accepts Python only. The archive used to carry `paper/build_paper.js`, because the paper
directory is included wholesale and the skip list covered only `.pyc`, `.pdf`, `.jpg` and
`.docx`. The filter now skips source in any non-Python language, and the finished archive is
checked again afterwards so the build fails rather than shipping something that breaks the
rule. That guard stays even though the `.js` itself is gone, so the next non-Python file
cannot slip in. Rebuild after any change to the code, and commit the result.

One open question: `.tex` is **not** in the filter's block list, so once the LaTeX source is
committed it will go into the archive. A document source is arguably not "code" and so not a
breach of a Python-only rule, but nobody has checked that against the format page. Decide it
before submitting.

## Sources

`SOURCES.md` has a direct link to every one of the thirteen, which version to cite,
and why each is in the paper. Eleven are free to read.

## Numbers

Every figure in the draft traces to a file in `results/`. If a number is changed in the
document, change it because the file changed, not the other way round.

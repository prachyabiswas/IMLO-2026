# The paper

`NullCal-gLM-IMLO-2026.docx` is the submission draft and the source of truth. The old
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
| Length | **ten pages at most**, not counting Works Cited |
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

## Sources

`SOURCES.md` has a direct link to every one of the thirteen, which version to cite,
and why each is in the paper. Eleven are free to read.

## Numbers

Every figure in the draft traces to a file in `results/`. If a number is changed in the
document, change it because the file changed, not the other way round.

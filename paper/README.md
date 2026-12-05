# The paper

`NullCal-gLM-IMLO-2026.docx` is the submission draft and the source of truth. The old
`PAPER.md` scaffold is gone: it was written to an IEEE shape before we had read IMLO's
format page, and following it would have produced the wrong document.

## What IMLO actually requires

Taken from the format page, not from any paper we were using as a model:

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

Current state: body ends on page 9, Works Cited runs 9–10. There is room, not pressure.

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

Clarity of writing is worth 10 points across the whole report.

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
5. **The page budget is full.** The body occupies exactly ten pages and Works Cited begins
   on page 10, so the report is inside the limit with no slack. Anything added needs a
   corresponding cut.

   The draft carries three figures and one table. Figure 1 is the nested-identity panel,
   which does the work the old nesting paragraph did. Figure 2 replaced the composition
   baseline table: it shows the same numbers and also shows that every score in the study
   sits in a band of width 0.09 around chance while the ceiling stands at 0.96, which a table
   cannot. Figure 3 replaced the decomposition table. The one surviving table holds the three
   largest gains with their FDR-corrected q-values, because those four numbers are the
   paper's central negative result and need to be read exactly.

   Figures were sized to stay legible at 12 pt double spacing. Do not shrink them to make
   room; cut words instead.

## Sources

`SOURCES.md` has a direct link to every one of the thirteen, which version to cite,
and why each is in the paper. Eleven are free to read.

## Numbers

Every figure in the draft traces to a file in `results/`. If a number is changed in the
document, change it because the file changed, not the other way round.

# The paper

`main.tex` is the source and `IMLO_Report.pdf` is what it compiles to. That PDF is what gets
submitted. Compile with `pdflatex main.tex` **twice** — the second pass places the figures and
resolves the cross-references; a single pass looks broken and is not.

Current state, verified on the compiled PDF:

| | |
|---|---|
| Body | **10 pages**, which is the limit |
| Works Cited | starts on page 11 |
| Total | 13 pages |
| Figures | 5 (Fig. 4 has an A and a B panel) |
| Tables | 4 |
| AI-use note | page 10, inside the body, where the limit requires it |

## What IMLO requires

Read off the format page in early December 2026. The page could not be re-opened from the
session afterwards, so this table is the record. **Check it against the live page before
submitting.**

| | |
|---|---|
| Style | MLA, 9th edition |
| Font | 12 pt Times New Roman |
| Spacing | double throughout |
| Margins | 1 inch on every side |
| Header | last name and page number, top right of every page |
| First page | names, school and date at top left, then a centred title |
| Length | **ten pages at most**, counting figures, tables and the AI-use note |
| Works Cited | the only exception to the limit |
| File | one PDF |

The packet, page 6: *"Plan for your figures, tables, and AI-use note within that limit; the
published exception is for Works Cited only."* The AI-use note therefore stays in the body.

Do not change the page setup to fit more in. At 12 pt double-spaced a page holds roughly 250
words, so ten pages is about 2,500 words, and the fix for an overlong draft is cutting words
or cutting a figure.

### Two layout settings that are deliberate

`main.tex` relaxes LaTeX's float fractions and uses `[htbp]` rather than `[H]`. Both exist
because the defaults stranded whole pages: one fell to 90 words with two floats alone on it.
Pinning the floats back with `[H]` pushes the body over the limit. Typography is untouched by
this — same font, margins and spacing.

## A winner paper does not match this format

One of the winning papers given to us as a model is 7 pages, 4,219 words, and matches almost
none of the table above: an ACL/NeurIPS LaTeX template, 10 pt, single-spaced, two columns, no
running header, "References" rather than "Works Cited", numbered conference section names.

The reason is not known. The format page may have changed between years, that paper may belong
to another track, or the format may not be enforced. **Ask the organisers before deciding.**

What the comparison settles is that length of writing was never our problem. That paper carries
3,471 words of body; ours carries fewer and takes more pages, because a two-column 10 pt page
holds about 600 words where an MLA double-spaced page holds about 250.

## The section outline is IMLO's, not a conference's

The Problem, What We Tried, Results, Deployment, Note on the Use of AI, Works Cited. No
abstract, no numbered sections, no Related Work section — the related work sits inside The
Problem, which is what the outline asks for.

## How it is scored

From IMLO's call for judges: two judges read each submission independently, about ninety
minutes each, scoring out of 100. A gap wider than ten points sends it to a third judge.
Schools and countries are hidden from judges.

| Criterion | Points |
|---|---|
| The story behind the work | 35 |
| Real-world feasibility | 30 |
| Technical soundness | 25 |
| Clarity of writing | 10 |

This decides what to protect when cutting. Deployment carries 30 points, so Fig. 5 and the
base-rate paragraph are expensive to lose: they are the evidence behind the advice to abstain.
Writing quality is 10, so a tightly written page that drops an argument is a bad trade.

## What was checked, and what is still open

Every number in the PDF was checked against `results/`. Tables 1 to 4 and all eleven scorecard
rows match the committed files exactly, as do the replicate ceiling, the GC baseline, the
window sweep, the synthetic runs, the FOXE1 figures and the package versions.

Four things were corrected late and are worth knowing about:

1. **The method description contradicted the code.** `shuffle.py` holds a window around the
   variant fixed and shuffles the flanks outside it; the paper said the shuffles preserve
   k-let counts *inside* a window. Text, Fig. 2's caption and the code now agree.
2. **A citation carried invented first names.** The repository had only "Cheng B, Zhang J."
   and the initials were expanded to names that are not theirs. The arXiv PDF lists **Bryan
   Cheng** and **Jasper Zhang**. Never expand an initial you have not seen written out.
3. **The pre-registration count was overstated.** P1-P8 are in the original block, P9-P10 were
   added 30 November still before any scoring run, and P11 on 1 December after it. Ten, not
   eleven, and the paper now says so.
4. **The precision claim was backwards.** 19.0 per cent of analysed variants are functional, so
   a random ranking returns 0.190 in the top decile. Raw scores return 0.087 and 0.100, which
   is anti-enrichment, and calibration returns them to the baseline rather than above it.

**Still open:** `predictions.md` Amendment A3 says the 61 element-start SNVs are "excluded from
the primary metrics", and no code implementing that exclusion was found. The paper states the
mechanism rather than the exclusion, which is what can be shown. Either write the filter and
recompute, or leave both as they are. See the dated note in `predictions.md`.

## The code ZIP

`../IMLO2026_NullCal_code.zip` is built by `scripts/make_submission_zip.py` and committed so it
can be downloaded without rebuilding.

IMLO accepts Python only, which the builder enforces twice: once when filtering by extension
and again by re-scanning the finished archive, so the build fails rather than shipping a breach.
LaTeX source is excluded on the same grounds — the paper ships separately as the PDF.

**Rebuild and commit it after any change to the code**, or the archive and the repository drift
apart.

## Sources

`SOURCES.md` has a direct link for each of the 13 scholarly sources, which version to cite, and
why each is in the paper. It flags the preprint-versus-journal title traps and records the
author-name error above. Every link was re-opened on 6 December; four had gone stale and were
replaced.

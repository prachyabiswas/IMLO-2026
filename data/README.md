# Data

## 0. Which build is primary, and the provenance record

The scoring pipeline runs on **GRCh37**. The GRCh38 lift-over of the portal table
reverses MSMB, and an independently built GRCh38 reference flagged the same element on
length (591 bp against the stated 593). Two routes, one anomaly. Mixing assemblies
between a variant file and an annotation file is a well-known silent failure in
genomics — the same gene sits almost two million bases apart in the two builds — so the
build is fixed here, stated in the paper, and not left to inference.

The GRCh38 path in sections 2-3 below is kept as an **independent cross-check**, not as
the primary route. `VERIFICATION.md` records the comparison: 4 differing cells out of
580,411, all of them clipped `context_11` values at element edges on deletion rows.

Provenance of the committed primary data:

```
Source:      satMutMPRA portal (Kircher et al. 2019)
Record:      GRCh37 all-experiments table, 44,647 rows, 29 experiments, 21 elements
Query:       Download tab -> genome release GRCh37, format .tsv, "Download All Elements"
Retrieved:   2026-11-28
Assembly:    GRCh37 (GRCh38 lift-over reverses MSMB)
Processing:  SNVs only (deletions excluded); 21 primary elements per PRIMARY_ELEMENTS in
             src/nullcal/data.py; element sequences reconstructed from the Ref column and
             asserted to match at every position; minimum barcode threshold 10 and
             exclusion of position i = 0 applied at evaluation, see predictions.md A2, A3
Files:       data/elements.fa (21 sequences), data/variants.tsv (29,404 SNVs)
Rebuild:     python scripts/01_prepare_data.py
SHA-256:
  elements.fa          d8281afadf9d08708b1d8ff68bb5e2c9e62fc394b7c62e5cef2390117c96af06
  variants.tsv         c854960bea83fd282acabfd10d3196991f8dd83bb544eebdc341000fb8eb0f5b
  synthetic_suite.csv  8643f02f51034dfcc2f05f26a4758440547b6369c257e1c9b9d92e6982a1b45b
  elements_hg38.fasta  c4f8eaf34b7d5720110c7a034c150e892fb9245894f47ded079264dce9d32da7
```

The test: could a teammate understand this dataset months from now without asking anyone?

## 1. Synthetic probe suite (in this repository)

`synthetic_suite.csv` and `synthetic_suite.fasta`, 2,210 sequences of 200 bp, built with
`python scripts/make_synthetic_suite.py --out data --seed 2026`.

| task | n | design |
|---|---|---|
| `at_titration` | 550 | random background, AT fraction 0.30-0.80 in steps of 0.05, no motif inserted |
| `motif_vs_scrambled` | 400 | TATA / CCAAT / GC box / Inr at the centre versus the same letters scrambled, same background per pair |
| `position_scan` | 360 | TATA or GC box at positions 10, 30, ... 170 in the same background |
| `spacing` | 400 | Inr fixed at position 150, TATA box 16-46 bp upstream (`spacing_bp`) |
| `strand_flip` | 500 | motif forward versus reverse complement at the same place |

Built-in controls: the two members of a `motif_vs_scrambled` pair have identical base
composition; the E-box (CACGTG) in `strand_flip` is palindromic, so its forward and
reverse-complement versions are the same sequence and must receive the same score.

The motifs are textbook consensus sequences used as probes of model behaviour. They are not
measured regulatory activity and must not be described as ground-truth function.

## 2. Kircher saturation-mutagenesis MPRA (not in this repository)

Third-party data under the Fort Lauderdale principle, and the prepared variant table is
about 5.7 MB, so it is gitignored. Regenerate it in two steps.

**Step 1 — download once, by hand.** The portal has no direct file link; it is a Shiny app
whose download link is session-bound.

1. Open <https://kircherlab.bihealth.org/satMutMPRA/>
2. Go to the **Download** tab.
3. Genome release **GRCh38**, Format **.tsv**.
4. Click **Download All Elements**. The file arrives as `GRCh38_ALL.tsv` (about 2.2 MB).

**Step 2 — prepare.** No internet needed: the hg38 reference is committed as
`elements_hg38.fasta`.

```bash
python scripts/prepare_kircher.py --input GRCh38_ALL.tsv --out data \
    --reference data/elements_hg38.fasta --flank 5
```

Pass `--reference none` to fetch from the UCSC REST API instead (then it also caches to
`data/hg38_cache.json`). See `VERIFICATION.md` for the comparison of the two routes.

Outputs:

| file | contents |
|---|---|
| `kircher_hg38_variants.csv` | one row per variant, with GC class and hg38 context |
| `kircher_hg38_elements.tsv` | one row per element, with the hg38 sequence plus flank |
| `kircher_hg38_elements.fasta` | the same sequences in FASTA |
| `kircher_qc_report.md` | counts, reference-match rate per experiment, warnings |

## elements_hg38.fasta (committed)

The 21 element sequences, construct plus 5 bp of hg38 flank each, 10,051 bp in total.
Rebuild or re-check with `scripts/build_reference.py`. Keeping it in the repository is
what lets the pipeline, and anyone verifying the submission, run without network access.

## What the raw file contains (verified 28-29 Nov 2026)

- 44,647 rows, 29 experiments, 21 distinct regulatory elements.
- Columns: `Chromosome, Position, Ref, Alt, Tags, DNA, RNA, Value, P-Value, Element`.
  All elements are in one file; `Element` is the last column.
- Every row maps to one of the 21 elements, and in all 29 experiments 100% of SNV `Ref`
  alleles match the hg38 forward strand. Orientation and coordinates are therefore correct.
- SNVs by GC class: GC_loss 14,082, GC_neutral 13,046, GC_gain 12,042.
  Deletions (`Alt == "-"`): 5,477.
- Every GC_neutral SNV is a transversion, because a transition always changes GC content.
  Use the transversion-only contrast described in `predictions.md`.

**Elements with more than one experiment:** TERT (4), SORT1 (3, one a reverse-orientation
construct), LDLR (2), PKLR (2, at 24 h and 48 h), ZRS (2). Choose the primary one per
element in `predictions.md` before looking at results.

**Naming note:** the data file calls the GP1BB experiment `GP1BA`. The coordinates
(chr22:19,723,266-19,723,650) identify it as the GP1BB promoter. `prepare_kircher.py`
matches elements by coordinate, not by name.

## Citation

Kircher M, Xiong C, Martin B, Schubach M, Inoue F, Bell RJA, Costello JF, Shendure J,
Ahituv N. "Saturation mutagenesis of twenty disease-associated regulatory elements at single
base-pair resolution." *Nature Communications* 10, 3583 (2019).
doi:10.1038/s41467-019-11526-w. Raw sequencing data: GEO GSE126550.

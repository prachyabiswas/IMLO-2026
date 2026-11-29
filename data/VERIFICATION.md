# Dataset verification

Run on 29 November 2026. The point of this page is that the dataset used in the report can
be rebuilt from the committed code, and that the rebuild was checked against an
independently produced copy rather than trusted.

## What was checked

The Kircher MPRA table was prepared twice, by two independent routes:

1. **Route A** — a one-off in-browser pass that fetched each element's hg38 sequence from
   the UCSC Genome Browser REST API with 100 bp of flank, and annotated the portal
   download against it.
2. **Route B** — `scripts/prepare_kircher.py` in this repository, reading reference
   sequence from the committed `data/elements_hg38.fasta` with no network access at all:

   ```bash
   python scripts/prepare_kircher.py \
       --input GRCh38_ALL.tsv \
       --out data \
       --reference data/elements_hg38.fasta \
       --flank 5
   ```

The two outputs were compared cell by cell on 13 shared columns across all 44,647 rows
(580,411 cells).

## Result

| Column | Differences |
|---|---|
| element, element_type | 0 |
| gc_class, delta_gc, sub_type | 0 |
| is_snv, ref_matches_hg38 | 0 |
| tags, dna, rna, effect_log2, pvalue | 0 |
| context_11 | 4 |

**4 differing cells out of 580,411.** All four are the same kind: a deletion at the very
first or last base of an element, where the committed reference carries 5 bp of flank
rather than 100 bp, so the 11 bp context is one base shorter at that edge.

| experiment | position | ref | alt | route A | route B |
|---|---|---|---|---|---|
| SORT1-flip | chr1:109274651 | T | - | TCCCAGGAACT | CCCAGGAACT |
| UC88 | chr2:161238998 | A | - | GTCCCTAGCGG | GTCCCTAGCG |
| ZRSh-13 | chr7:156791604 | A | - | TCAGCTTTATA | TCAGCTTTAT |
| ZRSh-13h2 | chr7:156791604 | A | - | TCAGCTTTATA | TCAGCTTTAT |

All four rows are deletions, which are excluded from the SNV analysis anyway. No SNV
differs in any column.

## Figures the rebuild reproduces

- 44,647 rows; 29 experiments; 21 distinct regulatory elements; 0 rows unassigned
- 39,170 SNVs, 5,477 deletions
- **SNV reference-allele match against hg38 forward strand: 1.000 in every experiment**
- GC class: GC_loss 14,082, GC_neutral 13,046, GC_gain 12,042

| gc_class | transition | transversion |
|---|---|---|
| GC_gain | 6,040 | 6,002 |
| GC_loss | 7,044 | 7,038 |
| GC_neutral | 0 | 13,046 |

The zero in that table is the reason the primary contrast is restricted to transversions:
a transition always changes GC content, so GC class and substitution type cannot be
separated unless transitions are held out.

## The committed reference

`data/elements_hg38.fasta` holds the 21 element sequences, each spanning its construct
plus 5 bp on either side (10,051 bp in total). It was produced by
`scripts/build_reference.py --from-variants`, which rebuilds each sequence from the
`context_11` column of a prepared variants table: saturation mutagenesis covers every base
of a construct, so the 11 bp windows tile each element many times over, and the script
fails loudly if any two overlapping windows disagree. None did.

To re-derive the same file from the genome browser instead, and compare:

```bash
python scripts/build_reference.py --from-variants data/kircher_hg38_variants.csv \
                                  --from-api --check-only
```

That requires internet access. The committed FASTA does not.

## Known inconsistencies in the source data, left as they are

- Three experiments span a different number of bases than the portal's construct-size
  column states: IRF6 (601 vs 600), MSMB (591 vs 593), MYCrs11986220 (463 vs 464). The
  coordinates are used as given and flagged in the QC report.
- The portal's element table calls the GP1BA experiment GP1BB. The coordinates
  (chr22:19,723,266-19,723,650) identify it as the GP1BB promoter. Elements are matched by
  coordinate, not by name.
- Four deletions sit one base outside their element's construct interval, which is the
  usual off-by-one of deletion coordinates at an edge. They are flagged
  (`ref_matches_hg38 = False`) and excluded from the SNV analysis.

## Synthetic suite

`data/synthetic_suite.csv` is rebuilt exactly by
`python scripts/make_synthetic_suite.py --out data --seed 2026`. Checks that pass on it:
every sequence is 200 bp over the alphabet ACGT; the two members of each
`motif_vs_scrambled` pair have identical base composition; the palindromic E-box pairs in
`strand_flip` are identical sequences; realised AT fractions track their targets.

## Shuffle module

`python -m pytest -q tests` covers the shuffle, all passing: exact k-let preservation for
k = 1, 2, 3; endpoints fixed for k >= 2; **nesting, so a trinucleotide-preserving shuffle
also preserves dinucleotide and mononucleotide counts**; **uniformity over all 12 valid
rearrangements of a test sequence (chi-square on 11 degrees of freedom, 20,000 draws)**;
matched backgrounds preserving their own level with the window around the variant fixed.

(The shuffle moved from a standalone `scripts/shuffle.py` into the package at
`src/nullcal/shuffle.py` on 30 Nov 2026, generalised to any k; its self-tests moved into
`tests/test_core.py`.)

The uniformity test is the one that matters for the method: a biased shuffler would make
the null baseline biased, and the cancellation argument in the README would no longer hold.

"""Step 1: build elements.fa and variants.tsv from the raw portal table.

Usage: python scripts/01_prepare_data.py
"""
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.data import PRIMARY_ELEMENTS, load_raw, reconstruct, write_fasta  # noqa: E402

raw = load_raw(ROOT / "data_raw" / "elements.tsv.gz")
elements, snv = reconstruct(raw)
write_fasta(elements, ROOT / "data" / "elements.fa")
snv.to_csv(ROOT / "data" / "variants.tsv", sep="\t", index=False)

prim = snv[snv.Element.isin(PRIMARY_ELEMENTS)]
print(f"elements: {len(elements)}  SNVs: {len(snv)}  primary SNVs: {len(prim)}")
print(f"primary functional/non-functional/ambiguous: "
      f"{(prim.functional == 1).sum()}/{(prim.functional == 0).sum()}/{(prim.functional == -1).sum()}")
for n in PRIMARY_ELEMENTS:
    e = elements[n]
    gc = (e.seq.count("G") + e.seq.count("C")) / len(e.seq)
    s = prim[prim.Element == n]
    print(f"  {n:15s} len={len(e.seq):4d} GC={gc:.2f} snv={len(s):5d} func={(s.functional == 1).sum():4d}")

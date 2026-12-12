"""Load the Kircher et al. (2019) saturation-mutagenesis MPRA data and
reconstruct each element's reference sequence from the measured Ref alleles.

Saturation mutagenesis observes (almost) every position of an element, so the
Ref column of the variant table spells out the reference sequence. We use the
GRCh37 coordinates because the GRCh38 lift-over reverses MSMB (a local
inversion between assemblies); only relative positions matter here.
"""
from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

COMP = str.maketrans("ACGTN", "TGCAN")

# One measurement per locus for the primary analysis (21 elements, matching the
# 20 disease-associated elements + UC88 of the paper). Fixed before any gLM
# scoring; see predictions.md.
PRIMARY_ELEMENTS = [
    "BCL11A", "F9", "FOXE1", "GP1BA", "HBB", "HBG1", "HNF4A", "IRF4", "IRF6",
    "LDLR", "MSMB", "MYCrs11986220", "MYCrs6983267", "PKLR-24h", "RET",
    "SORT1", "TCF7L2", "TERT-HEK", "UC88", "ZFAND3", "ZRSh-13",
]

# Pairs of repeated measurements of the same sequence (experimental ceiling).
REPLICATE_PAIRS = [
    ("LDLR", "LDLR.2"), ("SORT1", "SORT1.2"), ("PKLR-24h", "PKLR-48h"),
    ("ZRSh-13", "ZRSh-13h2"), ("TERT-HEK", "TERT-GBM"),
    ("TERT-GBM", "TERT-GSc"), ("TERT-GBM", "TERT-GAa"),
]
# Same element cloned in the opposite orientation (natural strand experiment).
ORIENTATION_PAIR = ("SORT1", "SORT1-flip")

SIG_P = 1e-5      # "functional" variant: p < 1e-5 and |effect| >= 0.1
SIG_EFFECT = 0.1
NULL_P = 0.1      # "non-functional": p > 0.1


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


@dataclass
class Element:
    name: str
    chrom: str
    start: int          # GRCh37 1-based position of seq[0]
    seq: str


def load_raw(path: str | Path) -> pd.DataFrame:
    d = pd.read_csv(path, sep="\t", dtype={"Chrom": str})
    d = d[d.Release == "GRCh37"].dropna(subset=["Pos"]).copy()
    d["Pos"] = d["Pos"].astype(int)
    return d


def reconstruct(d: pd.DataFrame) -> tuple[dict[str, Element], pd.DataFrame]:
    """Return elements (longest contiguous run of observed positions) and the
    SNV table restricted to those positions, with 0-based index `i`."""
    elements, keep = {}, []
    for name, g in d.groupby("Element"):
        refs = g.groupby("Pos").Ref.agg(lambda x: x.mode().iloc[0])
        pos = refs.index.to_numpy()
        # longest contiguous run
        breaks = np.where(np.diff(pos) != 1)[0]
        bounds = np.split(np.arange(len(pos)), breaks + 1)
        run = max(bounds, key=len)
        p0, p1 = pos[run[0]], pos[run[-1]]
        seq = "".join(refs.loc[p0:p1].tolist()).upper()
        assert set(seq) <= set("ACGT"), name
        elements[name] = Element(name, g.Chrom.iloc[0], int(p0), seq)
        s = g[(g.Alt != "-") & (g.Pos >= p0) & (g.Pos <= p1)].copy()
        s["i"] = s.Pos - p0
        assert (s.apply(lambda r: seq[r.i] == r.Ref, axis=1)).all(), name
        keep.append(s)
    snv = pd.concat(keep, ignore_index=True)
    snv = snv.rename(columns={"Coefficient": "effect", "pValue": "pval"})
    snv["functional"] = np.where(
        (snv.pval < SIG_P) & (snv.effect.abs() >= SIG_EFFECT), 1,
        np.where(snv.pval > NULL_P, 0, -1))  # -1 = ambiguous, excluded from AUROC
    snv["gc_change"] = snv.apply(lambda r: _gc(r.Alt) - _gc(r.Ref), axis=1)
    snv["sub_class"] = np.where(snv.gc_change == 0, "GC-preserving",
                                np.where(snv.gc_change > 0, "W>S (GC up)", "S>W (GC down)"))
    return elements, snv[["Element", "Chrom", "Pos", "i", "Ref", "Alt", "Barcodes",
                          "effect", "pval", "functional", "gc_change", "sub_class"]]


def _gc(b: str) -> int:
    return int(b in "GC")


def write_fasta(elements: dict[str, Element], path: str | Path) -> None:
    with open(path, "w") as f:
        for e in elements.values():
            f.write(f">{e.name} chr{e.chrom}:{e.start}-{e.start + len(e.seq) - 1} GRCh37\n")
            for k in range(0, len(e.seq), 80):
                f.write(e.seq[k:k + 80] + "\n")


# Regulatory class, hg38 coordinates, and MPRA cell line for the 21 primary elements
# (matching scripts/build_reference.py).
ELEMENT_METADATA: dict[str, tuple[str, str, int, int, str]] = {
    "BCL11A": ("enhancer", "chr2", 60494940, 60495539, "HEL 92.1.7"),
    "F9": ("promoter", "chrX", 139530463, 139530765, "HepG2"),
    "FOXE1": ("promoter", "chr9", 97853255, 97853854, "HeLa"),
    "GP1BA": ("promoter", "chr22", 19723266, 19723650, "HEL 92.1.7"),
    "HBB": ("promoter", "chr11", 5227022, 5227208, "HEL 92.1.7"),
    "HBG1": ("promoter", "chr11", 5249805, 5250078, "HEL 92.1.7"),
    "HNF4A": ("promoter", "chr20", 44355520, 44355804, "HEK293T"),
    "IRF4": ("enhancer", "chr6", 396143, 396593, "SK-MEL-28"),
    "IRF6": ("enhancer", "chr1", 209815790, 209816390, "HaCaT"),
    "LDLR": ("promoter", "chr19", 11089231, 11089548, "HepG2"),
    "MSMB": ("promoter", "chr10", 46046244, 46046834, "HEK293T"),
    "MYCrs11986220": ("enhancer", "chr8", 127519270, 127519732, "LNCaP + 100nM DHT"),
    "MYCrs6983267": ("enhancer", "chr8", 127400829, 127401428, "HEK293T"),
    "PKLR-24h": ("promoter", "chr1", 155301395, 155301864, "K562"),
    "RET": ("enhancer", "chr10", 43086479, 43087078, "Neuro-2a"),
    "SORT1": ("enhancer", "chr1", 109274651, 109275251, "HepG2"),
    "TCF7L2": ("enhancer", "chr10", 112998240, 112998839, "MIN6"),
    "TERT-HEK": ("promoter", "chr5", 1294989, 1295247, "HEK293T / SF7996"),
    "UC88": ("enhancer", "chr2", 161238408, 161238998, "Neuro-2a"),
    "ZFAND3": ("enhancer", "chr6", 37807499, 37808077, "MIN6"),
    "ZRSh-13": ("enhancer", "chr7", 156791119, 156791604, "NIH/3T3"),
}


def read_fasta(path: str | Path) -> dict[str, str]:
    out, name = {}, None
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = ""
            elif name:
                out[name] += line.upper()
    return out

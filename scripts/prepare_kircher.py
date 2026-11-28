#!/usr/bin/env python3
"""
Prepare the Kircher et al. (2019) saturation-mutagenesis MPRA data for NullCal-gLM.

Input : the file you download from the MPRA data access portal
        (https://kircherlab.bihealth.org/satMutMPRA/  ->  Genome release: GRCh38,
        Format: .tsv, button "Download All Elements"). A .zip, a single .tsv/.csv,
        or a folder of per-element files all work.
Output (written to --out, default ./data):
        kircher_hg38_variants.csv   one row per variant, with QC flags and GC classes
        kircher_hg38_elements.tsv   one row per experiment/element, with the hg38 sequence
        kircher_hg38_elements.fasta same sequences in FASTA format
        kircher_qc_report.md        counts, reference-match rates, warnings

The hg38 reference sequence of each element is fetched from the UCSC Genome Browser
REST API (fallback: Ensembl REST). Run this where internet is available (Colab/Kaggle).

Usage:
    python scripts/prepare_kircher.py --input GRCh38_all_elements.zip --out data
"""
import argparse
import glob
import io
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
import zipfile

import pandas as pd

# GRCh38 element table copied from the portal (1-based, inclusive). Used to map each
# experiment file to its element and to fetch the reference sequence.
# (name, type, chrom, start, end, cell_line, construct_bp_reported_by_portal)
ELEMENTS = [
    ("F9", "promoter", "chrX", 139530463, 139530765, "HepG2", 303),
    ("FOXE1", "promoter", "chr9", 97853255, 97853854, "HeLa", 600),
    ("GP1BB", "promoter", "chr22", 19723266, 19723650, "HEL 92.1.7", 385),
    ("HBB", "promoter", "chr11", 5227022, 5227208, "HEL 92.1.7", 187),
    ("HBG1", "promoter", "chr11", 5249805, 5250078, "HEL 92.1.7", 274),
    ("HNF4A", "promoter", "chr20", 44355520, 44355804, "HEK293T", 285),
    ("LDLR", "promoter", "chr19", 11089231, 11089548, "HepG2", 318),
    ("MSMB", "promoter", "chr10", 46046244, 46046834, "HEK293T", 593),
    ("PKLR", "promoter", "chr1", 155301395, 155301864, "K562", 470),
    ("TERT", "promoter", "chr5", 1294989, 1295247, "HEK293T / SF7996", 259),
    ("BCL11A+58", "enhancer", "chr2", 60494940, 60495539, "HEL 92.1.7", 600),
    ("IRF4", "enhancer", "chr6", 396143, 396593, "SK-MEL-28", 451),
    ("IRF6", "enhancer", "chr1", 209815790, 209816390, "HaCaT", 600),
    ("MYC_rs6983267", "enhancer", "chr8", 127400829, 127401428, "HEK293T", 600),
    ("MYC_rs11986220", "enhancer", "chr8", 127519270, 127519732, "LNCaP + 100nM DHT", 464),
    ("RET", "enhancer", "chr10", 43086479, 43087078, "Neuro-2a", 600),
    ("SORT1", "enhancer", "chr1", 109274652, 109275251, "HepG2", 600),
    ("TCF7L2", "enhancer", "chr10", 112998240, 112998839, "MIN6", 600),
    ("UC88", "enhancer", "chr2", 161238408, 161238997, "Neuro-2a", 590),
    ("ZFAND3", "enhancer", "chr6", 37807499, 37808077, "MIN6", 579),
    ("ZRS", "enhancer", "chr7", 156791119, 156791603, "NIH/3T3", 485),
]

COMP = {"A": "T", "C": "G", "G": "C", "T": "A", "N": "N"}
GC = set("GC")
TRANSITIONS = {("A", "G"), ("G", "A"), ("C", "T"), ("T", "C")}


def md(frame, index=True):
    """Markdown table if `tabulate` is installed, plain text otherwise."""
    try:
        return frame.to_markdown(index=index)
    except ImportError:
        return "```\n" + frame.to_string(index=index) + "\n```"


# ----------------------------------------------------------------------------- input
def _norm(col):
    return re.sub(r"[^a-z0-9]", "", str(col).lower())


COLUMN_ALIASES = {
    "chromosome": "chrom", "chrom": "chrom", "chr": "chrom",
    "position": "pos", "pos": "pos", "start": "pos",
    "ref": "ref", "reference": "ref",
    "alt": "alt", "alternative": "alt",
    "tags": "tags", "dna": "dna", "rna": "rna",
    "value": "effect_log2", "log2": "effect_log2",
    "pvalue": "pvalue", "pval": "pvalue", "p": "pvalue",
    "element": "experiment", "name": "experiment", "regulatoryelement": "experiment",
}


def read_table(raw, name):
    """Read one TSV/CSV (bytes) into a normalised DataFrame."""
    text = raw.decode("utf-8", errors="replace")
    first = text.splitlines()[0] if text else ""
    sep = "\t" if first.count("\t") >= first.count(",") else ","
    df = pd.read_csv(io.StringIO(text), sep=sep, comment=None)
    rename = {}
    for c in df.columns:
        k = COLUMN_ALIASES.get(_norm(c))
        if k and k not in rename.values():
            rename[c] = k
    df = df.rename(columns=rename)
    missing = [c for c in ("chrom", "pos", "ref", "alt", "effect_log2") if c not in df.columns]
    if missing:
        raise ValueError(f"{name}: could not find columns {missing}; got {list(df.columns)}")
    if "experiment" not in df.columns:
        stem = os.path.splitext(os.path.basename(name))[0]
        df["experiment"] = stem
    df["source_file"] = os.path.basename(name)
    return df


def load_input(path):
    frames = []
    if os.path.isdir(path):
        files = sorted(glob.glob(os.path.join(path, "**", "*.[tc]sv"), recursive=True))
        for f in files:
            with open(f, "rb") as fh:
                frames.append(read_table(fh.read(), f))
    elif zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as z:
            for n in sorted(z.namelist()):
                if n.lower().endswith((".tsv", ".csv", ".txt")) and not n.endswith("/"):
                    frames.append(read_table(z.read(n), n))
    else:
        with open(path, "rb") as fh:
            frames.append(read_table(fh.read(), path))
    if not frames:
        raise SystemExit(f"No .tsv/.csv tables found in {path}")
    df = pd.concat(frames, ignore_index=True)
    df["chrom"] = df["chrom"].astype(str).str.strip()
    df.loc[~df["chrom"].str.startswith("chr"), "chrom"] = "chr" + df["chrom"]
    df["pos"] = pd.to_numeric(df["pos"], errors="coerce").astype("Int64")
    df["ref"] = df["ref"].astype(str).str.strip().str.upper()
    df["alt"] = df["alt"].astype(str).str.strip().str.upper()
    for c in ("tags", "dna", "rna", "effect_log2", "pvalue"):
        if c in df.columns:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df.dropna(subset=["pos"])


# ------------------------------------------------------------------------- reference
def _get(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": "NullCal-gLM data prep"})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode("utf-8")


def fetch_hg38(chrom, start1, end1, retries=3):
    """Return the + strand hg38 sequence for 1-based inclusive [start1, end1]."""
    ucsc = ("https://api.genome.ucsc.edu/getData/sequence?genome=hg38;"
            f"chrom={chrom};start={start1 - 1};end={end1}")
    ens = (f"https://rest.ensembl.org/sequence/region/human/{chrom.replace('chr', '')}:"
           f"{start1}..{end1}:1?content-type=text/plain;coord_system_version=GRCh38")
    last = None
    for attempt in range(retries):
        try:
            seq = json.loads(_get(ucsc))["dna"].upper()
            if len(seq) == end1 - start1 + 1:
                return seq, "UCSC"
        except Exception as e:  # noqa: BLE001
            last = e
        try:
            seq = _get(ens).strip().upper()
            if len(seq) == end1 - start1 + 1:
                return seq, "Ensembl"
        except Exception as e:  # noqa: BLE001
            last = e
        time.sleep(2 * (attempt + 1))
    raise RuntimeError(f"Could not fetch {chrom}:{start1}-{end1}: {last}")


# ------------------------------------------------------------------------- annotation
def gc_class(ref, alt):
    if ref not in "ACGT" or alt not in "ACGT" or len(ref) != 1 or len(alt) != 1:
        return "not_snv", 0
    r, a = ref in GC, alt in GC
    if r == a:
        return "GC_neutral", 0
    return ("GC_gain", 1) if a else ("GC_loss", -1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--input", required=True, help="portal download (.zip, .tsv/.csv, or folder)")
    ap.add_argument("--out", default="data", help="output folder")
    ap.add_argument("--flank", type=int, default=0,
                    help="extra hg38 bases to add on each side of the element sequence (default 0 = construct only)")
    ap.add_argument("--reference", default="data/elements_hg38.fasta",
                    help="committed hg38 FASTA to read reference sequence from; the script "
                         "falls back to the UCSC REST API when the file is absent or does "
                         "not cover a requested interval. Pass 'none' to always use the API.")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    df = load_input(args.input)
    n_read = len(df)
    print(f"Loaded {len(df):,} rows from {df['source_file'].nunique()} file(s); "
          f"{df['experiment'].nunique()} experiment(s).")

    # local reference, if one is available: {element: (chrom, lo_1based, seq)}
    local = {}
    if args.reference and args.reference.lower() != "none" and os.path.exists(args.reference):
        name, buf = None, []
        with open(args.reference) as fh:
            for line in list(fh) + [">EOF"]:
                line = line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if name:
                        local[name[0]] = (name[1], name[2], "".join(buf))
                    head = line[1:].split()
                    region = next((t for t in head[1:] if t.startswith("chr") and "-" in t), "")
                    if ":" in region:
                        ch, span = region.split(":", 1)
                        name, buf = (head[0], ch, int(span.split("-")[0])), []
                    else:
                        name, buf = None, []
                else:
                    buf.append(line)
        print(f"Reference: {args.reference} ({len(local)} elements)")
    else:
        print("Reference: UCSC REST API (no local FASTA found)")

    cache_path = os.path.join(args.out, "hg38_cache.json")
    cache = json.load(open(cache_path)) if os.path.exists(cache_path) else {}

    def reference_seq(element, chrom, lo, hi, must_cover=None):
        """Sequence for chrom:lo-hi (1-based inclusive).

        Prefers the committed FASTA. If that file covers the construct but not the whole
        requested window (the committed reference carries a fixed flank), the window is
        clipped to what it holds and the caller is told, rather than silently reaching for
        the network. Only when the FASTA is missing the element, or cannot cover
        must_cover, does this fall back to the UCSC API.
        Returns (sequence, source, lo_used, hi_used).
        """
        got = local.get(element)
        if got and got[0] == chrom:
            _, f_lo, fseq = got
            f_hi = f_lo + len(fseq) - 1
            c_lo, c_hi = max(lo, f_lo), min(hi, f_hi)
            covers = must_cover is None or (f_lo <= must_cover[0] and must_cover[1] <= f_hi)
            if covers and c_lo <= c_hi:
                if (c_lo, c_hi) != (lo, hi):
                    warnings.append(
                        f"{element}: committed reference spans {chrom}:{f_lo}-{f_hi}; "
                        f"requested {chrom}:{lo}-{hi} was clipped to {chrom}:{c_lo}-{c_hi}")
                return fseq[c_lo - f_lo: c_hi - f_lo + 1], os.path.basename(args.reference), c_lo, c_hi
        key = f"{chrom}:{lo}-{hi}"
        if key not in cache:
            fetched, src = fetch_hg38(chrom, lo, hi)
            cache[key] = {"seq": fetched, "source": src}
            json.dump(cache, open(cache_path, "w"))
        return cache[key]["seq"], cache[key]["source"], lo, hi

    # assign every row to the portal element it falls in (works for one combined file
    # or one file per element)
    df["element"] = None
    for name, _, c, s, e, *_ in ELEMENTS:
        m = (df["chrom"] == c) & (df["pos"] >= s - 50) & (df["pos"] <= e + 50)
        df.loc[m & df["element"].isna(), "element"] = name
    rows, elem_rows, warnings = [], [], []
    n_unassigned = int(df["element"].isna().sum())
    if n_unassigned:
        warnings.append(f"{n_unassigned} rows fall outside all portal elements -> skipped")
    df = df.dropna(subset=["element"])
    per_exp = df.groupby("experiment")["element"].nunique()
    df["experiment"] = [x if per_exp[x] == 1 else f"{x}__{el}" for x, el in zip(df["experiment"], df["element"])]
    by_name = {el[0]: el for el in ELEMENTS}
    for exp, g in df.groupby("experiment", sort=True):
        name, etype, c, s, e, cell, bp = by_name[g["element"].iat[0]]
        lo = min(s, int(g["pos"].min())) - args.flank
        hi = max(e, int(g["pos"].max())) + args.flank
        seq, ref_src, lo, hi = reference_seq(name, c, lo, hi, must_cover=(min(s, int(g["pos"].min())), max(e, int(g["pos"].max()))))
        if e - s + 1 != bp:
            warnings.append(f"{exp}: portal coordinates span {e - s + 1} bp but construct size is listed as {bp} bp")

        g = g.copy()
        g["element_type"], g["cell_line"] = etype, cell
        g["offset"] = g["pos"].astype(int) - lo  # 0-based index into the element sequence
        g["genome_base"] = [seq[o] if 0 <= o < len(seq) else "N" for o in g["offset"]]
        snv = g["ref"].isin(list("ACGT")) & g["alt"].isin(list("ACGT"))
        g["is_snv"] = snv
        g["ref_matches_genome"] = g["ref"] == g["genome_base"]
        match_plus = g.loc[snv, "ref_matches_genome"].mean() if snv.any() else float("nan")
        match_minus = (g.loc[snv, "ref"].map(COMP) == g.loc[snv, "genome_base"]).mean() if snv.any() else float("nan")
        if match_plus < 0.95:
            warnings.append(f"{exp}: only {match_plus:.1%} of SNV ref alleles match hg38 + strand "
                            f"(complement match {match_minus:.1%}) -> check orientation before scoring")
        cls = [gc_class(r, a) for r, a in zip(g["ref"], g["alt"])]
        g["gc_class"] = [x[0] for x in cls]
        g["delta_gc"] = [x[1] for x in cls]
        g["sub_type"] = ["transition" if (r, a) in TRANSITIONS else ("transversion" if ok else "not_snv")
                         for r, a, ok in zip(g["ref"], g["alt"], snv)]
        g["context_11"] = [seq[max(0, o - 5): o + 6] for o in g["offset"]]
        g["construct_offset"] = g["pos"].astype(int) - s  # 0-based within the construct
        rows.append(g)

        elem_gc = sum(ch in GC for ch in seq) / len(seq)
        elem_rows.append({
            "experiment": exp, "element": name, "element_type": etype, "cell_line": cell,
            "chrom": c, "start_1based": lo, "end_1based": hi, "length": len(seq),
            "gc_fraction": round(elem_gc, 4), "n_rows": len(g), "n_snv": int(snv.sum()),
            "ref_match_rate_plus": round(float(match_plus), 4),
            "ref_source": ref_src, "construct_start_1based": s, "construct_end_1based": e, "sequence": seq,
        })

    if not rows:
        raise SystemExit("Nothing to write; see warnings above.")
    var = pd.concat(rows, ignore_index=True)
    cols = ["experiment", "element", "element_type", "cell_line", "chrom", "pos", "offset", "construct_offset",
            "ref", "alt", "is_snv", "ref_matches_genome", "gc_class", "delta_gc", "sub_type",
            "context_11", "tags", "dna", "rna", "effect_log2", "pvalue", "source_file"]
    var = var[[c for c in cols if c in var.columns]]
    var.to_csv(os.path.join(args.out, "kircher_hg38_variants.csv"), index=False)
    el = pd.DataFrame(elem_rows)
    el.to_csv(os.path.join(args.out, "kircher_hg38_elements.tsv"), sep="\t", index=False)
    with open(os.path.join(args.out, "kircher_hg38_elements.fasta"), "w") as fh:
        for r in elem_rows:
            fh.write(f">{r['experiment']} {r['element']} {r['chrom']}:{r['start_1based']}-{r['end_1based']}\n")
            for i in range(0, len(r["sequence"]), 80):
                fh.write(r["sequence"][i:i + 80] + "\n")

    snv = var[var["is_snv"] & var["ref_matches_genome"]]
    lines = ["# Kircher MPRA preparation report", "",
             f"- rows read: {n_read:,}", f"- experiments written: {len(el)}",
             f"- SNVs with ref matching hg38: {len(snv):,}",
             f"- deletions / non-SNV rows kept but flagged: {int((~var['is_snv']).sum()):,}", "",
             "## SNVs by GC class (ref matching hg38)", "",
             md(snv["gc_class"].value_counts().to_frame("n")), "",
             "## SNVs by GC class x substitution type", "",
             md(pd.crosstab(snv["gc_class"], snv["sub_type"])), "",
             "## Experiments", "",
             md(el.drop(columns=["sequence"]), index=False), "",
             "## Warnings", ""] + ([f"- {w}" for w in warnings] or ["- none"])
    with open(os.path.join(args.out, "kircher_qc_report.md"), "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines[:8]))
    if warnings:
        print("\nWARNINGS:\n" + "\n".join(warnings))


if __name__ == "__main__":
    main()

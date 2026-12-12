"""Phase 2.4: Build an orthogonal endogenous regulatory benchmark from
EMBL-EBI eQTL Catalogue GTEx SuSiE fine-mapped credible sets
(Whole Blood QTD000356 and Liver QTD000266, GRCh38 / hg38).

Positive set: high-confidence causal eQTL SNVs (PIP >= 0.90).
Negative set: same-tissue LD-credible-set non-causal eQTL SNVs (PIP <= 0.02,
              cs_size >= 30), separated >= 50 bp and deduplicated.

Usage:
  1. Fetch credible sets + 401 bp Ensembl GRCh38 DNA windows:
       python scripts/16_prepare_eqtl_benchmark.py --fetch --per-class 150 --flank 200
  2. Run local offline composition/GC baseline audit (zero GPU):
       python scripts/16_prepare_eqtl_benchmark.py --evaluate
"""
from __future__ import annotations

import argparse
import gzip
import io
import json
import ssl
import sys
import time
import urllib.request
from collections import defaultdict
from pathlib import Path

import certifi
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.evaluate import precision_at_top  # noqa: E402

DATASETS = {
    "GTEx_blood": "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000356/QTD000356.credible_sets.tsv.gz",
    "GTEx_liver": "https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/susie/QTS000015/QTD000266/QTD000266.credible_sets.tsv.gz",
}
VALID_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX"}


def _ssl_ctx() -> ssl.SSLContext:
    return ssl.create_default_context(cafile=certifi.where())


def _download_bytes(url: str, retries: int = 3) -> bytes:
    ctx = _ssl_ctx()
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "NullCal-gLM/2.0"})
            with urllib.request.urlopen(req, timeout=60, context=ctx) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Download failed ({url}): {last}")


def fetch_ensembl_windows_grch38(cands: list[dict], flank: int, batch_size: int = 40) -> list[str]:
    ctx = _ssl_ctx()
    out = [""] * len(cands)
    for start in range(0, len(cands), batch_size):
        chunk = cands[start: start + batch_size]
        regions = []
        for c in chunk:
            ch = str(c["chrom"]).replace("chr", "")
            pos = int(c["hg38_pos"])
            regions.append(f"{ch}:{pos - flank}..{pos + flank}:1")
        payload = json.dumps({"regions": regions}).encode("utf-8")
        last = None
        for attempt in range(3):
            try:
                req = urllib.request.Request(
                    "https://rest.ensembl.org/sequence/region/human",
                    data=payload,
                    headers={
                        "Content-Type": "application/json",
                        "Accept": "application/json",
                        "User-Agent": "NullCal-gLM/2.0",
                    },
                    method="POST",
                )
                with urllib.request.urlopen(req, timeout=30, context=ctx) as r:
                    res = json.loads(r.read().decode("utf-8"))
                by_q = {item.get("query", ""): str(item.get("seq", "")).upper() for item in res}
                for j, reg in enumerate(regions):
                    out[start + j] = by_q.get(reg, "")
                last = None
                break
            except Exception as e:  # noqa: BLE001
                last = e
                time.sleep(1.5 * (attempt + 1))
        if last is not None:
            raise RuntimeError(f"Ensembl GRCh38 batch failed: {last}")
    return out


def _select_tissue_candidates(tissue: str, url: str, per_class: int) -> list[dict]:
    raw = _download_bytes(url)
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as gz:
        df = pd.read_csv(gz, sep="\t")

    # Deduplicate variants keeping max PIP per variant ID in this tissue
    parts = df["variant"].astype(str).str.split("_", n=3, expand=True)
    df["chrom"] = parts[0]
    df["hg38_pos"] = pd.to_numeric(parts[1], errors="coerce")
    df["ref"] = parts[2].str.upper()
    df["alt"] = parts[3].str.upper()
    df = df[
        df["chrom"].isin(VALID_CHROMS)
        & df["hg38_pos"].notna()
        & (df["ref"].str.len() == 1)
        & (df["alt"].str.len() == 1)
        & df["ref"].isin(list("ACGT"))
        & df["alt"].isin(list("ACGT"))
        & (df["ref"] != df["alt"])
    ].copy()
    df["hg38_pos"] = df["hg38_pos"].astype(int)

    # Aggregate max & min PIP per genomic variant in this tissue so ambiguous variants are excluded
    vstats = df.groupby(["chrom", "hg38_pos", "ref", "alt"], as_index=False).agg(
        max_pip=("pip", "max"),
        min_pip=("pip", "min"),
        cs_size=("cs_size", "max"),
        gene_id=("gene_id", "first"),
        rsid=("rsid", "first"),
        z=("z", "first"),
        pvalue=("pvalue", "min"),
    )

    pos_df = vstats[vstats["max_pip"] >= 0.90].copy()
    neg_df = vstats[(vstats["max_pip"] <= 0.02) & (vstats["cs_size"] >= 30)].copy()

    def _chr_balanced(sub: pd.DataFrame, seed: int, label: int) -> list[dict]:
        rng = np.random.default_rng(seed)
        by_chr = defaultdict(list)
        for r in sub.to_dict(orient="records"):
            by_chr[r["chrom"]].append(r)
        chrs = sorted(by_chr.keys())
        for c in chrs:
            rng.shuffle(by_chr[c])
        chosen = []
        used: dict[str, list[int]] = defaultdict(list)
        target = int(per_class * 1.25)
        while len(chosen) < target:
            added = False
            for c in chrs:
                while by_chr[c]:
                    r = by_chr[c].pop()
                    p0 = int(r["hg38_pos"])
                    if any(abs(p0 - x) < 100 for x in used[c]):
                        continue
                    used[c].append(p0)
                    r["tissue"] = tissue
                    r["label"] = label
                    chosen.append(r)
                    added = True
                    break
                if len(chosen) >= target:
                    break
            if not added:
                break
        return chosen

    return _chr_balanced(pos_df, 101, 1) + _chr_balanced(neg_df, 102, 0)


def fetch_dataset(per_class: int, flank: int) -> None:
    data_dir = ROOT / "data"
    rows = []
    fa_records = []
    idx = 0
    seen_global = set()

    for tissue, url in DATASETS.items():
        cands = _select_tissue_candidates(tissue, url, per_class)
        seqs = fetch_ensembl_windows_grch38(cands, flank)

        counts = {1: 0, 0: 0}
        for c, seq in zip(cands, seqs):
            lbl = int(c["label"])
            if counts[lbl] >= per_class:
                continue
            key = (c["chrom"], int(c["hg38_pos"]), c["ref"], c["alt"])
            if key in seen_global:
                continue
            if len(seq) != 2 * flank + 1 or "N" in seq:
                continue
            if seq[flank] != c["ref"]:
                continue
            seen_global.add(key)
            counts[lbl] += 1
            idx += 1
            vid = f"EQ_{idx:04d}"
            gc = (seq.count("G") + seq.count("C")) / len(seq)
            rows.append({
                "variant_id": vid,
                "Element": vid,
                "tissue": tissue,
                "label": lbl,
                "Value": float(c["max_pip"]),
                "pip": float(c["max_pip"]),
                "cs_size": int(c["cs_size"]),
                "gene_id": str(c["gene_id"]),
                "rsid": str(c["rsid"]),
                "z_eqtl": float(c["z"]),
                "pvalue": float(c["pvalue"]),
                "chrom": c["chrom"],
                "Position": int(c["hg38_pos"]),
                "hg38_pos": int(c["hg38_pos"]),
                "Ref": c["ref"],
                "Alt": c["alt"],
                "pos_in_window": flank,
                "window_len": len(seq),
                "gc_window": round(gc, 4),
            })
            fa_records.append(
                f">{vid} {c['chrom']}:{int(c['hg38_pos']) - flank}-{int(c['hg38_pos']) + flank} "
                f"tissue={tissue} label={lbl} pip={c['max_pip']:.4f}\n{seq}\n"
            )
        print(f"[{tissue}] kept pos(PIP>=0.9)={counts[1]} neg(PIP<=0.02)={counts[0]}", flush=True)

    df = pd.DataFrame(rows)
    tsv_path = data_dir / "eqtl_variants.tsv"
    fa_path = data_dir / "eqtl_windows.fa"
    sum_path = data_dir / "eqtl_summary.json"
    df.to_csv(tsv_path, sep="\t", index=False)
    fa_path.write_text("".join(fa_records), encoding="utf-8")
    summary = {
        "n_total": int(len(df)),
        "window_len": int(2 * flank + 1),
        "flank": int(flank),
        "counts": (
            df.groupby(["tissue", "label"])
            .agg(n=("variant_id", "count"), gc_mean=("gc_window", "mean"), pip_mean=("pip", "mean"))
            .reset_index()
            .to_dict(orient="records")
        ),
    }
    sum_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved {len(df)} eQTL variants to {tsv_path} and {fa_path}")


def evaluate_local() -> None:
    tsv_path = ROOT / "data" / "eqtl_variants.tsv"
    fa_path = ROOT / "data" / "eqtl_windows.fa"
    if not tsv_path.exists() or not fa_path.exists():
        raise FileNotFoundError("Run with --fetch first to create data/eqtl_variants.tsv and data/eqtl_windows.fa")

    df = pd.read_csv(tsv_path, sep="\t")
    seqs = {}
    cur = None
    buf = []
    for line in fa_path.read_text(encoding="utf-8").splitlines():
        if line.startswith(">"):
            if cur is not None:
                seqs[cur] = "".join(buf)
            cur = line[1:].split()[0]
            buf = []
        else:
            buf.append(line.strip().upper())
    if cur is not None:
        seqs[cur] = "".join(buf)

    feats = []
    for r in df.itertuples(index=False):
        s = seqs[r.variant_id]
        i = int(r.pos_in_window)
        assert s[i] == r.Ref, f"Ref mismatch on {r.variant_id}"
        local5 = s[i - 2: i + 3]
        gc_local = (local5.count("G") + local5.count("C")) / len(local5)
        gc_change = int(r.Alt in "GC") - int(r.Ref in "GC")
        cpg_ref = int((i > 0 and s[i - 1:i + 1] == "CG") or (i + 1 < len(s) and s[i:i + 2] == "CG"))
        feats.append([r.gc_window, gc_local, gc_change, abs(gc_change), cpg_ref, int(r.Ref in "GC")])

    X = np.asarray(feats, dtype=float)
    df["cpg_ref"] = X[:, 4]

    out_rows = []
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    for grp, gdf in df.groupby("tissue", sort=False):
        idx = gdf.index.to_numpy()
        y = gdf["label"].to_numpy()
        oof = np.zeros(len(idx))
        for tr, te in skf.split(X[idx], y):
            clf = LogisticRegression(max_iter=1000)
            clf.fit(X[idx[tr]], y[tr])
            oof[te] = clf.predict_proba(X[idx[te]])[:, 1]
        out_rows.append({
            "tissue": grp,
            "n_total": int(len(gdf)),
            "n_causal": int((y == 1).sum()),
            "n_ctrl": int((y == 0).sum()),
            "gc_causal_mean": float(gdf.loc[y == 1, "gc_window"].mean()),
            "gc_ctrl_mean": float(gdf.loc[y == 0, "gc_window"].mean()),
            "baseline_gc_win_auroc": float(roc_auc_score(y, gdf["gc_window"])),
            "baseline_cpg_auroc": float(roc_auc_score(y, gdf["cpg_ref"])),
            "baseline_seq_lr5cv_auroc": float(roc_auc_score(y, oof)),
            "baseline_seq_lr5cv_auprc": float(average_precision_score(y, oof)),
            "baseline_top10_prec": float(
                y[np.argsort(oof)[::-1][:max(1, int(np.ceil(0.10 * len(y))))]].mean()
            ),
        })

    out_df = pd.DataFrame(out_rows)
    out_path = ROOT / "results" / "phase2_eqtl_baselines.tsv"
    out_df.to_csv(out_path, sep="\t", index=False)
    print(out_df.to_string(index=False))


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--evaluate", action="store_true")
    p.add_argument("--per-class", type=int, default=150)
    p.add_argument("--flank", type=int, default=200)
    args = p.parse_args()

    if args.fetch:
        fetch_dataset(args.per_class, args.flank)
    if args.evaluate:
        evaluate_local()


if __name__ == "__main__":
    main()

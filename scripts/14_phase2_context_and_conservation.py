"""Phase 2.1 & 2.2: Fetch native hg19 genomic flanks + UCSC conservation tracks,
then evaluate conservation and LOEO baselines on the exact 21-element MPRA benchmark.

Split into two steps for clean reproducibility & offline re-evaluation:
  1. Network fetch (writes data/elements_ctx2k.fa, data/elements_ctx2k.tsv,
     and data/conservation_21elements.tsv.gz):
       python scripts/14_phase2_context_and_conservation.py --fetch --flank 2000
  2. Offline evaluation (CPU, zero network):
       python scripts/14_phase2_context_and_conservation.py --evaluate
"""
from __future__ import annotations

import argparse
import json
import ssl
import sys
import time
import urllib.request
from pathlib import Path

import certifi
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.data import ELEMENT_METADATA, PRIMARY_ELEMENTS  # noqa: E402
from nullcal.evaluate import (  # noqa: E402
    per_element, precision_at_top, summarize_by_gc, weighted_element_summary,
)


def _ssl_ctx() -> ssl.SSLContext:
    return ssl.create_default_context(cafile=certifi.where())


def _get_json(url: str, retries: int = 3) -> dict:
    ctx = _ssl_ctx()
    last = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "NullCal-gLM/2.0"})
            with urllib.request.urlopen(req, timeout=30, context=ctx) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:  # noqa: BLE001
            last = e
            time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"UCSC request failed ({url}): {last}")


def parse_elements_fa(fa_path: Path) -> list[dict]:
    """Read GRCh37 coordinates and sequences from data/elements.fa."""
    rows = []
    name, chrom, start, end, buf = None, "", 0, 0, []

    def flush():
        if name is not None:
            seq = "".join(buf).upper()
            assert len(seq) == end - start + 1, (name, len(seq), start, end)
            rows.append({"Element": name, "chrom": chrom, "start": start, "end": end, "seq": seq})

    for line in fa_path.read_text().splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            flush()
            parts = line[1:].split()
            name = parts[0]
            region = next(t for t in parts[1:] if t.startswith("chr"))
            chrom, span = region.split(":", 1)
            s0, e0 = span.split("-", 1)
            start, end = int(s0), int(e0)
            buf = []
        else:
            buf.append(line)
    flush()
    return [r for r in rows if r["Element"] in set(PRIMARY_ELEMENTS)]


def fetch_context_and_conservation(flank: int = 2000) -> None:
    elements = parse_elements_fa(ROOT / "data" / "elements.fa")
    ctx_records = []
    cons_rows = []
    fa_lines = []

    for idx, el in enumerate(elements, 1):
        name, chrom, s, e, oligo = el["Element"], el["chrom"], el["start"], el["end"], el["seq"]
        c_lo = max(1, s - flank)
        c_hi = e + flank
        offset = s - c_lo

        seq_url = (
            f"https://api.genome.ucsc.edu/getData/sequence?genome=hg19;"
            f"chrom={chrom};start={c_lo - 1};end={c_hi}"
        )
        seq_js = _get_json(seq_url)
        dna = seq_js["dna"].upper()
        assert len(dna) == c_hi - c_lo + 1, f"{name}: expected {c_hi - c_lo + 1}, got {len(dna)}"
        core = dna[offset:offset + len(oligo)]
        diffs = [(k, core[k], oligo[k]) for k in range(len(oligo)) if core[k] != oligo[k]]
        assert len(diffs) <= 2 and core[1:-1] == oligo[1:-1], (
            f"{name}: unexpected interior mismatch vs UCSC hg19: {diffs[:5]}"
        )
        if diffs:
            print(f"  note {name}: keeping oligo base(s) at boundary mismatch {diffs}", flush=True)
            dna = dna[:offset] + oligo + dna[offset + len(oligo):]

        ctx_records.append({
            "Element": name, "chrom": chrom,
            "construct_start": s, "construct_end": e,
            "ctx_start": c_lo, "ctx_end": c_hi,
            "offset": offset, "oligo_len": len(oligo), "ctx_len": len(dna),
        })
        fa_lines.append(
            f">{name} {chrom}:{c_lo}-{c_hi} GRCh37 construct:{s}-{e} offset:{offset} flank:{flank}"
        )
        for k in range(0, len(dna), 80):
            fa_lines.append(dna[k:k + 80])

        # Per-base conservation tracks across [s, e] (1-based inclusive -> UCSC 0-based [s-1, e))
        p_url = (
            f"https://api.genome.ucsc.edu/getData/track?genome=hg19;"
            f"track=phyloP100wayAll;chrom={chrom};start={s - 1};end={e}"
        )
        c_url = (
            f"https://api.genome.ucsc.edu/getData/track?genome=hg19;"
            f"track=phastCons100way;chrom={chrom};start={s - 1};end={e}"
        )
        p_items = {it["start"] - (s - 1): float(it["value"]) for it in _get_json(p_url).get("phyloP100wayAll", [])}
        c_items = {it["start"] - (s - 1): float(it["value"]) for it in _get_json(c_url).get("phastCons100way", [])}

        for i in range(len(oligo)):
            cons_rows.append({
                "Element": name,
                "i": i,
                "Pos": s + i,
                "phylop100": p_items.get(i, np.nan),
                "phastcons100": c_items.get(i, np.nan),
            })
        print(f"[{idx:2d}/{len(elements)}] {name:14s} len={len(oligo):3d} ctx={len(dna):4d} "
              f"phyloP_cov={len(p_items)}/{len(oligo)}", flush=True)

    ctx_fa = ROOT / "data" / f"elements_ctx{flank // 1000}k.fa"
    ctx_tsv = ROOT / "data" / f"elements_ctx{flank // 1000}k.tsv"
    cons_path = ROOT / "data" / "conservation_21elements.tsv.gz"

    ctx_fa.write_text("\n".join(fa_lines) + "\n", encoding="utf-8")
    pd.DataFrame(ctx_records).to_csv(ctx_tsv, sep="\t", index=False)
    pd.DataFrame(cons_rows).to_csv(cons_path, sep="\t", index=False, compression="gzip")
    print(f"\nSaved {ctx_fa.relative_to(ROOT)}, {ctx_tsv.relative_to(ROOT)}, {cons_path.relative_to(ROOT)}")


def _build_local_features(df: pd.DataFrame, seqs: dict[str, str]) -> pd.DataFrame:
    """Compute leak-free sequence features per SNV (no label leakage)."""
    feats = []
    for r in df.itertuples():
        seq = seqs[r.Element]
        L = len(seq)
        lo, hi = max(0, r.i - 10), min(L, r.i + 11)
        win = seq[lo:hi]
        gc_local = (win.count("G") + win.count("C")) / len(win)
        el_gc = (seq.count("G") + seq.count("C")) / L
        left_b = seq[r.i - 1] if r.i > 0 else "N"
        right_b = seq[r.i + 1] if r.i + 1 < L else "N"
        cpg_ref = int((left_b == "C" and r.Ref == "G") or (r.Ref == "C" and right_b == "G"))
        cpg_alt = int((left_b == "C" and r.Alt == "G") or (r.Alt == "C" and right_b == "G"))
        feats.append({
            "f_gc_change": abs(r.gc_change),
            "f_gc_dir": r.gc_change,
            "f_cpg_change": abs(cpg_alt - cpg_ref),
            "f_local_gc21": gc_local,
            "f_el_gc": el_gc,
            "f_abs_phylop": abs(r.phylop100) if np.isfinite(r.phylop100) else 0.0,
            "f_phylop": r.phylop100 if np.isfinite(r.phylop100) else 0.0,
            "f_phastcons": r.phastcons100 if np.isfinite(r.phastcons100) else 0.0,
        })
    return pd.DataFrame(feats, index=df.index)


def _loeo_probs(df: pd.DataFrame, feat_cols: list[str]) -> np.ndarray:
    """Leave-one-element-out LogisticRegression predicted probabilities (train on label>=0)."""
    out = np.full(len(df), np.nan, dtype=float)
    for el in df["Element"].unique():
        te = df["Element"] == el
        tr = (~te) & (df["functional"] >= 0)
        X_tr = df.loc[tr, feat_cols].to_numpy(float)
        y_tr = df.loc[tr, "functional"].to_numpy(int)
        X_te = df.loc[te, feat_cols].to_numpy(float)
        sc = StandardScaler()
        X_tr_s = sc.fit_transform(X_tr)
        X_te_s = sc.transform(X_te)
        clf = LogisticRegression(max_iter=500, class_weight="balanced", random_state=2026)
        clf.fit(X_tr_s, y_tr)
        out[te] = clf.predict_proba(X_te_s)[:, 1]
    return out


def evaluate_baselines() -> None:
    snv = pd.read_csv(ROOT / "data" / "variants.tsv", sep="\t")
    snv = snv[snv["Element"].isin(PRIMARY_ELEMENTS)].copy().reset_index(drop=True)
    cons = pd.read_csv(ROOT / "data" / "conservation_21elements.tsv.gz", sep="\t", compression="gzip")
    df = snv.merge(cons[["Element", "i", "phylop100", "phastcons100"]], on=["Element", "i"], how="left")

    seqs = {e["Element"]: e["seq"] for e in parse_elements_fa(ROOT / "data" / "elements.fa")}
    feat_df = _build_local_features(df, seqs)
    df = pd.concat([df, feat_df], axis=1)

    df["phylop100_abs"] = df["phylop100"].abs()
    df["phylop100_pos"] = df["phylop100"]
    df["phastcons100_score"] = df["phastcons100"]
    df["loeo_seq_only"] = _loeo_probs(
        df, ["f_gc_change", "f_gc_dir", "f_cpg_change", "f_local_gc21", "f_el_gc"]
    )
    df["loeo_cons_seq"] = _loeo_probs(
        df, ["f_gc_change", "f_gc_dir", "f_cpg_change", "f_local_gc21", "f_el_gc",
             "f_abs_phylop", "f_phylop", "f_phastcons"]
    )

    scores = ["phylop100_abs", "phylop100_pos", "phastcons100_score", "loeo_seq_only", "loeo_cons_seq"]
    # Note: per_element ranks by |score|; phastcons/loeo probabilities are >=0, while phylop can be <0
    summ_gc = summarize_by_gc(df, scores)
    res_dir = ROOT / "results"
    summ_gc.to_csv(res_dir / "phase2_baselines_by_gc.tsv", sep="\t", index=False)

    summary_rows = []
    for sc in scores:
        pe = per_element(df, sc)
        w = weighted_element_summary(pe)
        p10 = precision_at_top(df, sc)
        # Signed phylop (not abs) check
        row = {
            "baseline": sc,
            "auroc_median": round(float(pe["auroc"].median()), 4),
            "auprc_median": round(float(pe["auprc"].median()), 4),
            "w_auroc": round(w["w_auroc"], 4),
            "w_auprc": round(w["w_auprc"], 4),
            "precision_top10": round(p10, 4),
        }
        for rt in ("promoter", "enhancer"):
            els = [k for k, v in ELEMENT_METADATA.items() if v[0] == rt]
            sub_pe = pe[pe["Element"].isin(els)]
            row[f"auroc_{rt}"] = round(float(sub_pe["auroc"].median()), 4)
        summary_rows.append(row)

    out_df = pd.DataFrame(summary_rows)
    out_df.to_csv(res_dir / "phase2_baselines_comparison.tsv", sep="\t", index=False)

    # Also evaluate raw signed phyloP (>0) since negative phyloP is fast-evolving, not constrained
    df_pos_phylop = df.copy()
    df_pos_phylop["phylop_clip0"] = df_pos_phylop["phylop100"].clip(lower=0.0)
    pe_clip = per_element(df_pos_phylop, "phylop_clip0")
    print("\n=== Phase 2.2 Conservation & LOEO Baselines (21 primary elements, 29,404 SNVs) ===")
    print(out_df.to_string(index=False))
    print(f"\nphyloP>=0 clipped: median AUROC={pe_clip['auroc'].median():.4f}, "
          f"AUPRC={pe_clip['auprc'].median():.4f}, top-10% prec={precision_at_top(df_pos_phylop, 'phylop_clip0'):.4f}")
    print("\nBy GC stratum:")
    print(summ_gc[["stratum", "score", "auroc", "auroc_lo", "auroc_hi"]].round(4).to_string(index=False))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fetch", action="store_true")
    ap.add_argument("--evaluate", action="store_true")
    ap.add_argument("--flank", type=int, default=2000)
    args = ap.parse_args()
    if not args.fetch and not args.evaluate:
        ap.error("Pass --fetch and/or --evaluate")
    if args.fetch:
        fetch_context_and_conservation(flank=args.flank)
    if args.evaluate:
        evaluate_baselines()


if __name__ == "__main__":
    main()

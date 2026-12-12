"""Phase 3 Unified Context & Window Benchmark Runner.

Supports three evaluation modes cleanly on CPU (MockScorer) and Kaggle GPU:
  1. ctx2k   : Native +-2 kb genomic context around the 21 Kircher MPRA elements
               (data/elements_ctx2k.fa + data/elements_ctx2k.tsv), scoring only
               the central oligo bases offset .. offset + oligo_len - 1.
  2. clinvar : ClinVar Pathogenic vs. Benign SNVs stratified by coding, splice,
               and noncoding (data/clinvar_variants.tsv + data/clinvar_windows.fa).
  3. eqtl    : GTEx SuSiE fine-mapped causal eQTLs (PIP>=0.90) vs. matched low-PIP
               credible-set controls (data/eqtl_variants.tsv + data/eqtl_windows.fa).

Example local dry run (CPU, zero GPU):
  python scripts/17_score_windows.py --dataset ctx2k --model mock_gc --K 4 --elements FOXE1,HNF4A
  python scripts/17_score_windows.py --dataset clinvar --model mock_gc --K 4 --limit 30
  python scripts/17_score_windows.py --dataset eqtl --model mock_gc --K 4 --limit 30
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from nullcal.data import read_fasta  # noqa: E402
from nullcal.decompose import variance_decomposition  # noqa: E402
from nullcal.evaluate import (  # noqa: E402
    abstention_comparison,
    decomposition_diagnostics,
    per_element,
    summarize,
    weighted_element_summary,
)
from nullcal.nullcal import element_deltas, variant_scores, window_variant_score  # noqa: E402
from nullcal.scorers import CompositionMockScorer, load_scorer  # noqa: E402


def _eval_binary_group(gdf: pd.DataFrame, group_name: str) -> list[dict]:
    y = gdf["label"].to_numpy().astype(int)
    rows = []
    for sc in ["raw", "strand", "nullcal_diff", "nullcal", "mono_null", "tri_null"]:
        s = gdf[sc].to_numpy()
        abs_s = np.abs(s)
        top_n = max(1, int(np.ceil(0.10 * len(y))))
        top_prec = float(y[np.argsort(abs_s)[::-1][:top_n]].mean())
        rows.append({
            "group": group_name,
            "score": sc,
            "n_total": int(len(gdf)),
            "n_pos": int((y == 1).sum()),
            "auroc": float(roc_auc_score(y, abs_s)),
            "auprc": float(average_precision_score(y, abs_s)),
            "top10_prec": top_prec,
            "signed_auroc": float(roc_auc_score(y, s)),
        })
    return rows


def run_ctx2k(scorer, args) -> None:
    ctx_seqs = read_fasta(ROOT / "data" / "elements_ctx2k.fa")
    meta = pd.read_csv(ROOT / "data" / "elements_ctx2k.tsv", sep="\t").set_index("Element")
    variants = pd.read_csv(ROOT / "data" / "variants.tsv", sep="\t")

    elems = list(ctx_seqs.keys())
    if args.elements:
        wanted = [e.strip() for e in args.elements.split(",") if e.strip()]
        elems = [e for e in elems if e in wanted]
    if args.limit > 0:
        elems = elems[: args.limit]

    tag = args.tag or args.model
    delta_dir = ROOT / "results" / "deltas" / f"ctx2k_{tag}"
    delta_dir.mkdir(parents=True, exist_ok=True)

    t0 = time.time()
    scored_parts = []
    for k_idx, elem in enumerate(elems, 1):
        m = meta.loc[elem]
        offset = int(m["offset"])
        oligo_len = int(m["oligo_len"])
        ctx_seq = ctx_seqs[elem]
        snv = variants[variants["Element"] == elem].copy()
        D_full = element_deltas(
            scorer,
            ctx_seq,
            K=args.K,
            seed=args.seed,
            positions=range(offset, offset + oligo_len),
            half_width=args.half_width,
        )
        D_oligo = D_full[offset: offset + oligo_len]
        np.savez_compressed(
            delta_dir / f"{elem}.npz",
            D=D_oligo.astype(np.float32),
            K=np.array(args.K),
            half_width=np.array(-1 if args.half_width is None else args.half_width),
            offset=np.array(offset),
        )
        scored_parts.append(variant_scores(snv, D_oligo, K=args.K, seed=args.seed))
        print(f"[ctx2k {k_idx}/{len(elems)}] {elem} ({oligo_len} in {len(ctx_seq)} bp) elapsed={time.time() - t0:.1f}s", flush=True)

    df = pd.concat(scored_parts, ignore_index=True)
    scores_path = ROOT / "results" / f"scores_ctx2k_{tag}.tsv.gz"
    df.to_csv(scores_path, sep="\t", index=False, compression="gzip")

    scores = [s for s in ["raw", "strand", "mono_null", "random_shift", "nullcal_diff", "nullcal", "tri_null"] if s in df.columns]
    pe_nullcal = per_element(df, "nullcal")
    pe_nullcal.to_csv(ROOT / "results" / f"phase3_ctx2k_per_element_{tag}.tsv", sep="\t", index=False)
    summ = summarize(df, scores, ref="raw")
    summ.to_csv(ROOT / "results" / f"phase3_ctx2k_summary_{tag}.tsv", sep="\t", index=False)
    w_rows = [{"score": s, **weighted_element_summary(per_element(df, s))} for s in scores]
    pd.DataFrame(w_rows).to_csv(ROOT / "results" / f"phase3_ctx2k_weighted_{tag}.tsv", sep="\t", index=False)
    decomposition_diagnostics(df).to_csv(ROOT / "results" / f"phase3_ctx2k_variance_{tag}.tsv", sep="\t", index=False)
    abstention_comparison(df).to_csv(ROOT / "results" / f"phase3_ctx2k_abstention_{tag}.tsv", sep="\t", index=False)
    print(f"Saved ctx2k outputs to {scores_path}")


def run_window_benchmark(scorer, args, dataset: str) -> None:
    if dataset == "clinvar":
        var_path = ROOT / "data" / "clinvar_variants.tsv"
        fa_path = ROOT / "data" / "clinvar_windows.fa"
        group_col = "group"
    elif dataset == "eqtl":
        var_path = ROOT / "data" / "eqtl_variants.tsv"
        fa_path = ROOT / "data" / "eqtl_windows.fa"
        group_col = "tissue"
    else:
        raise ValueError(dataset)

    df = pd.read_csv(var_path, sep="\t")
    seqs = read_fasta(fa_path)
    if args.limit > 0:
        # Stratified sample so both classes remain represented in dry runs
        df = (
            df.groupby([group_col, "label"], group_keys=False)
            .head(max(2, args.limit // max(1, df[group_col].nunique() * 2)))
            .reset_index(drop=True)
        )

    tag = args.tag or args.model
    t0 = time.time()
    out_rows = []
    for idx, r in enumerate(df.itertuples(index=False), 1):
        seq = seqs[r.variant_id]
        pos = int(r.pos_in_window)
        if seq[pos] != r.Ref:
            raise ValueError(f"Ref mismatch on {r.variant_id}: expected {r.Ref}, found {seq[pos]}")
        res = window_variant_score(
            scorer,
            seq,
            pos=pos,
            alt=r.Alt,
            K=args.K,
            seed=args.seed + idx,
            half_width=args.half_width,
        )
        out_rows.append(res)
        if idx % 100 == 0 or idx == len(df):
            print(f"[{dataset} {idx}/{len(df)}] elapsed={time.time() - t0:.1f}s", flush=True)

    res_df = pd.concat([df.reset_index(drop=True), pd.DataFrame(out_rows)], axis=1)
    scores_path = ROOT / "results" / f"scores_{dataset}_{tag}.tsv.gz"
    res_df.to_csv(scores_path, sep="\t", index=False, compression="gzip")

    eval_rows = []
    vdec_rows = []
    for grp, gdf in res_df.groupby(group_col, sort=False):
        eval_rows.extend(_eval_binary_group(gdf, str(grp)))
        vd = variance_decomposition(gdf)
        vd["group"] = str(grp)
        vd["n_variants"] = int(len(gdf))
        vdec_rows.append(vd)
    if len(res_df[group_col].unique()) > 1:
        eval_rows.extend(_eval_binary_group(res_df, "ALL"))

    eval_df = pd.DataFrame(eval_rows)
    vdec_df = pd.DataFrame(vdec_rows)
    eval_path = ROOT / "results" / f"phase3_{dataset}_eval_{tag}.tsv"
    vdec_path = ROOT / "results" / f"phase3_{dataset}_variance_{tag}.tsv"
    eval_df.to_csv(eval_path, sep="\t", index=False)
    vdec_df.to_csv(vdec_path, sep="\t", index=False)
    meta_out = {
        "dataset": dataset,
        "model": args.model,
        "tag": tag,
        "K": args.K,
        "half_width": args.half_width,
        "n_variants": int(len(res_df)),
        "elapsed_sec": round(time.time() - t0, 2),
    }
    (ROOT / "results" / f"phase3_{dataset}_meta_{tag}.json").write_text(json.dumps(meta_out, indent=2))
    print(eval_df[eval_df["score"].isin(["raw", "nullcal_diff", "nullcal"])].to_string(index=False))


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--dataset", required=True, choices=["ctx2k", "clinvar", "eqtl"])
    p.add_argument("--model", required=True)
    p.add_argument("--K", type=int, default=16)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--fp16", action="store_true")
    p.add_argument("--batch-size", type=int, default=64)
    p.add_argument("--half-width", type=int, default=None)
    p.add_argument("--elements", default="")
    p.add_argument("--tag", default="")
    p.add_argument("--limit", type=int, default=0)
    args = p.parse_args()

    if args.model == "mock_gc":
        scorer = CompositionMockScorer(gc_weight=1.0, noise=0.01, seed=args.seed)
    else:
        scorer = load_scorer(args.model, fp16=args.fp16, batch_size=args.batch_size)
    if args.dataset == "ctx2k":
        run_ctx2k(scorer, args)
    else:
        run_window_benchmark(scorer, args, args.dataset)


if __name__ == "__main__":
    main()

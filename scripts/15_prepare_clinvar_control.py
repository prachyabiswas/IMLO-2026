"""Phase 2.3: Build a clean ClinVar positive-control SNV benchmark.

Compares coding / canonical-splice pathogenic-vs-benign SNVs against
non-coding (UTR / intronic / regulatory) SNVs in 401 bp hg19 windows
(matching the ~250-600 bp length scale of the Kircher MPRA elements).

Usage:
  1. Probe available high-confidence SNV counts by consequence:
       python scripts/15_prepare_clinvar_control.py --probe
  2. Fetch balanced ClinVar SNVs + 401 bp UCSC hg19 reference windows:
       python scripts/15_prepare_clinvar_control.py --fetch --per-class 150 --flank 200
  3. Run local offline composition/GC baseline audit (zero GPU):
       python scripts/15_prepare_clinvar_control.py --evaluate
"""
from __future__ import annotations

import argparse
import json
import ssl
import sys
import time
import urllib.parse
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


VALID_CHROMS = {str(i) for i in range(1, 23)} | {"X"}
HIGH_CONF_REVIEWS = (
    "criteria provided, multiple submitters, no conflicts",
    "reviewed by expert panel",
    "practice guideline",
)
CODING_OR_SPLICE_CONS = {
    "NON_SYNONYMOUS", "STOP_GAINED", "STOP_LOST", "SYNONYMOUS",
    "CANONICAL_SPLICE", "SPLICE_SITE", "FRAME_SHIFT", "INFRAME",
}

GROUP_CONSEQUENCES = {
    "coding": ["NON_SYNONYMOUS"],
    "splice": ["CANONICAL_SPLICE", "SPLICE_SITE"],
    "noncoding": ["INTRONIC", "5PRIME_UTR", "3PRIME_UTR", "REGULATORY"],
}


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
    raise RuntimeError(f"Request failed ({url}): {last}")


def _myvariant_query(q: str, fields: str = "", size: int = 0, from_: int = 0) -> dict:
    params = {"q": q, "size": size, "from": from_}
    if fields:
        params["fields"] = fields
    url = "https://myvariant.info/v1/query?" + urllib.parse.urlencode(params)
    return _get_json(url)


def probe_counts() -> None:
    cons_list = [
        "NON_SYNONYMOUS", "STOP_GAINED", "CANONICAL_SPLICE", "SPLICE_SITE",
        "SYNONYMOUS", "INTRONIC", "5PRIME_UTR", "3PRIME_UTR",
        "UPSTREAM", "DOWNSTREAM", "REGULATORY", "INTERGENIC",
    ]
    print(f"{'consequence':18s} {'Path(all)':>10s} {'Ben(all)':>10s} {'Path(2+sub)':>12s} {'Ben(2+sub)':>12s}")
    for cons in cons_list:
        p_all = _myvariant_query(
            f"cadd.consequence:{cons} AND clinvar.rcv.clinical_significance:Pathogenic AND _exists_:clinvar.hg19"
        ).get("total", 0)
        b_all = _myvariant_query(
            f"cadd.consequence:{cons} AND clinvar.rcv.clinical_significance:Benign AND _exists_:clinvar.hg19"
        ).get("total", 0)
        p_hc = _myvariant_query(
            f'cadd.consequence:{cons} AND clinvar.rcv.clinical_significance:Pathogenic '
            f'AND clinvar.rcv.review_status:("multiple submitters" OR "expert panel") AND _exists_:clinvar.hg19'
        ).get("total", 0)
        b_hc = _myvariant_query(
            f'cadd.consequence:{cons} AND clinvar.rcv.clinical_significance:Benign '
            f'AND clinvar.rcv.review_status:("multiple submitters" OR "expert panel") AND _exists_:clinvar.hg19'
        ).get("total", 0)
        print(f"{cons:18s} {p_all:10d} {b_all:10d} {p_hc:12d} {b_hc:12d}")


def _parse_rcv(rcv) -> tuple[str | None, str | None]:
    """Return (label_str, review_status) only if high-confidence and unanimous."""
    if not rcv:
        return None, None
    items = rcv if isinstance(rcv, list) else [rcv]
    hc_sigs = []
    hc_revs = []
    all_sigs = set()
    for it in items:
        if not isinstance(it, dict):
            continue
        sig = str(it.get("clinical_significance", "")).strip()
        rev = str(it.get("review_status", "")).strip().lower()
        if sig:
            all_sigs.add(sig.lower())
        if any(hc in rev for hc in HIGH_CONF_REVIEWS):
            hc_sigs.append(sig)
            hc_revs.append(rev)
    if not hc_sigs:
        return None, None
    norm = {s.lower() for s in hc_sigs}
    # Require clean, non-conflicting Pathogenic vs Benign
    if norm <= {"pathogenic", "likely pathogenic", "pathogenic/likely pathogenic"} and "pathogenic" in norm:
        if any("benign" in s or "uncertain" in s for s in all_sigs):
            return None, None
        return "Pathogenic", hc_revs[0]
    if norm <= {"benign", "likely benign", "benign/likely benign"} and "benign" in norm:
        if any("pathogenic" in s or "uncertain" in s for s in all_sigs):
            return None, None
        return "Benign", hc_revs[0]
    return None, None


def fetch_group_candidates(group: str, target_label: str, per_class: int) -> list[dict]:
    consequences = GROUP_CONSEQUENCES[group]
    cons_q = " OR ".join(consequences)
    q = (
        f"cadd.consequence:({cons_q}) "
        f"AND clinvar.rcv.clinical_significance:{target_label} "
        f'AND clinvar.rcv.review_status:("multiple submitters" OR "expert panel" OR "practice guideline") '
        f"AND _exists_:clinvar.hg19"
    )
    fields = "clinvar.chrom,clinvar.hg19,clinvar.ref,clinvar.alt,clinvar.rcv.clinical_significance,clinvar.rcv.review_status,cadd.consequence"
    picked = []
    seen_pos = set()
    # Oversample across offset slices so chromosomes are well represented
    batch_size = 500
    max_scan = 4000
    offset = 0
    while len(picked) < per_class * 2 and offset < max_scan:
        res = _myvariant_query(q, fields=fields, size=batch_size, from_=offset)
        hits = res.get("hits", [])
        if not hits:
            break
        offset += len(hits)
        for h in hits:
            clv = h.get("clinvar", {})
            cadd = h.get("cadd", {})
            chrom = str(clv.get("chrom", ""))
            hg19 = clv.get("hg19", {})
            if isinstance(hg19, list):
                hg19 = hg19[0] if hg19 else {}
            start = hg19.get("start")
            end = hg19.get("end")
            ref = str(clv.get("ref", "")).upper()
            alt = str(clv.get("alt", "")).upper()
            if (
                chrom not in VALID_CHROMS
                or not isinstance(start, int)
                or start != end
                or len(ref) != 1
                or len(alt) != 1
                or ref not in "ACGT"
                or alt not in "ACGT"
                or ref == alt
            ):
                continue
            sig_clean, rev_clean = _parse_rcv(clv.get("rcv"))
            if sig_clean != target_label:
                continue
            key = (chrom, start, ref, alt)
            if key in seen_pos:
                continue
            seen_pos.add(key)
            cons_raw = cadd.get("consequence", "")
            cons_list = [str(c).upper() for c in (cons_raw if isinstance(cons_raw, list) else [cons_raw]) if c]
            if group == "noncoding" and any(c in CODING_OR_SPLICE_CONS for c in cons_list):
                continue
            cons = next((c for c in cons_list if c in GROUP_CONSEQUENCES[group]), cons_list[0] if cons_list else "")
            picked.append({
                "group": group,
                "consequence": cons,
                "label": 1 if target_label == "Pathogenic" else 0,
                "sig": sig_clean,
                "chrom": f"chr{chrom}",
                "hg19_pos": start,
                "ref": ref,
                "alt": alt,
                "review_status": rev_clean,
            })
        if len(hits) < batch_size:
            break
    # Deterministic chromosome-balanced subsample + >=50bp locus separation
    rng = np.random.default_rng(42 if target_label == "Pathogenic" else 43)
    by_chr = defaultdict(list)
    for row in picked:
        by_chr[row["chrom"]].append(row)
    balanced = []
    used_loci: dict[str, list[int]] = defaultdict(list)
    chrs = sorted(by_chr.keys())
    for c in chrs:
        rng.shuffle(by_chr[c])
    while len(balanced) < int(per_class * 1.25):
        added = False
        for c in chrs:
            while by_chr[c]:
                cand = by_chr[c].pop()
                pos = int(cand["hg19_pos"])
                if any(abs(pos - p0) < 50 for p0 in used_loci[c]):
                    continue
                used_loci[c].append(pos)
                balanced.append(cand)
                added = True
                break
            if len(balanced) >= int(per_class * 1.25):
                break
        if not added:
            break
    return balanced


def fetch_ensembl_windows_grch37(cands: list[dict], flank: int, batch_size: int = 40) -> list[str]:
    """Batch-fetch 1-based [pos-flank..pos+flank] GRCh37 DNA windows via Ensembl REST POST."""
    ctx = _ssl_ctx()
    out = [""] * len(cands)
    for start in range(0, len(cands), batch_size):
        chunk = cands[start: start + batch_size]
        regions = []
        for c in chunk:
            ch = str(c["chrom"]).replace("chr", "")
            pos = int(c["hg19_pos"])
            regions.append(f"{ch}:{pos - flank}..{pos + flank}:1")
        payload = json.dumps({"regions": regions}).encode("utf-8")
        last = None
        for attempt in range(3):
            try:
                req = urllib.request.Request(
                    "https://grch37.rest.ensembl.org/sequence/region/human",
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
            raise RuntimeError(f"Ensembl GRCh37 batch failed: {last}")
    return out


def fetch_dataset(per_class: int, flank: int) -> None:
    data_dir = ROOT / "data"
    rows = []
    fa_records = []
    idx = 0

    for group in ["coding", "splice", "noncoding"]:
        for lbl_name in ["Pathogenic", "Benign"]:
            cands = fetch_group_candidates(group, lbl_name, per_class)
            seqs_list = fetch_ensembl_windows_grch37(cands, flank)

            kept = 0
            for i_cand, cand in enumerate(cands):
                if kept >= per_class:
                    break
                chrom = cand["chrom"]
                pos = int(cand["hg19_pos"])
                seq = seqs_list[i_cand]
                if len(seq) != 2 * flank + 1 or "N" in seq:
                    continue
                if seq[flank] != cand["ref"]:
                    continue
                idx += 1
                kept += 1
                vid = f"CV_{idx:04d}"
                gc = (seq.count("G") + seq.count("C")) / len(seq)
                rows.append({
                    "variant_id": vid,
                    "Element": vid,
                    "group": group,
                    "consequence": cand["consequence"],
                    "label": cand["label"],
                    "Value": 1.0 if cand["label"] == 1 else 0.0,
                    "chrom": chrom,
                    "Position": pos,
                    "hg19_pos": pos,
                    "Ref": cand["ref"],
                    "Alt": cand["alt"],
                    "pos_in_window": flank,
                    "window_len": len(seq),
                    "gc_window": round(gc, 4),
                    "review_status": cand["review_status"],
                })
                fa_records.append(
                    f">{vid} {chrom}:{pos - flank}-{pos + flank} "
                    f"group={group} label={cand['label']} ref={cand['ref']} alt={cand['alt']}\n{seq}\n"
                )
            print(f"[{group:9s} | {lbl_name:10s}] candidates={len(cands):3d} kept={kept:3d}", flush=True)

    df = pd.DataFrame(rows)
    tsv_path = data_dir / "clinvar_variants.tsv"
    fa_path = data_dir / "clinvar_windows.fa"
    summary_path = data_dir / "clinvar_summary.json"
    df.to_csv(tsv_path, sep="\t", index=False)
    fa_path.write_text("".join(fa_records), encoding="utf-8")

    summary = {
        "n_total": int(len(df)),
        "window_len": int(2 * flank + 1),
        "flank": int(flank),
        "counts": (
            df.groupby(["group", "label"])
            .agg(n=("variant_id", "count"), gc_mean=("gc_window", "mean"))
            .reset_index()
            .to_dict(orient="records")
        ),
    }
    summary_path.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Saved {len(df)} variants to {tsv_path} and {fa_path}")


def evaluate_local() -> None:
    tsv_path = ROOT / "data" / "clinvar_variants.tsv"
    fa_path = ROOT / "data" / "clinvar_windows.fa"
    if not tsv_path.exists() or not fa_path.exists():
        raise FileNotFoundError("Run with --fetch first to generate data/clinvar_variants.tsv and clinvar_windows.fa")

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
        is_gc_ref = int(r.Ref in "GC")
        is_gc_alt = int(r.Alt in "GC")
        gc_change = is_gc_alt - is_gc_ref
        cpg_ref = int((i > 0 and s[i - 1:i + 1] == "CG") or (i + 1 < len(s) and s[i:i + 2] == "CG"))
        feats.append([r.gc_window, gc_local, gc_change, abs(gc_change), cpg_ref, is_gc_ref])

    X = np.asarray(feats, dtype=float)
    df["cpg_ref"] = X[:, 4]
    df["abs_gc_change"] = X[:, 3]

    out_rows = []
    skf = StratifiedKFold(n_splits=5, shuffle=True, random_state=42)
    for grp, gdf in df.groupby("group", sort=False):
        idx = gdf.index.to_numpy()
        y = gdf["label"].to_numpy()
        oof = np.zeros(len(idx))
        for tr, te in skf.split(X[idx], y):
            clf = LogisticRegression(max_iter=1000)
            clf.fit(X[idx[tr]], y[tr])
            oof[te] = clf.predict_proba(X[idx[te]])[:, 1]
        out_rows.append({
            "group": grp,
            "n_total": int(len(gdf)),
            "n_pathogenic": int((y == 1).sum()),
            "n_benign": int((y == 0).sum()),
            "gc_path_mean": float(gdf.loc[y == 1, "gc_window"].mean()),
            "gc_ben_mean": float(gdf.loc[y == 0, "gc_window"].mean()),
            "baseline_gc_win_auroc": float(roc_auc_score(y, gdf["gc_window"])),
            "baseline_cpg_auroc": float(roc_auc_score(y, gdf["cpg_ref"])),
            "baseline_seq_lr5cv_auroc": float(roc_auc_score(y, oof)),
            "baseline_seq_lr5cv_auprc": float(average_precision_score(y, oof)),
            "baseline_top10_prec": float(
                y[np.argsort(oof)[::-1][:max(1, int(np.ceil(0.10 * len(y))))]].mean()
            ),
        })

    out_df = pd.DataFrame(out_rows)
    out_path = ROOT / "results" / "phase2_clinvar_baselines.tsv"
    out_df.to_csv(out_path, sep="\t", index=False)
    print(out_df.to_string(index=False))


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--probe", action="store_true")
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--evaluate", action="store_true")
    p.add_argument("--per-class", type=int, default=150)
    p.add_argument("--flank", type=int, default=200)
    args = p.parse_args()

    if args.probe:
        probe_counts()
    if args.fetch:
        fetch_dataset(args.per_class, args.flank)
    if args.evaluate:
        evaluate_local()


if __name__ == "__main__":
    main()

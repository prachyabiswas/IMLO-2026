"""CPU unit tests (no model weights). Run: python -m pytest -q tests"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from collections import Counter  # noqa: E402
from itertools import permutations  # noqa: E402

from nullcal.cost import (  # noqa: E402
    MEASURED_RUNS, build_cost_table, decision_rule_summary,
    gpu_seconds_per_1k, selective_gating_fraction,
)
from nullcal.data import ELEMENT_METADATA, PRIMARY_ELEMENTS, read_fasta  # noqa: E402
from nullcal.decompose import PART_COLUMNS, explained_fraction, variance_decomposition  # noqa: E402
from nullcal.evaluate import (  # noqa: E402
    abstention_comparison, benjamini_hochberg, decomposition_diagnostics, fdr_table,
    p11_composition_vs_gain, per_element, regulatory_class_summary, summarize_by_gc,
    weighted_element_summary,
)
from nullcal.nullcal import element_deltas, variant_scores  # noqa: E402
from nullcal.scorers import CompositionMockScorer, KmerMaskedScorer  # noqa: E402
from nullcal.shuffle import (  # noqa: E402
    FIXED_HALF_WIDTH, KIND_K, dinuc_counts, dinuc_shuffle, klet_counts,
    klet_shuffle, matched_background,
)
from nullcal.synthetic import (  # noqa: E402
    MotifCompositionMockScorer, evaluate_synthetic_suite, score_synthetic_suite,
)
from nullcal.window_sweep import LocalContextMockScorer, run_window_sweep  # noqa: E402

SEQS = read_fasta(ROOT / "data" / "elements.fa")
SNV = pd.read_csv(ROOT / "data" / "variants.tsv", sep="\t")


def rng_seq(n, seed=0):
    """A random ACGT string of length n, for arithmetic-only tests."""
    return np.random.default_rng(seed).choice(list("ACGT"), n)


def test_dinuc_shuffle_preserves_counts():
    rng = np.random.default_rng(1)
    s = SEQS["F9"]
    for _ in range(50):
        t = dinuc_shuffle(s, rng)
        assert dinuc_counts(t) == dinuc_counts(s) and t[0] == s[0] and t[-1] == s[-1]


def test_matched_background_keeps_context():
    rng = np.random.default_rng(2)
    s = SEQS["HBB"]
    for i in [0, 1, 50, len(s) - 2, len(s) - 1]:
        b = matched_background(s, i, rng)
        assert b[max(i - 1, 0):i + 2] == s[max(i - 1, 0):i + 2]
        assert dinuc_counts(b) == dinuc_counts(s)


def test_nullcal_removes_pure_composition_shortcut():
    """A 'model' that only counts GC gets raw scores driven by GC change and a
    calibrated score of exactly zero."""
    s = SEQS["HBB"]
    g = SNV[SNV.Element == "HBB"].reset_index(drop=True)
    D = element_deltas(CompositionMockScorer(1.0), s, K=4, positions=range(len(s)))
    out = variant_scores(g, D, 4)
    assert np.allclose(out.raw, -out.gc_change)
    assert np.allclose(out.nullcal_diff, 0, atol=1e-5)


def test_strand_average_is_symmetric_for_mock():
    s = SEQS["HBB"]
    g = SNV[SNV.Element == "HBB"].reset_index(drop=True)
    D = element_deltas(CompositionMockScorer(1.0), s, K=2, positions=range(len(s)))
    out = variant_scores(g, D, 2)
    assert np.allclose(out.raw, out.raw_rc)


# --- k-let shuffling at every level -----------------------------------------

def test_klet_shuffle_preserves_counts_at_every_k():
    rng = np.random.default_rng(11)
    s = SEQS["F9"]
    for k in (1, 2, 3):
        for _ in range(20):
            t = klet_shuffle(s, k, rng)
            assert len(t) == len(s)
            assert klet_counts(t, k) == klet_counts(s, k)
            if k > 1:
                assert t[:k - 1] == s[:k - 1] and t[-(k - 1):] == s[-(k - 1):]


def test_klet_levels_nest():
    """A k-preserving shuffle preserves every lower level too.

    This is what makes the decomposition in decompose.py a decomposition and
    not three unrelated corrections.
    """
    rng = np.random.default_rng(12)
    s = SEQS["F9"]
    for _ in range(20):
        t = klet_shuffle(s, 3, rng)
        assert klet_counts(t, 3) == klet_counts(s, 3)
        assert klet_counts(t, 2) == klet_counts(s, 2)
        assert klet_counts(t, 1) == klet_counts(s, 1)
        u = klet_shuffle(s, 2, rng)
        assert klet_counts(u, 2) == klet_counts(s, 2)
        assert klet_counts(u, 1) == klet_counts(s, 1)


def test_shuffle_is_uniform_over_rearrangements():
    """A biased shuffler would make the subtracted mean the mean of the wrong
    background, so uniformity has to be tested rather than assumed.

    ACAGATACG has exactly 12 rearrangements with identical dinucleotide counts
    and the same first and last letter. 20,000 draws are binned over them and
    compared with a uniform expectation (chi-square, 11 degrees of freedom).
    """
    s = "ACAGATACG"
    target = Counter(s[i:i + 2] for i in range(len(s) - 1))
    valid = sorted({"".join(p) for p in permutations(s)
                    if Counter("".join(p)[i:i + 2] for i in range(len(s) - 1)) == target
                    and p[0] == s[0] and p[-1] == s[-1]})
    assert len(valid) == 12

    rng = np.random.default_rng(2026)
    n = 20_000
    seen = Counter(klet_shuffle(s, 2, rng) for _ in range(n))
    assert set(seen) <= set(valid), "shuffler produced a sequence with different dinucleotide counts"
    exp = n / len(valid)
    chi2 = sum((seen.get(v, 0) - exp) ** 2 / exp for v in valid)
    assert chi2 < 35.0, f"shuffle looks non-uniform over the 12 rearrangements (chi2={chi2:.1f}, df=11)"


def test_matched_background_preserves_its_level_and_the_window():
    rng = np.random.default_rng(13)
    s = SEQS["HBB"]
    w = FIXED_HALF_WIDTH
    for kind, k in KIND_K.items():
        for i in (0, 1, 50, len(s) - 2, len(s) - 1):
            b = matched_background(s, i, rng, kind)
            lo, hi = max(i - w, 0), min(i + w + 1, len(s))
            assert len(b) == len(s)
            assert b[lo:hi] == s[lo:hi], f"{kind}: fixed window moved"
            assert klet_counts(b, k) == klet_counts(s, k), f"{kind}: level-{k} counts changed"


# --- Proposal 4: the nested decomposition -----------------------------------

def test_decomposition_sums_to_the_observed_delta():
    s = SEQS["HBB"]
    g = SNV[SNV.Element == "HBB"].reset_index(drop=True)
    D = element_deltas(CompositionMockScorer(1.0), s, K=3, positions=range(len(s)))
    out = variant_scores(g, D, 3)
    total = sum(out[c] for c in PART_COLUMNS)
    assert np.allclose(total, out.strand, atol=1e-5)


def test_pure_composition_model_has_no_order_part():
    """A 'model' that only counts GC must put its whole score in part_mono:
    nothing is added by dinucleotide, trinucleotide or positional structure.

    This is the end-to-end check that the decomposition measures what it claims
    to -- it tests the mathematics and the background plumbing at once.
    """
    s = SEQS["HBB"]
    g = SNV[SNV.Element == "HBB"].reset_index(drop=True)
    D = element_deltas(CompositionMockScorer(1.0), s, K=3, positions=range(len(s)))
    out = variant_scores(g, D, 3)
    assert np.allclose(out.part_mono, -out.gc_change, atol=1e-5)
    for c in ("part_di", "part_tri", "part_order"):
        assert np.allclose(out[c], 0, atol=1e-5), f"{c} should vanish for a pure GC counter"
    share = explained_fraction({c: out[c].to_numpy() for c in PART_COLUMNS})
    assert share["part_mono"] > 0.99


# --- k-mer tokenised models (Nucleotide Transformer) ------------------------
# These exercise the position-to-token arithmetic only. They must not download
# a model, so the HF __init__ is bypassed deliberately.

class _StubKmer(KmerMaskedScorer):
    def __init__(self, k=6):
        self.K_TOK = k


@pytest.mark.parametrize("L", [187, 259, 600, 601, 11, 6, 5])
def test_kmer_locate_points_at_the_base_it_should(L):
    s = "".join(rng_seq(L))
    sc = _StubKmer()
    toks = sc._kmers(s)
    assert "".join(toks) == s, "tokenisation must be a partition of the sequence"
    for p in range(L):
        idx, off = sc._locate(L, p)
        assert toks[idx][off] == s[p], f"position {p} maps to the wrong base"


@pytest.mark.parametrize("L", [187, 600, 601])
def test_kmer_token_fits_inside_the_required_window(L):
    """The whole token containing the variant must lie within the fixed window,
    or a shuffle could change the candidate tokens by more than the variant."""
    sc = _StubKmer()
    w = KmerMaskedScorer.required_half_width
    starts = [0]
    for t in sc._kmers("N" * L)[:-1]:
        starts.append(starts[-1] + len(t))
    for p in range(L):
        idx, _ = sc._locate(L, p)
        lo = starts[idx]
        hi = lo + len(sc._kmers("N" * L)[idx]) - 1
        assert p - w <= lo and hi <= p + w, f"token for {p} spans [{lo},{hi}], window is +/-{w}"


def test_wider_window_still_preserves_its_level_and_the_whole_token():
    s = "".join(rng_seq(300))
    rng = np.random.default_rng(3)
    w = KmerMaskedScorer.required_half_width
    i = 151
    for kind, k in KIND_K.items():
        b = matched_background(s, i, rng, kind, half_width=w)
        assert len(b) == len(s)
        assert b[i - w:i + w + 1] == s[i - w:i + w + 1], "fixed window changed"
        assert klet_counts(b, k) == klet_counts(s, k), f"{kind} counts not preserved"


def test_half_width_below_the_minimum_is_refused():
    s = "".join(rng_seq(60))
    with pytest.raises(ValueError):
        matched_background(s, 30, np.random.default_rng(0), "tri", half_width=1)


def test_benjamini_hochberg_exact_and_nan_safe():
    p = np.array([0.04, 0.01, np.nan, 0.03, 0.50])
    q = benjamini_hochberg(p)
    # 4 finite p-values: sorted [0.01, 0.03, 0.04, 0.50]
    # raw BH: [4*0.01/1=0.04, 4*0.03/2=0.06, 4*0.04/3=0.05333..., 4*0.50/4=0.50]
    # reverse cummin: [0.04, 0.05333..., 0.05333..., 0.50]
    assert np.isnan(q[2])
    assert np.allclose(q[[1, 3, 0, 4]], [0.04, 0.16 / 3, 0.16 / 3, 0.50])
    assert np.all((q[np.isfinite(q)] >= 0) & (q[np.isfinite(q)] <= 1))


def test_per_element_and_fdr_table():
    sub = SNV[SNV.Element.isin(["F9", "HBB", "HBG1"])].copy()
    sub["s_zero"] = 0.0
    sub["s_same"] = 0.0
    # s_signal tracks true label strongly on every element
    sub["s_signal"] = np.where(sub.functional == 1, 2.0, 0.1)

    pe = per_element(sub, "s_signal")
    assert {"auroc_pval", "auroc_qval", "spearman_pval", "spearman_qval"}.issubset(pe.columns)
    assert (pe["auroc_qval"] >= pe["auroc_pval"] - 1e-12).all()
    assert (pe["auroc_qval"] < 0.05).all()

    sgc = summarize_by_gc(sub, ["s_zero", "s_same", "s_signal"], ref="s_zero")
    assert {"p_vs_ref", "q_vs_ref"}.issubset(sgc.columns)
    assert np.isnan(sgc.loc[sgc.score == "s_zero", "q_vs_ref"]).all()
    assert np.allclose(sgc.loc[sgc.score == "s_same", "p_vs_ref"], 1.0)

    ft = fdr_table(sub, ["s_zero", "s_signal"], ref="s_zero")
    assert {"n_auroc_p_lt_05", "n_auroc_fdr_within", "n_auroc_fdr_global", "q_vs_ref"}.issubset(ft.columns)
    assert (ft.loc[ft.score == "s_signal", "n_auroc_fdr_global"] == 3).all()


def test_cost_scaling_and_decision_rule():
    hy = MEASURED_RUNS["hyena"]
    # Exact measured full-run reconstruction at K=32, 3 levels
    s_full = gpu_seconds_per_1k(hy, K=32, n_levels=3, sparse=False)
    assert np.isclose(s_full * hy.n_snv / 1000.0, hy.wall_seconds, rtol=1e-6)
    # K=0 uses 1 background vs 1+3*32=97
    s_raw = gpu_seconds_per_1k(hy, K=0, n_levels=1, sparse=False)
    assert np.isclose(s_raw, s_full / 97.0, rtol=1e-6)
    # Selective gating saves compute compared to universal K=32 di-NullCal
    gate = selective_gating_fraction()
    assert 0.25 < gate < 0.40
    tbl = build_cost_table()
    assert {"gpu_sec_per_1k", "total_gpu_hours", "est_cloud_usd_t4"}.issubset(tbl.columns)
    assert len(tbl) == 36
    rule = decision_rule_summary()
    assert len(rule["failure_modes_requiring_human_review"]) >= 5


def test_synthetic_suite_scoring_and_palindrome_identity():
    syn = pd.read_csv(ROOT / "data" / "synthetic_suite.csv")
    # Small balanced slice covering all 5 tasks including Ebox palindrome pairs
    sub = pd.concat([
        syn[syn.task == "at_titration"].iloc[::25],
        syn[syn.task == "motif_vs_scrambled"].groupby("motif").head(20),
        syn[syn.task == "position_scan"].head(12),
        syn[syn.task == "spacing"].head(12),
        syn[syn.task == "strand_flip"].groupby("motif").head(10),
    ], ignore_index=True)

    sc_gc = score_synthetic_suite(sub, CompositionMockScorer(1.0), K=4, seed=7)
    assert np.allclose(sum(sc_gc[c] for c in PART_COLUMNS), sc_gc.strand, atol=1e-6)
    assert np.allclose(sc_gc.nullcal_diff, 0.0, atol=1e-6)
    assert np.allclose(sc_gc.part_order, 0.0, atol=1e-6)

    sc_mot = score_synthetic_suite(sub, MotifCompositionMockScorer(1.0, 5.0), K=4, seed=7)
    summ, rep = evaluate_synthetic_suite(sc_mot)
    assert abs(rep["at_titration_pearson_raw"]) > 0.9
    assert abs(rep["at_titration_pearson_nullcal"]) < 0.15
    assert rep["motif_vs_scrambled_q05_hits_nullcal"] == 4
    assert rep["motif_vs_scrambled_inverted_q05_hits_nullcal"] == 0
    assert rep["ebox_palindrome_max_abs_diff"] == 0.0
    assert {"qval_bh"}.issubset(summ.columns)


def test_p11_composition_predicts_gain():
    # Construct 4 elements where element order share monotonically drops while gain rises
    els = ["F9", "HBB", "HBG1", "LDLR"]
    sub = SNV[SNV.Element.isin(els)].copy()
    sub["raw"] = 0.0
    sub["nullcal"] = 0.0
    sub["part_mono"] = 0.0
    sub["part_di"] = 0.0
    sub["part_tri"] = 0.0
    sub["part_order"] = 0.0
    for idx, el in enumerate(els):
        m = sub.Element == el
        order_w = 0.9 - 0.25 * idx        # drops across elements: 0.9, 0.65, 0.4, 0.15
        sub.loc[m, "part_order"] = order_w
        sub.loc[m, "part_di"] = 1.0 - order_w
        # nullcal gain improves monotonically as composition share rises
        if idx >= 1:
            frac_good = 0.25 * idx
            func_mask = m & (sub.functional == 1)
            n_flip = int(round(frac_good * func_mask.sum()))
            flip_idx = sub.index[func_mask][:n_flip]
            sub.loc[flip_idx, "nullcal"] = 2.0
    el_df, sum_df = p11_composition_vs_gain(sub)
    assert len(el_df[el_df.stratum == "all"]) == 4
    row_all = sum_df[sum_df.stratum == "all"].iloc[0]
    assert row_all["spearman_rho_order_vs_d"] < -0.8
    assert bool(row_all["p11_pass"]) is True


def test_window_sweep_decays_order_share():
    out = run_window_sweep(
        LocalContextMockScorer(radius=6),
        SEQS,
        SNV,
        elements=("HBB",),
        widths=(2, 10),
        K=4,
        seed=1,
    )
    all_rows = out[out.stratum == "all"].set_index("half_width")
    assert all_rows.loc[2, "part_order"] > 0.15
    assert all_rows.loc[10, "part_order"] < 0.05


def test_recover_from_log_validates_and_merges(tmp_path):
    sys.path.insert(0, str(ROOT / "scripts"))
    from recover_from_log import recover_blocks

    # 1. Reject diagnostic (<21 elements) and bare-NaN JSON
    bad_log = (
        "--- BEGIN glm_report.json ---\n"
        '{"caduceus_ph": {"n_elements": 3}}\n'
        "--- END glm_report.json ---\n"
    )
    assert recover_blocks(bad_log, tmp_path) == []
    assert not (tmp_path / "glm_report.json").exists()

    nan_log = (
        "--- BEGIN glm_report.json ---\n"
        '{"hyena": {"n_elements": 21, "val": NaN}}\n'
        "--- END glm_report.json ---\n"
    )
    assert recover_blocks(nan_log, tmp_path) == []

    # 2. Recover valid 21-element files and merge across two logs
    good_log = (
        "--- BEGIN glm_report.json ---\n"
        '{"hyena": {"n_elements": 21}}\n'
        "--- END glm_report.json ---\n"
        "--- BEGIN per_element_auroc_hyena.tsv ---\n"
        "Element\traw\tnullcal\nHBB\t0.50\t0.51\n"
        "--- END per_element_auroc_hyena.tsv ---\n"
    )
    written = recover_blocks(good_log, tmp_path)
    assert set(written) == {"glm_report.json", "per_element_auroc_hyena.tsv"}

    log2 = (
        "--- BEGIN glm_report.json ---\n"
        '{"caduceus_ps": {"n_elements": 21}}\n'
        "--- END glm_report.json ---\n"
    )
    recover_blocks(log2, tmp_path)
    import json
    merged = json.loads((tmp_path / "glm_report.json").read_text())
    assert set(merged.keys()) == {"hyena", "caduceus_ps"}


def test_build_summary_hyena_and_scorecard(tmp_path):
    import shutil
    sys.path.insert(0, str(ROOT / "scripts"))
    from importlib import import_module
    mod = import_module("11_build_scorecard")

    for name in ("summary_by_gc_hyena.tsv", "summary_by_gc_caduceus_ps.tsv",
                 "decomposition_hyena.tsv", "decomposition_caduceus_ps.tsv"):
        shutil.copy(ROOT / "results" / name, tmp_path / name)

    summ = mod.build_summary_hyena(tmp_path)
    assert len(summ) == 6
    assert set(summ["score"]) == {"raw", "strand", "mono_null", "random_shift", "nullcal", "tri_null"}
    card = mod.build_predictions_scorecard(tmp_path)
    assert list(card["id"]) == [f"P{k}" for k in range(1, 12)]
    assert card.set_index("id").loc["P3", "overall_status"] == "FAIL"
    assert card.set_index("id").loc["P10", "overall_status"] == "PASS"


def test_synthetic_skip_rc_chunking_and_shard_merge(tmp_path):
    from importlib import import_module
    from nullcal.synthetic import _score_sequences

    class _DummyMasked:
        kind = "masked"
        rc_equivariant = True

        def masked_logprobs(self, seqs, pos):
            # Deterministic base-dependent logits shaped [len(seqs), 4]
            bases = "ACGT"
            out = np.zeros((len(seqs), 4), dtype=float)
            for idx, (s, p) in enumerate(zip(seqs, pos)):
                b = bases.index(s[p])
                out[idx] = -2.0
                out[idx, b] = -0.25 - 0.01 * (p % 5)
            return out

    syn = pd.read_csv(ROOT / "data" / "synthetic_suite.csv")
    sub = pd.concat([
        syn[syn.task == "at_titration"].iloc[::25],
        syn[syn.task == "motif_vs_scrambled"].groupby("motif").head(20),
        syn[syn.task == "position_scan"].head(12),
        syn[syn.task == "spacing"].head(12),
        syn[syn.task == "strand_flip"].groupby("motif").head(10),
    ], ignore_index=True)

    # 1. Chunked masked scoring must match unchunked exactly
    dummy = _DummyMasked()
    test_seqs = sub["sequence"].iloc[:11].tolist()
    a = _score_sequences(dummy, test_seqs, pll_stride=10, chunk_seqs=3)
    b = _score_sequences(dummy, test_seqs, pll_stride=10, chunk_seqs=100)
    assert np.allclose(a, b, atol=1e-12)

    # 2. skip_rc=True matches skip_rc=False on an RC-equivariant scorer
    scorer = MotifCompositionMockScorer(1.0, 5.0)
    scorer.rc_equivariant = True
    full = score_synthetic_suite(sub, scorer, K=4, seed=7)
    ref = score_synthetic_suite(sub, scorer, K=4, seed=7, skip_rc=False)
    assert np.allclose(full["raw"], ref["raw"], atol=1e-12)
    assert np.allclose(full["strand"], ref["strand"], atol=1e-12)
    assert np.allclose(full["nullcal_diff"], ref["nullcal_diff"], atol=1e-12)

    # 3. Sharded scoring + merge_shards restores exact order and report
    sys.path.insert(0, str(ROOT / "scripts"))
    mod = import_module("08_score_synthetic")
    for i in range(2):
        part = score_synthetic_suite(sub.iloc[i::2].reset_index(drop=True), scorer, K=4, seed=7)
        part.to_csv(tmp_path / f"synthetic_scores_dummy_part{i}of2.tsv.gz", sep="\t", index=False)

    rep_merged = mod.merge_shards(sub, "dummy", 2, tmp_path, K=4, wall_seconds=1.5)
    _, rep_ref = evaluate_synthetic_suite(full)
    assert rep_merged["at_titration_pearson_raw"] == rep_ref["at_titration_pearson_raw"]
    assert rep_merged["motif_vs_scrambled_positive_motifs"] == rep_ref["motif_vs_scrambled_positive_motifs"]
    assert (tmp_path / "synthetic_scores_dummy.tsv.gz").exists()
    assert not (tmp_path / "synthetic_scores_dummy_part0of2.tsv.gz").exists()


def test_phase1_variance_auprc_abstention_w0_and_metadata():
    # 1. ELEMENT_METADATA covers every PRIMARY_ELEMENT with promoter/enhancer labels
    assert set(ELEMENT_METADATA) == set(PRIMARY_ELEMENTS)
    assert all(v[0] in {"promoter", "enhancer"} for v in ELEMENT_METADATA.values())

    # 2. w=0 allowed for mono (k-1=0) while still disallowed for di/tri
    s = SEQS["HBB"]
    b0 = matched_background(s, 30, np.random.default_rng(11), "mono", half_width=0)
    assert len(b0) == len(s) and b0[30] == s[30] and klet_counts(b0, 1) == klet_counts(s, 1)
    with pytest.raises(ValueError):
        matched_background(s, 30, np.random.default_rng(11), "di", half_width=0)

    # 3. variance_decomposition identities: cov_share and seq_r2 each sum to 1.0
    rng = np.random.default_rng(42)
    parts = {
        "part_mono": rng.normal(0, 1.0, 200),
        "part_di": rng.normal(0, 0.7, 200),
        "part_tri": rng.normal(0, 0.3, 200),
        "part_order": rng.normal(0, 0.5, 200),
    }
    vd = variance_decomposition(parts)
    assert np.isclose(sum(vd[f"cov_share_{c}"] for c in PART_COLUMNS), 1.0, atol=1e-9)
    assert np.isclose(sum(vd[f"seq_r2_{c}"] for c in PART_COLUMNS), 1.0, atol=1e-9)
    assert vd["cancellation_ratio"] >= 1.0

    # 4. AUPRC, signed concordance, weighted summary, abstention_comparison, reg_class
    sub = SNV[SNV.Element.isin(["F9", "HBB", "HBG1", "SORT1"])].copy()
    sub["raw"] = np.where(sub.functional == 1, 2.5, 0.2) * np.sign(sub.effect.replace(0, 1.0))
    sub["nullcal_diff"] = sub["raw"] * 0.9
    sub["nullcal"] = sub["nullcal_diff"] / 0.8
    for c in PART_COLUMNS:
        sub[c] = sub["raw"] * 0.25
    pe = per_element(sub, "raw")
    assert {"auprc", "auprc_baseline", "spearman_signed", "pearson_abs", "n_func_eval"}.issubset(pe.columns)
    assert (pe["auprc"] > pe["auprc_baseline"]).all()
    w_sum = weighted_element_summary(pe)
    assert w_sum["w_auroc"] > 0.9 and w_sum["w_auprc"] > w_sum["w_auprc_baseline"]

    ab = abstention_comparison(sub)
    assert len(ab) == 7 and {"nullcal_diff", "nullcal", "raw"} <= set(ab["score"])
    dd = decomposition_diagnostics(sub)
    assert {"all", "gc_preserving", "gc_changing"} <= set(dd["stratum"])
    rc = regulatory_class_summary(sub)
    assert set(rc["reg_type"]) == {"promoter", "enhancer"}


def test_phase2_window_variant_score_and_ctx_offset():
    from nullcal.nullcal import window_variant_score

    s = SEQS["HBB"]
    # 1. Single-SNP window scoring matches additive identity and produces no NaNs
    scorer = CompositionMockScorer(gc_weight=1.0, noise=0.01, seed=0)
    pos = len(s) // 2
    ref = s[pos]
    alt = [b for b in "ACGT" if b != ref][0]
    out = window_variant_score(scorer, s, pos=pos, alt=alt, K=4, seed=13)
    part_sum = out["part_mono"] + out["part_di"] + out["part_tri"] + out["part_order"]
    assert np.isclose(out["strand"], part_sum, atol=1e-6)
    assert np.isfinite(out["nullcal"]) and np.isfinite(out["null_sd"])

    # 2. Target-position slicing inside padded genomic context avoids NaNs over central oligo
    flank = "ACGTACGTAC"
    ctx = flank + s + flank
    D_full = element_deltas(scorer, ctx, K=4, seed=5, positions=range(len(flank), len(flank) + 5))
    D_slice = D_full[len(flank): len(flank) + 5]
    assert D_slice.shape == (5, 1 + 3 * 4, 2, 3)
    assert not np.isnan(D_slice).any()
    assert np.isnan(D_full[:len(flank)]).all()

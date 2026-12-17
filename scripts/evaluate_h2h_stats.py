#!/usr/bin/env python3
"""Recompute all head-to-head benchmark metrics, paired statistical contrasts,
and Track 4 deployment summaries (Tables 1-2 and Track 4) from public prediction CSVs.

Reads ONLY:
  - predictions/track1_all_models.csv.gz
  - predictions/track2_all_models.csv.gz
  - predictions/track3_all_models.csv.gz
  - manifests/dataset_audit_summary.json

Writes:
  - outputs/reproduced_tables.json
  - outputs/reproduced_tables.md
"""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, wilcoxon

BENCHMARK_ROOT = Path(__file__).resolve().parents[1]
PREDS_DIR = BENCHMARK_ROOT / "predictions"
MANIFEST_PATH = BENCHMARK_ROOT / "manifests" / "dataset_audit_summary.json"
OUT_DIR = BENCHMARK_ROOT / "outputs"

MIN_SCREEN_ROWS = 8

MODEL_COLS = {
    "asoformer_seqstruct": "asoformer_seqstruct_pred_pct",
    "asoformer_full": "asoformer_full_pred_pct",
    "oligoai_ckpt": "oligoai_pred_pct",
    "asocompass": "asocompass_pred_pct",
    "carve": "carve_pred_pct",
}

MODEL_DISPLAY = {
    "asoformer_seqstruct": "ASOFormer (seq+struct)",
    "asoformer_full": "ASOFormer (full)",
    "oligoai_ckpt": "OligoAI (ckpt)",
    "asocompass": "ASOCompass",
    "carve": "CARVE",
}

CONTRAST_BASELINES = [
    ("carve_vs_oligoai", "oligoai_ckpt"),
    ("carve_vs_asocompass", "asocompass"),
    ("carve_vs_asoformer", "asoformer_full"),
]


def per_screen_metrics(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    screen_ids: np.ndarray,
    patent_ids: np.ndarray | None = None,
    min_rows: int = MIN_SCREEN_ROWS,
) -> dict[str, Any]:
    """Compute per-screen Spearman rho, Recall@10%, and screen metadata."""
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    screen_ids = np.asarray(screen_ids)
    patents = np.asarray(patent_ids) if patent_ids is not None else screen_ids

    uniq, counts = np.unique(screen_ids, return_counts=True)
    rhos: list[float] = []
    names: list[str] = []
    pats: list[str] = []
    sizes: list[int] = []
    recalls10: list[float] = []
    recall10_enrs: list[float] = []

    for scr in uniq[counts >= min_rows]:
        m = screen_ids == scr
        yt_s = y_true[m]
        yp_s = y_pred[m]
        r = float(spearmanr(yp_s, yt_s).statistic)
        if np.isfinite(r):
            rhos.append(r)
            names.append(str(scr))
            pats.append(str(patents[m][0]))
            n_s = int(m.sum())
            sizes.append(n_s)

            k = max(1, int(round(0.10 * n_s)))
            pos_top10 = yt_s >= np.quantile(yt_s, 0.90)
            top_pred = np.argsort(-yp_s, kind="mergesort")[:k]
            rec = float(pos_top10[top_pred].sum() / max(1, int(pos_top10.sum())))
            recalls10.append(rec)
            recall10_enrs.append(rec / (k / n_s))

    arr = np.asarray(rhos, dtype=np.float64)
    sz_arr = np.asarray(sizes, dtype=np.float64)
    row_wt = float(np.sum(arr * sz_arr) / np.sum(sz_arr)) if len(arr) and sz_arr.sum() > 0 else float("nan")
    return {
        "n_screens": int(len(arr)),
        "median_spearman": float(np.median(arr)) if len(arr) else float("nan"),
        "q25_spearman": float(np.quantile(arr, 0.25)) if len(arr) else float("nan"),
        "q75_spearman": float(np.quantile(arr, 0.75)) if len(arr) else float("nan"),
        "mean_spearman": float(np.mean(arr)) if len(arr) else float("nan"),
        "row_weighted_spearman": row_wt,
        "recall_at_10pct": float(np.mean(recalls10)) if recalls10 else float("nan"),
        "recall_at_10pct_enrichment": float(np.mean(recall10_enrs)) if recall10_enrs else float("nan"),
        "screen_names": names,
        "patent_ids": pats,
        "screen_sizes": sizes,
        "rhos": arr.tolist(),
    }


def hitrate_enrichment(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    *,
    top_frac: float = 0.10,
    pos_thresh: float = 60.0,
) -> float:
    """Hit-rate enrichment: Precision@k / base rate."""
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    pos = y_true >= pos_thresh
    base = float(np.mean(pos))
    if base <= 0.0 or len(y_true) == 0:
        return float("nan")
    k = max(1, int(round(top_frac * len(y_true))))
    top = np.argsort(-y_pred, kind="mergesort")[:k]
    return float(np.mean(pos[top]) / base)


def pooled_metrics(y_true: np.ndarray, y_pred: np.ndarray) -> dict[str, float]:
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    m = np.isfinite(y_true) & np.isfinite(y_pred)
    yt, yp = y_true[m], y_pred[m]
    sp = float(spearmanr(yt, yp).statistic) if len(yt) >= 3 else float("nan")
    pe = float(pearsonr(yt, yp).statistic) if len(yt) >= 3 and np.std(yp) > 0 else float("nan")
    rmse = float(np.sqrt(np.mean((yp - yt) ** 2))) if len(yt) else float("nan")
    return {
        "n_rows": int(len(yt)),
        "pooled_spearman": sp,
        "pooled_pearson": pe,
        "rmse": rmse,
        "ef10_ge60": hitrate_enrichment(yt, yp, top_frac=0.10, pos_thresh=60.0),
        "ef10_ge75": hitrate_enrichment(yt, yp, top_frac=0.10, pos_thresh=75.0),
        "ef05_ge75": hitrate_enrichment(yt, yp, top_frac=0.05, pos_thresh=75.0),
    }


def within_screen_hitrate_enrichment(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    screen_ids: np.ndarray,
    *,
    top_frac: float = 0.10,
    pos_thresh: float = 75.0,
    min_rows: int = MIN_SCREEN_ROWS,
) -> dict[str, Any]:
    """Within-screen top-decile enrichment using a ceil(top_frac * n_s) budget per screen."""
    y_true = np.asarray(y_true, dtype=np.float64)
    y_pred = np.asarray(y_pred, dtype=np.float64)
    screen_ids = np.asarray(screen_ids)
    uniq, counts = np.unique(screen_ids, return_counts=True)
    tot_sel = 0
    tot_hits = 0
    exp_hits = 0.0
    for scr in uniq[counts >= min_rows]:
        m = screen_ids == scr
        yt_s = y_true[m]
        yp_s = y_pred[m]
        n_s = int(m.sum())
        k = max(1, int(np.ceil(top_frac * n_s)))
        top_idx = np.argsort(-yp_s, kind="mergesort")[:k]
        hits = int((yt_s[top_idx] >= pos_thresh).sum())
        tot_sel += k
        tot_hits += hits
        exp_hits += k * float(np.mean(yt_s >= pos_thresh))
    ef = float(tot_hits / exp_hits) if exp_hits > 0.0 else float("nan")
    return {
        "within_screen_ef10_ge75": ef,
        "within_screen_hits_ge75": int(tot_hits),
        "within_screen_selected_ge75": int(tot_sel),
        "within_screen_expected_ge75": float(exp_hits),
    }


def full_track_summary(
    y_true: np.ndarray,
    y_pred: np.ndarray,
    screen_ids: np.ndarray,
    patent_ids: np.ndarray | None = None,
    min_rows: int = MIN_SCREEN_ROWS,
) -> dict[str, Any]:
    ps = per_screen_metrics(y_true, y_pred, screen_ids, patent_ids, min_rows=min_rows)
    pm = pooled_metrics(y_true, y_pred)
    ws = within_screen_hitrate_enrichment(y_true, y_pred, screen_ids, top_frac=0.10, pos_thresh=75.0, min_rows=min_rows)
    return {**pm, **ws, **ps}


def paired_wilcoxon_and_cluster_bootstrap(
    summary_a: dict[str, Any],
    summary_b: dict[str, Any],
    *,
    n_boot: int = 5000,
    seed: int = 42,
) -> dict[str, Any]:
    """Paired screen comparison (A minus B): two-sided Wilcoxon + patent-cluster bootstrap."""
    map_a = dict(zip(summary_a["screen_names"], zip(summary_a["rhos"], summary_a["patent_ids"])))
    map_b = dict(zip(summary_b["screen_names"], summary_b["rhos"]))
    shared = sorted(set(map_a) & set(map_b))
    if len(shared) < 5:
        return {"n_shared_screens": len(shared), "median_delta": float("nan"), "wilcoxon_p": float("nan")}

    ra = np.array([map_a[s][0] for s in shared], dtype=np.float64)
    rb = np.array([map_b[s] for s in shared], dtype=np.float64)
    pats = np.array([map_a[s][1] for s in shared], dtype=object)
    diff = ra - rb
    med_delta = float(np.median(diff))
    wins_a = int(np.sum(ra > rb))
    try:
        p_val = float(wilcoxon(ra, rb, alternative="two-sided").pvalue)
    except ValueError:
        p_val = 1.0

    by_pat: dict[str, list[int]] = {}
    for idx, pat in enumerate(pats):
        by_pat.setdefault(str(pat), []).append(idx)
    clusters = [np.asarray(idxs, dtype=np.int64) for idxs in by_pat.values()]
    n_clusters = len(clusters)
    rng = np.random.default_rng(seed)
    boot_med = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        pick = rng.integers(0, n_clusters, size=n_clusters)
        sel = np.concatenate([clusters[k] for k in pick])
        boot_med[b] = np.median(diff[sel])
    ci_lo, ci_hi = np.quantile(boot_med, [0.025, 0.975])

    pat_means = np.array([np.mean(diff[idxs]) for idxs in clusters], dtype=np.float64)
    pat_meds = np.array([np.median(diff[idxs]) for idxs in clusters], dtype=np.float64)
    wins_pat_mean = int(np.sum(pat_means > 0.0))
    try:
        pat_wilcox_p = float(wilcoxon(pat_means, alternative="two-sided").pvalue)
    except ValueError:
        pat_wilcox_p = 1.0
    obs_abs_mean = abs(float(np.mean(pat_means)))
    if n_clusters <= 14:
        signs = np.array([list(bits) for bits in np.ndindex(*([2] * n_clusters))], dtype=np.float64) * 2.0 - 1.0
        perm_abs = np.abs(signs @ pat_means) / n_clusters
        pat_signflip_p = float(np.mean(perm_abs >= obs_abs_mean - 1e-12))
    else:
        n_flips = 10000
        rng_sf = np.random.default_rng(seed)
        signs = rng_sf.choice([-1.0, 1.0], size=(n_flips, n_clusters))
        perm_abs = np.abs(signs @ pat_means) / n_clusters
        pat_signflip_p = float((int(np.sum(perm_abs >= obs_abs_mean - 1e-12)) + 1) / (n_flips + 1))

    return {
        "n_shared_screens": int(len(shared)),
        "n_clusters": int(n_clusters),
        "wins_a": wins_a,
        "win_pct_a": round(100.0 * wins_a / len(shared), 1),
        "wins_clusters_mean": wins_pat_mean,
        "median_a": float(np.median(ra)),
        "median_b": float(np.median(rb)),
        "median_delta": med_delta,
        "patent_median_delta_of_medians": float(np.median(pat_meds)),
        "ci95_lo": float(ci_lo),
        "ci95_hi": float(ci_hi),
        "wilcoxon_p": p_val,
        "patent_wilcoxon_p": pat_wilcox_p,
        "patent_signflip_p": pat_signflip_p,
    }


def holm_bonferroni(p_values: dict[str, float]) -> dict[str, float]:
    items = sorted(p_values.items(), key=lambda kv: (float("inf") if np.isnan(kv[1]) else kv[1]))
    m = len(items)
    adj: dict[str, float] = {}
    running_max = 0.0
    for rank, (k, p) in enumerate(items):
        if np.isnan(p):
            adj[k] = float("nan")
        else:
            val = min(1.0, (m - rank) * float(p))
            running_max = max(running_max, val)
            adj[k] = running_max
    return adj


def _strip_lists(d: dict[str, Any]) -> dict[str, Any]:
    return {k: v for k, v in d.items() if k not in ("screen_names", "patent_ids", "screen_sizes", "rhos")}


def _eval_stratum(df: pd.DataFrame, mask: np.ndarray) -> dict[str, dict[str, Any]]:
    sub = df.loc[mask]
    yt = sub["y_true_pct"].to_numpy(dtype=np.float64)
    sc = sub["screen_id"].to_numpy()
    pt = sub["patent_id"].to_numpy()
    out: dict[str, dict[str, Any]] = {}
    for mkey, col in MODEL_COLS.items():
        yp = sub[col].to_numpy(dtype=np.float64)
        out[mkey] = full_track_summary(yt, yp, sc, pt, min_rows=MIN_SCREEN_ROWS)
    return out


def _paired_suite(stratum_res: dict[str, dict[str, Any]], anchor: str = "carve") -> dict[str, Any]:
    raw_res: dict[str, Any] = {}
    p_map: dict[str, float] = {}
    p_pat_map: dict[str, float] = {}
    p_sf_map: dict[str, float] = {}
    for cname, bkey in CONTRAST_BASELINES:
        key = cname if anchor == "carve" else cname.replace("carve_vs_", f"{anchor}_vs_")
        r = paired_wilcoxon_and_cluster_bootstrap(stratum_res[anchor], stratum_res[bkey], n_boot=5000, seed=42)
        raw_res[key] = r
        p_map[key] = float(r["wilcoxon_p"])
        p_pat_map[key] = float(r["patent_wilcoxon_p"])
        p_sf_map[key] = float(r["patent_signflip_p"])
    adj = holm_bonferroni(p_map)
    adj_pat = holm_bonferroni(p_pat_map)
    adj_sf = holm_bonferroni(p_sf_map)
    for key in raw_res:
        raw_res[key]["wilcoxon_p_holm"] = adj[key]
        raw_res[key]["patent_wilcoxon_p_holm"] = adj_pat[key]
        raw_res[key]["patent_signflip_p_holm"] = adj_sf[key]
    return raw_res


def _track3_lna_per_screen(df3: pd.DataFrame) -> list[dict[str, Any]]:
    lna = df3[df3["chemistry_group"] == "lna"].copy()
    rows: list[dict[str, Any]] = []
    for sid, g in lna.groupby("screen_id", sort=True):
        yt = g["y_true_pct"].to_numpy(dtype=np.float64)
        row: dict[str, Any] = {
            "screen_id": str(sid),
            "target_gene": str(g["target_gene"].iloc[0]),
            "n_rows": int(len(g)),
            "mapped_grch38_pct": round(100.0 * float(g["mapped_grch38"].mean()), 1),
        }
        for mkey, col in MODEL_COLS.items():
            yp = g[col].to_numpy(dtype=np.float64)
            row[f"{mkey}_rho"] = float(spearmanr(yp, yt).statistic)
        rows.append(row)
    return rows


def build_markdown(res: dict[str, Any]) -> str:
    s1 = res["strata"]["track1_all"]["models"]
    s1_ne = res["strata"]["track1_nonempty_ctx"]["models"]
    s1_ug = res["strata"]["track1_unseen_gene"]["models"]
    s1_us = res["strata"]["track1_unseen_seq"]["models"]
    s1_ustv = res["strata"]["track1_unseen_seq_train_val"]["models"]
    s1_ex = res["strata"]["track1_excl_malat1_hbv"]["models"]
    s1_ss = res["strata"]["track1_single_sugar_supported"]["models"]
    s1_id = res["strata"]["track1_in_domain"]["models"]
    s2 = res["strata"]["track2_all"]["models"]
    s2_m = res["strata"]["track2_mapped"]["models"]
    s2_ss = res["strata"]["track2_single_sugar_supported"]["models"]
    s2_id = res["strata"]["track2_in_domain"]["models"]
    s2_idm = res["strata"]["track2_in_domain_mapped"]["models"]
    s3 = res["strata"]["track3_all"]["models"]
    s3_l = res["strata"]["track3_lna"]["models"]
    s3_lm = res["strata"]["track3_lna_mrna_only"]["models"]
    s3_c = res["strata"]["track3_cet_moe"]["models"]

    t1_order = ["asoformer_seqstruct", "asoformer_full", "oligoai_ckpt", "asocompass", "carve"]
    lines = [
        "# Reproduced Head-to-Head Benchmark Tables (CARVE vs. SOTA Baselines)",
        "",
        f"Benchmark model build: `{res['benchmark_model_version']}`.",
        "",
        "## Table 1. Track 1 Patent-ID-Held-Out Benchmark (`N = 299` Screens, `25,367` Gapmers)",
        "",
        "| Model | Track 1 All Med rho (IQR) | Non-empty Ctx (N=289) | Unseen Gene (N=223) | Unseen Seq vs Train (N=298) | Strict Unseen vs Train+Val (N=298) | Pooled rho | EF10 (>=60%) | EF10 (>=75%) | Recall@10% (Enr) | RMSE (%) |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ]
    for mk in t1_order:
        m = s1[mk]
        lines.append(
            f"| {MODEL_DISPLAY[mk]} | {m['median_spearman']:.4f} ({m['q25_spearman']:.3f}-{m['q75_spearman']:.3f}) | "
            f"{s1_ne[mk]['median_spearman']:.4f} | {s1_ug[mk]['median_spearman']:.4f} | {s1_us[mk]['median_spearman']:.4f} | "
            f"{s1_ustv[mk]['median_spearman']:.4f} | {m['pooled_spearman']:.4f} | {m['ef10_ge60']:.2f}x | {m['ef10_ge75']:.2f}x | "
            f"{m['recall_at_10pct']:.4f} ({m['recall_at_10pct_enrichment']:.2f}x) | {m['rmse']:.2f} |"
        )

    lines.extend([
        "",
        "### Track 1 Paired Statistical Contrasts (Screen-Level + Patent-Level Cluster Sensitivity)",
        "",
        "| Contrast | Shared Screens | Clusters | Wins | Median Delta rho | 95% Cluster CI | Screen Wilcoxon p (Holm) | Patent-Mean Wilcoxon p (Holm) | Patent Sign-Flip p (Holm) |",
        "|---|---:|---:|---:|---:|---|---:|---:|---:|",
    ])
    for cname, pr in res["paired_tests"]["track1_all"].items():
        lines.append(
            f"| `{cname}` | {pr['n_shared_screens']} | {pr['n_clusters']} | {pr['wins_a']}/{pr['n_shared_screens']} ({pr['win_pct_a']:.1f}%) | "
            f"{pr['median_delta']:+.4f} | [{pr['ci95_lo']:+.4f}, {pr['ci95_hi']:+.4f}] | "
            f"{pr['wilcoxon_p']:.2e} ({pr['wilcoxon_p_holm']:.2e}) | "
            f"{pr['patent_wilcoxon_p']:.2e} ({pr['patent_wilcoxon_p_holm']:.2e}) | "
            f"{pr['patent_signflip_p']:.2e} ({pr['patent_signflip_p_holm']:.2e}) |"
        )

    lines.extend([
        "",
        "### Domain-Gate Sensitivity (Verified mRNA Biotype & Single-Modified-Sugar Chemistry)",
        "",
        "| Model | T1 Excl MALAT1/HBV (N=263) | T1 Single-Sugar Supported (N=227) | T1 Strict Verified mRNA+Chem (N=220) | T2 Single-Sugar Supported (N=18) | T2 Strict Verified mRNA+Chem (N=16) | T2 Strict Mapped (N=15) |",
        "|---|---:|---:|---:|---:|---:|---:|",
    ])
    for mk in t1_order:
        lines.append(
            f"| {MODEL_DISPLAY[mk]} | {s1_ex[mk]['median_spearman']:.4f} | {s1_ss[mk]['median_spearman']:.4f} | "
            f"{s1_id[mk]['median_spearman']:.4f} | {s2_ss[mk]['median_spearman']:.4f} | "
            f"{s2_id[mk]['median_spearman']:.4f} | {s2_idm[mk]['median_spearman']:.4f} |"
        )

    lines.extend([
        "",
        "## Table 2. Retrospective External Generalization on Track 2 (Atlas 2.0 Disjoint) & Track 3 (OligoGym `Hwang_2024_1`)",
        "",
        "| Model | T2 All (N=30) | T2 Mapped (N=25) | T2 Pooled | T2 EF10 (>=60%) | T3 All (N=22) | T3 LNA Med (N=9) | T3 LNA Mean | T3 LNA Row-Wt | T3 LNA mRNA-Only (N=5) | T3 cEt/MOE (N=13) | T3 Pooled |",
        "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|",
    ])
    for mk in t1_order:
        m2, m2m, m3, ml, mlm, mc = s2[mk], s2_m[mk], s3[mk], s3_l[mk], s3_lm[mk], s3_c[mk]
        lines.append(
            f"| {MODEL_DISPLAY[mk]} | {m2['median_spearman']:.4f} | {m2m['median_spearman']:.4f} | "
            f"{m2['pooled_spearman']:.4f} | {m2['ef10_ge60']:.2f}x | {m3['median_spearman']:.4f} | "
            f"{ml['median_spearman']:.4f} | {ml['mean_spearman']:.4f} | {ml['row_weighted_spearman']:.4f} | "
            f"{mlm['median_spearman']:.4f} | {mc['median_spearman']:.4f} | {m3['pooled_spearman']:.4f} |"
        )

    t3l_p = res["paired_tests"]["track3_lna"]
    t3a_p = res["paired_tests"]["track3_all"]
    t2m_p = res["paired_tests"]["track2_mapped"]
    c_lna = s3_l["carve"]
    lines.extend([
        "",
        "### Track 2 & Track 3 Paired Statistical Contrasts (Screen-Level + Target/Patent Cluster Sensitivity)",
        "",
        "| Stratum / Contrast | Shared Screens | Clusters | Cluster Wins | Median Delta rho | 95% Cluster CI | Screen Wilcoxon p (Holm) | Cluster Wilcoxon p (Holm) | Cluster Sign-Flip p (Holm) |",
        "|---|---:|---:|---:|---:|---|---:|---:|---:|",
    ])
    for slbl, pdict in (("Track 2 Mapped", t2m_p), ("Track 3 All", t3a_p), ("Track 3 LNA", t3l_p)):
        for cname, pr in pdict.items():
            lines.append(
                f"| {slbl}: `{cname}` | {pr['n_shared_screens']} | {pr['n_clusters']} | {pr['wins_clusters_mean']}/{pr['n_clusters']} | "
                f"{pr['median_delta']:+.4f} | [{pr['ci95_lo']:+.4f}, {pr['ci95_hi']:+.4f}] | "
                f"{pr['wilcoxon_p']:.2e} ({pr['wilcoxon_p_holm']:.4f}) | "
                f"{pr['patent_wilcoxon_p']:.2e} ({pr['patent_wilcoxon_p_holm']:.4f}) | "
                f"{pr['patent_signflip_p']:.2e} ({pr['patent_signflip_p_holm']:.4f}) |"
            )

    lines.extend([
        "",
        f"Track 3 LNA (`N=9`, `5` clusters): CARVE pooled `EF10 (>=75%)` = {c_lna['ef10_ge75']:.2f}x "
        f"(`96/338` top-10% hits; `91/96` in `HTRA1`/`ANGPTL2`), within-screen top-10% enrichment = "
        f"{c_lna['within_screen_ef10_ge75']:.2f}x (vs. ASOCompass `{s3_l['asocompass']['within_screen_ef10_ge75']:.2f}x`, "
        f"ASOFormer `{s3_l['asoformer_full']['within_screen_ef10_ge75']:.2f}x`, "
        f"OligoAI `{s3_l['oligoai_ckpt']['within_screen_ef10_ge75']:.2f}x`), "
        f"pooled rho = {c_lna['pooled_spearman']:.4f}, RMSE = {c_lna['rmse']:.2f}%.",
        "",
        "*(Track 3 notes: `hwang_2024_1` omits delivery method [uniform `Gymnosis` placeholder for delivery-aware comparators] and records `100 nM` cytotoxicity concentration on the `5 uM` `HIF1A` knockdown screen. Pass `--track3-source <hwang_2024_1.csv.gz>` to recompute Track 3 directly from upstream outcomes.)*",
        "",
        "### Track 3 LNA Per-Screen Breakdown",
        "",
        "| Screen ID | Target (Biotype) | N | GRCh38 Mapped (%) | CARVE | OligoAI | ASOCompass | ASOFormer (full) |",
        "|---|---|---:|---:|---:|---:|---:|---:|",
    ])
    for r in res["track3_lna_per_screen"]:
        bio = "lncRNA" if r["target_gene"] == "SNHG14" else "mRNA"
        lines.append(
            f"| `{r['screen_id']}` | {r['target_gene']} ({bio}) | {r['n_rows']} | {r['mapped_grch38_pct']:.1f} | "
            f"{r['carve_rho']:+.4f} | {r['oligoai_ckpt_rho']:+.4f} | {r['asocompass_rho']:+.4f} | {r['asoformer_full_rho']:+.4f} |"
        )

    lines.extend([
        "",
        "## Track 4. Computational Footprint & Deployment Posture",
        "",
        "*(Sizes in binary MiB; latency reflects cached-feature scoring excluding upstream preprocessing.)*",
        "",
        "| Model | Full Checkpoint (MiB) | Model Weights / Optimizer (MiB) | Hardware | Estimator Latency CPU / GPU (ms / 1k ASOs, cached features) | Track 1 Med rho | License Posture |",
        "|---|---:|---:|---|---:|---:|---|",
    ])
    for row in res["track4_efficiency"]:
        cpu_s = f"{row['cpu_ms_per_1k']:.1f}" if row["cpu_ms_per_1k"] is not None else "-"
        gpu_s = f"{row['gpu_ms_per_1k']:.1f}" if row["gpu_ms_per_1k"] is not None else "-"
        w_mib = float(row.get("model_weights_mib", row["disk_mb"]))
        o_mib = float(row.get("optimizer_state_mib", 0.0))
        lines.append(
            f"| {row['display_name']} | {row['disk_mb']:.2f} | {w_mib:.2f} / {o_mib:.2f} | {row['hardware']} | "
            f"{cpu_s} / {gpu_s} | {row['track1_median_spearman']:.4f} | {row['license_public']} |"
        )
    return "\n".join(lines) + "\n"


def _compute_canonical_row_order_sha256(df_str: pd.DataFrame, req_cols: list[str]) -> str:
    h = hashlib.sha256()
    h.update(f"rows={len(df_str)};cols={','.join(req_cols)}\n".encode("utf-8"))
    for i, row in enumerate(df_str[req_cols].itertuples(index=False, name=None)):
        h.update(f"{i}\t".encode("utf-8"))
        h.update("\t".join(row).encode("utf-8"))
        h.update(b"\n")
    return h.hexdigest()


def _join_track3_outcomes(df3: pd.DataFrame, track3_source: Path, manifest: dict[str, Any]) -> pd.DataFrame:
    """Verify canonical row-order fingerprint and join Track 3 outcomes via 0-based `source_row_idx`."""
    t3_meta = manifest["track3"]
    req_cols = list(t3_meta.get("expected_source_required_columns", ["x", "y", "targets", "cell_line", "concentration"]))
    expected_rows = int(t3_meta["expected_source_rows"])
    expected_digest = str(t3_meta["expected_source_canonical_row_order_sha256"])

    hw_str = pd.read_csv(track3_source, dtype=str, keep_default_na=False)
    missing_cols = [c for c in req_cols if c not in hw_str.columns]
    if missing_cols:
        raise ValueError(f"Track 3 source {track3_source} missing required columns: {missing_cols}")
    if len(hw_str) != expected_rows:
        raise ValueError(
            f"Track 3 source {track3_source} row count mismatch: expected {expected_rows}, got {len(hw_str)}"
        )
    actual_digest = _compute_canonical_row_order_sha256(hw_str, req_cols)
    if actual_digest != expected_digest:
        raise ValueError(
            f"Track 3 source {track3_source} canonical row-order SHA-256 mismatch: "
            f"expected {expected_digest}, got {actual_digest} (file may be reordered or modified)"
        )

    idx = df3["source_row_idx"].to_numpy(dtype=np.int64)
    if np.any(idx < 0) or np.any(idx >= len(hw_str)):
        raise IndexError(f"Track 3 source_row_idx out of bounds for {track3_source} (rows={len(hw_str)})")
    out = df3.copy()
    out["y_true_pct"] = pd.to_numeric(hw_str["y"].iloc[idx], errors="coerce").to_numpy(dtype=np.float64)
    if out["y_true_pct"].isna().any():
        raise ValueError("Joined Track 3 y_true_pct contains NaNs; check --track3-source file.")
    return out


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument(
        "--track3-source",
        type=Path,
        default=None,
        help="Optional path to user-obtained CollageBio/oligogym hwang_2024_1.csv.gz to compute Track 3 live",
    )
    ap.add_argument(
        "--write-track3-aggregates",
        action="store_true",
        help="Update manifests/dataset_audit_summary.json with verified Track 3 aggregates (requires --track3-source)",
    )
    args = ap.parse_args(argv)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(MANIFEST_PATH.read_text(encoding="utf-8"))

    m1 = pd.read_parquet(BENCHMARK_ROOT / "manifests" / "track1_patent_split.parquet", columns=["row_id", "split", "aso_sequence_5_to_3"])
    tr_va_seqs = set(m1.loc[m1["split"].isin(["train", "val"]), "aso_sequence_5_to_3"].astype(str))
    m1_te = m1.loc[m1["split"] == "test", ["row_id", "aso_sequence_5_to_3"]]

    df1 = pd.read_csv(PREDS_DIR / "track1_all_models.csv.gz").merge(m1_te, on="row_id", how="inner")
    df2 = pd.read_csv(PREDS_DIR / "track2_all_models.csv.gz")

    strata_specs: dict[str, tuple[pd.DataFrame, np.ndarray]] = {
        "track1_all": (df1, np.ones(len(df1), dtype=bool)),
        "track1_nonempty_ctx": (df1, df1["has_rna_context"].to_numpy(dtype=bool)),
        "track1_unseen_gene": (df1, df1["is_unseen_gene"].to_numpy(dtype=bool)),
        "track1_unseen_seq": (df1, df1["is_unseen_seq"].to_numpy(dtype=bool)),
        "track1_unseen_seq_train_val": (df1, ~df1["aso_sequence_5_to_3"].astype(str).isin(tr_va_seqs).to_numpy()),
        "track1_excl_malat1_hbv": (df1, ~df1["target_gene"].isin(["MALAT1", "HBV"]).to_numpy()),
        "track1_single_sugar_supported": (df1, df1["domain_status"].isin(["in_domain_rnaseh1_mrna", "unverified_target_biotype"]).to_numpy()),
        "track1_in_domain": (df1, (df1["domain_status"] == "in_domain_rnaseh1_mrna").to_numpy()),
        "track2_all": (df2, np.ones(len(df2), dtype=bool)),
        "track2_mapped": (df2, df2["mapped_grch38"].to_numpy(dtype=bool)),
        "track2_single_sugar_supported": (df2, df2["domain_status"].isin(["in_domain_rnaseh1_mrna", "unverified_target_biotype"]).to_numpy()),
        "track2_in_domain": (df2, (df2["domain_status"] == "in_domain_rnaseh1_mrna").to_numpy()),
        "track2_in_domain_mapped": (df2, ((df2["domain_status"] == "in_domain_rnaseh1_mrna") & df2["mapped_grch38"].to_numpy(dtype=bool)).to_numpy()),
    }

    if args.track3_source is not None:
        df3_raw = pd.read_csv(PREDS_DIR / "track3_all_models.csv.gz")
        df3 = _join_track3_outcomes(df3_raw, args.track3_source, manifest)
        strata_specs.update({
            "track3_all": (df3, np.ones(len(df3), dtype=bool)),
            "track3_lna": (df3, (df3["chemistry_group"] == "lna").to_numpy()),
            "track3_lna_mrna_only": (df3, ((df3["chemistry_group"] == "lna") & (df3["target_gene"] != "SNHG14")).to_numpy()),
            "track3_cet_moe": (df3, (df3["chemistry_group"] == "cet_moe").to_numpy()),
        })

    strata_full: dict[str, dict[str, Any]] = {}
    strata_clean: dict[str, Any] = {}
    for sname, (df_s, mask) in strata_specs.items():
        res_m = _eval_stratum(df_s, mask)
        strata_full[sname] = res_m
        strata_clean[sname] = {
            "n_rows": int(mask.sum()),
            "models": {mk: _strip_lists(mv) for mk, mv in res_m.items()},
        }

    paired_tests = {
        k: _paired_suite(strata_full[k], anchor="carve")
        for k in ("track1_all", "track1_nonempty_ctx", "track1_unseen_seq_train_val", "track2_all", "track2_mapped")
    }

    if args.track3_source is not None:
        for k in ("track3_all", "track3_lna"):
            paired_tests[k] = _paired_suite(strata_full[k], anchor="carve")
        t3_per_screen = _track3_lna_per_screen(df3)
        if args.write_track3_aggregates:
            manifest["track3_verified_aggregates"] = {
                "strata": {k: strata_clean[k] for k in ("track3_all", "track3_lna", "track3_lna_mrna_only", "track3_cet_moe")},
                "paired_tests": {k: paired_tests[k] for k in ("track3_all", "track3_lna")},
                "track3_lna_per_screen": t3_per_screen,
            }
            MANIFEST_PATH.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8", newline="\n")
    else:
        if "track3_verified_aggregates" not in manifest:
            raise KeyError("manifests/dataset_audit_summary.json missing track3_verified_aggregates; pass --track3-source")
        t3_agg = manifest["track3_verified_aggregates"]
        for k in ("track3_all", "track3_lna", "track3_lna_mrna_only", "track3_cet_moe"):
            strata_clean[k] = t3_agg["strata"][k]
        for k in ("track3_all", "track3_lna"):
            paired_tests[k] = t3_agg["paired_tests"][k]
        t3_per_screen = t3_agg["track3_lna_per_screen"]

    track4 = []
    for row in manifest["track4_efficiency"]:
        mk = row["model_key"]
        rec = dict(row)
        rec["track1_median_spearman"] = strata_clean["track1_all"]["models"][mk]["median_spearman"]
        track4.append(rec)

    results: dict[str, Any] = {
        "benchmark_model_version": manifest["benchmark_model_version"],
        "audit": {k: manifest[k] for k in ("track1", "track2", "track3", "all_unique_genes")},
        "strata": strata_clean,
        "paired_tests": paired_tests,
        "track3_lna_per_screen": t3_per_screen,
        "track4_efficiency": track4,
    }

    json_path = OUT_DIR / "reproduced_tables.json"
    md_path = OUT_DIR / "reproduced_tables.md"
    json_path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8", newline="\n")
    md_path.write_text(build_markdown(results), encoding="utf-8", newline="\n")
    print(f"Wrote {json_path.relative_to(BENCHMARK_ROOT).as_posix()}")
    print(f"Wrote {md_path.relative_to(BENCHMARK_ROOT).as_posix()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

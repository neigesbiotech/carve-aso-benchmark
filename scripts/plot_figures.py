#!/usr/bin/env python3
"""Regenerate publication Figures 1, 2, 3, 4, and IP-safe Figure 5 in the Neiges
Biotechnologies brand palette directly from public benchmark predictions and
reproduced statistics.

Reads ONLY:
  - predictions/track1_all_models.csv.gz
  - outputs/reproduced_tables.json
  - manifests/dataset_audit_summary.json

Writes 300-DPI PNG and vector SVG files to outputs/figures/:
  - fig1_benchmark_study_design.{png,svg}
  - fig2_track1_h2h_forest.{png,svg}
  - fig3_screen_scatter_and_strata.{png,svg}
  - fig4_external_tracks2_3.{png,svg}
  - fig5_pareto_footprint_and_latency.{png,svg}
"""

from __future__ import annotations

import io
import json
from pathlib import Path
from typing import Any

import matplotlib

matplotlib.use("Agg")
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyBboxPatch
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BENCHMARK_ROOT = Path(__file__).resolve().parents[1]
PREDS_DIR = BENCHMARK_ROOT / "predictions"
RESULTS_JSON = BENCHMARK_ROOT / "outputs" / "reproduced_tables.json"
MANIFEST_JSON = BENCHMARK_ROOT / "manifests" / "dataset_audit_summary.json"
OUT_DIR = BENCHMARK_ROOT / "outputs" / "figures"

# Neiges Biotechnologies brand palette
BRAND_EMERALD = "#1E6B4E"
BRAND_SOFT_FILL = "#E6F6EE"
BRAND_MINT = "#A8DFC0"
BRAND_SLATE = "#3F4B56"
BRAND_SLATE_SOFT = "#F3F5F7"
BRAND_VIOLET = "#7B72B4"
BRAND_TERRACOTTA = "#C87A56"
BRAND_GRAY = "#9CA3AF"
BRAND_GRAY_BLUE = "#94A3B8"
BRAND_SPINE = "#1C1C1C"
BRAND_GRID = "#E5E7EB"
BRAND_BLACK = "#000000"
BRAND_WHITE = "#FFFFFF"

MODEL_COLS = {
    "asoformer_full": "asoformer_full_pred_pct",
    "oligoai_ckpt": "oligoai_pred_pct",
    "asocompass": "asocompass_pred_pct",
    "carve": "carve_pred_pct",
}

MODEL_DISPLAY = {
    "asoformer_full": "ASOFormer (full)",
    "oligoai_ckpt": "OligoAI (ckpt)",
    "asocompass": "ASOCompass",
    "carve": "CARVE",
}

MODEL_PALETTE = {
    "asoformer_full": BRAND_TERRACOTTA,
    "oligoai_ckpt": BRAND_SLATE,
    "asocompass": BRAND_VIOLET,
    "carve": BRAND_EMERALD,
}

PRIMARY_ORDER = [
    "asoformer_full",
    "oligoai_ckpt",
    "asocompass",
    "carve",
]


def configure_style() -> None:
    """Apply Neiges Biotechnologies publication typography and axes defaults."""
    plt.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial"],
            "mathtext.fontset": "custom",
            "mathtext.rm": "Arial",
            "mathtext.it": "Arial:italic",
            "mathtext.bf": "Arial:bold",
            "font.size": 10.0,
            "axes.titlesize": 11.0,
            "axes.titleweight": "bold",
            "axes.titlecolor": BRAND_BLACK,
            "axes.labelsize": 10.0,
            "axes.labelcolor": BRAND_BLACK,
            "xtick.labelsize": 9.2,
            "ytick.labelsize": 9.2,
            "xtick.color": BRAND_BLACK,
            "ytick.color": BRAND_BLACK,
            "text.color": BRAND_BLACK,
            "axes.facecolor": BRAND_WHITE,
            "figure.facecolor": BRAND_WHITE,
            "savefig.facecolor": BRAND_WHITE,
            "axes.edgecolor": BRAND_SPINE,
            "axes.linewidth": 0.9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.axisbelow": True,
            "legend.frameon": True,
            "legend.facecolor": BRAND_WHITE,
            "legend.edgecolor": BRAND_SPINE,
            "svg.fonttype": "none",
            "svg.hashsalt": "carve-aso-benchmark",
        }
    )


def save_figure(fig: plt.Figure, stem: str) -> list[Path]:
    """Save a figure as deterministic 300-DPI PNG and LF-normalized vector SVG."""
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    saved: list[Path] = []
    for ext in ("png", "svg"):
        out_path = OUT_DIR / f"{stem}.{ext}"
        if ext == "svg":
            buf = io.BytesIO()
            fig.savefig(buf, format="svg", bbox_inches="tight", facecolor=BRAND_WHITE, metadata={"Date": None})
            out_path.write_bytes(buf.getvalue().replace(b"\r\n", b"\n"))
        else:
            fig.savefig(out_path, dpi=300, bbox_inches="tight", facecolor=BRAND_WHITE)
        saved.append(out_path)
    plt.close(fig)
    return saved


def _draw_box(
    ax: plt.Axes,
    x: float,
    y: float,
    w: float,
    h: float,
    *,
    facecolor: str = BRAND_WHITE,
    edgecolor: str = BRAND_SPINE,
    lw: float = 1.0,
    ls: str = "-",
    radius: float = 0.08,
    zorder: float = 2.0,
) -> FancyBboxPatch:
    patch = FancyBboxPatch(
        (x, y),
        w,
        h,
        boxstyle=f"round,pad=0.0,rounding_size={radius}",
        facecolor=facecolor,
        edgecolor=edgecolor,
        linewidth=lw,
        linestyle=ls,
        zorder=zorder,
    )
    ax.add_patch(patch)
    return patch


def make_fig1_benchmark_study_design() -> list[Path]:
    """Public Figure 1: Pure benchmark study design (larger legible text, zero arrows)."""
    fig = plt.figure(figsize=(9.2, 6.95), facecolor=BRAND_WHITE)
    ax = fig.add_axes([0.005, 0.005, 0.99, 0.99])
    ax.set_xlim(0.0, 9.2)
    ax.set_ylim(0.0, 6.95)
    ax.axis("off")

    # ---------------- PANEL A (TOP BAND) ----------------
    ax.text(0.18, 6.72, "A. Leakage-audited benchmark cohorts", fontsize=12.2, fontweight="bold", color=BRAND_BLACK, va="center")
    ax.plot([0.18, 9.02], [6.53, 6.53], color=BRAND_SPINE, linewidth=1.2, zorder=2)

    cohort_cards = [
        (
            0.18,
            BRAND_SOFT_FILL,
            BRAND_EMERALD,
            1.3,
            "Track 1: ASO Atlas 1.0",
            BRAND_EMERALD,
            [
                "178,624 human gapmers · 369 patents",
                "134,948 train · 18,309 val · 25,367 test",
                "38 disjoint test patents (N = 299 ≥ 8)",
            ],
            "Unseen Seq (N = 298)\nCanonical mRNA (N = 220)",
            BRAND_WHITE,
            BRAND_EMERALD,
        ),
        (
            3.18,
            BRAND_WHITE,
            "#94A3B8",
            1.0,
            "Track 2: ASO Atlas 2.0",
            BRAND_BLACK,
            [
                "174,459 raw (163,834 eligible human)",
                "98.20% exact-seq overlap vs. Atlas 1.0",
                "57,015 matches stripped (133 patents)",
            ],
            "1,930 disjoint (43 patents, N = 30)\n25 mapped screens · 18 clusters",
            BRAND_SLATE_SOFT,
            "#94A3B8",
        ),
        (
            6.18,
            BRAND_WHITE,
            "#94A3B8",
            1.0,
            "Track 3: OligoGym External",
            BRAND_BLACK,
            [
                "32,602 raw · 27,556 Atlas 1.0 removed",
                "Non-human rows & controls excluded",
                "4,026 human gapmers (1,033 unique)",
            ],
            "N = 22 screens (8 clusters)\n9 LNA (5 clusters) · 13 cEt/MOE",
            BRAND_SLATE_SOFT,
            "#94A3B8",
        ),
    ]

    for cx, fc, ec, lw, title_txt, title_col, body_lines, pill_txt, pill_fc, pill_ec in cohort_cards:
        _draw_box(ax, cx, 4.76, 2.84, 1.66, facecolor=fc, edgecolor=ec, lw=lw, radius=0.05, zorder=2)
        ax.text(cx + 0.13, 6.24, title_txt, fontsize=10.0, fontweight="bold", color=title_col, va="center", zorder=3)
        ax.plot([cx + 0.13, cx + 2.71], [6.07, 6.07], color="#CBD5DC" if fc == BRAND_WHITE else BRAND_MINT, lw=0.85, zorder=2)
        for idx_l, ln_txt in enumerate(body_lines):
            ax.text(cx + 0.13, 5.87 - idx_l * 0.22, ln_txt, fontsize=9.0, color=BRAND_SPINE, va="center", zorder=3)
        _draw_box(ax, cx + 0.12, 4.84, 2.60, 0.42, facecolor=pill_fc, edgecolor=pill_ec, lw=0.85, radius=0.03, zorder=3)
        ax.text(
            cx + 1.42,
            5.05,
            pill_txt,
            fontsize=8.6,
            fontweight="bold",
            color=BRAND_BLACK if fc == BRAND_WHITE else BRAND_EMERALD,
            ha="center",
            va="center",
            linespacing=1.22,
            zorder=4,
        )

    # ---------------- PANEL B (MIDDLE BAND) ----------------
    ax.text(0.18, 4.38, "B. Evaluated models (fit strictly on Track 1 train/val)", fontsize=12.2, fontweight="bold", color=BRAND_BLACK, va="center")
    ax.plot([0.18, 9.02], [4.19, 4.19], color=BRAND_SPINE, linewidth=1.2, zorder=2)

    model_rows = [
        (
            3.63,
            BRAND_SOFT_FILL,
            BRAND_EMERALD,
            1.35,
            "CARVE",
            BRAND_EMERALD,
            "Proprietary RNase H1 ASO selection model",
            "125.40 MiB serialized weights · CPU-native (8.44 s / 1k cached ASOs)",
        ),
        (
            3.11,
            BRAND_WHITE,
            "#94A3B8",
            0.95,
            "OligoAI (ckpt)",
            BRAND_BLACK,
            "651.4M params (RiNALMo-giga RNA language model)",
            "2,485.0 MiB weights (2,938.2 MiB full ckpt) · GPU (13.50 s / 1k cached ASOs)",
        ),
        (
            2.59,
            BRAND_WHITE,
            "#94A3B8",
            0.95,
            "ASOCompass",
            BRAND_BLACK,
            "653.8M params (RiNALMo-giga + Uni-Mol2 1.1B)",
            "2,494.1 MiB weights (3,118.2 MiB full ckpt) · GPU (12.92 s / 1k cached ASOs)",
        ),
        (
            2.07,
            BRAND_WHITE,
            "#94A3B8",
            0.95,
            "ASOFormer",
            BRAND_BLACK,
            "754.6K params (4-stream Transformer; full & seq+struct)",
            "2.94 MiB ckpt · GPU (76.1 ms / 1k) · CPU (370.4 ms / 1k cached ASOs)",
        ),
    ]

    for ry, fc, ec, lw, name_s, name_col, desc_s, spec_s in model_rows:
        _draw_box(ax, 0.18, ry, 8.84, 0.45, facecolor=fc, edgecolor=ec, lw=lw, radius=0.04, zorder=2)
        ax.text(0.34, ry + 0.225, name_s, fontsize=10.4, fontweight="bold", color=name_col, va="center", zorder=3)
        ax.text(2.04, ry + 0.31, desc_s, fontsize=9.6, fontweight="bold", color=BRAND_BLACK, va="center", zorder=3)
        ax.text(2.04, ry + 0.12, spec_s, fontsize=9.1, color=BRAND_SLATE, va="center", zorder=3)

    # ---------------- PANEL C (BOTTOM BAND — 2x2 GRID, ZERO ARROWS) ----------------
    ax.text(0.18, 1.72, "C. Statistical evaluation & profiling protocol", fontsize=12.2, fontweight="bold", color=BRAND_BLACK, va="center")
    ax.plot([0.18, 9.02], [1.53, 1.53], color=BRAND_SPINE, linewidth=1.2, zorder=2)

    cards_c = [
        (0.18, 0.78, "1", "Within-screen ranking", "Per-screen Spearman ρ (n ≥ 8), Recall@10%,", "and EF10 at ≥ 60% / ≥ 75% knockdown"),
        (4.68, 0.78, "2", "Screen-level inference", "Two-sided paired Wilcoxon, 3-contrast Holm", "correction, and 5,000-rep bootstrap 95% CIs"),
        (0.18, 0.06, "3", "Cluster-level robustness", "Cluster Wilcoxon & 10,000-resample sign-flip", "(38, 18, 8, and 5 patent/target clusters)"),
        (4.68, 0.06, "4", "Operational profiling (Track 4)", "Serialized footprint (MiB) & cached-feature", "latency (28-core CPU & RTX 5060 Ti GPU)"),
    ]

    for cx, cy, num_s, ctitle, cline1, cline2 in cards_c:
        _draw_box(ax, cx, cy, 4.34, 0.64, facecolor=BRAND_WHITE, edgecolor="#CBD5DC", lw=0.9, radius=0.04, zorder=2)
        circ = Circle((cx + 0.28, cy + 0.32), radius=0.145, facecolor=BRAND_WHITE, edgecolor=BRAND_EMERALD, linewidth=1.15, zorder=4)
        ax.add_patch(circ)
        ax.text(cx + 0.28, cy + 0.32, num_s, fontsize=9.2, fontweight="bold", color=BRAND_EMERALD, ha="center", va="center", zorder=5)
        ax.text(cx + 0.54, cy + 0.49, ctitle, fontsize=9.8, fontweight="bold", color=BRAND_BLACK, va="center", zorder=3)
        ax.text(cx + 0.54, cy + 0.29, cline1, fontsize=9.0, color=BRAND_SLATE, va="center", zorder=3)
        ax.text(cx + 0.54, cy + 0.13, cline2, fontsize=9.0, color=BRAND_SLATE, va="center", zorder=3)

    return save_figure(fig, "fig1_benchmark_study_design")


def compute_track1_per_screen_rhos(min_rows: int = 8) -> dict[str, dict[str, float]]:
    """Compute per-screen Spearman rho for Track 1 test screens (N=299, >= 8 ASOs)."""
    df1 = pd.read_csv(PREDS_DIR / "track1_all_models.csv.gz")
    y_true = df1["y_true_pct"].to_numpy(dtype=np.float64)
    screens = df1["screen_id"].to_numpy()
    uniq, counts = np.unique(screens, return_counts=True)
    valid_screens = uniq[counts >= min_rows]
    screen_masks = {str(s): (screens == s) for s in valid_screens}

    out: dict[str, dict[str, float]] = {}
    for mk in PRIMARY_ORDER:
        y_pred = df1[MODEL_COLS[mk]].to_numpy(dtype=np.float64)
        rhos: dict[str, float] = {}
        for scr, m in screen_masks.items():
            r = float(spearmanr(y_pred[m], y_true[m]).statistic)
            if np.isfinite(r):
                rhos[scr] = r
        out[mk] = rhos
    return out


def _fmt_sci(p_val: float) -> str:
    """Format p-value in clean Arial mathtext scientific notation."""
    exp = int(np.floor(np.log10(p_val)))
    mant = p_val / (10.0 ** exp)
    return rf"{mant:.1f}×10$^{{{exp}}}$"


def make_fig2_track1_h2h(res: dict[str, Any], t1_rhos: dict[str, dict[str, float]]) -> list[Path]:
    """Figure 2: Track 1 within-screen boxplot + paired forest plot (13.2 x 4.6 in)."""
    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(13.2, 4.6),
        gridspec_kw={"width_ratios": [1.05, 1.10], "wspace": 0.42},
    )

    data = [list(t1_rhos[mk].values()) for mk in PRIMARY_ORDER]
    bp = ax1.boxplot(
        data,
        vert=False,
        patch_artist=True,
        showfliers=False,
        widths=0.48,
        medianprops={"color": BRAND_BLACK, "linewidth": 2.0},
        boxprops={"edgecolor": BRAND_SPINE, "linewidth": 1.0},
        whiskerprops={"color": BRAND_SPINE, "linewidth": 1.0},
        capprops={"color": BRAND_SPINE, "linewidth": 1.0},
    )
    for patch, mk in zip(bp["boxes"], PRIMARY_ORDER):
        patch.set_facecolor(MODEL_PALETTE[mk])
        patch.set_alpha(0.84)

    ax1.grid(axis="x", color=BRAND_GRID, linewidth=0.7, zorder=0)
    ax1.axvline(0.0, color=BRAND_GRAY, linestyle="--", linewidth=1.1, zorder=1)
    ax1.set_yticks(range(1, len(PRIMARY_ORDER) + 1))
    ax1.set_yticklabels([MODEL_DISPLAY[mk] for mk in PRIMARY_ORDER], fontsize=9.5, color=BRAND_BLACK)
    ax1.set_xlim(-0.10, 0.90)
    ax1.set_ylim(0.45, 4.65)
    ax1.set_xlabel("Per-screen Spearman ρ (Track 1 test, N = 299 screens ≥ 8 ASOs)", fontsize=9.8)
    ax1.set_title("A. Within-screen ranking distribution", loc="left", pad=10)

    t1_json = res["strata"]["track1_all"]["models"]
    for idx, mk in enumerate(PRIMARY_ORDER, start=1):
        med = float(t1_json[mk]["median_spearman"])
        ax1.text(
            med,
            idx + 0.30,
            f"{med:.3f}",
            ha="center",
            va="bottom",
            fontsize=9.0,
            fontweight="bold",
            color=BRAND_BLACK,
        )

    paired = res["paired_tests"]["track1_all"]
    p_rows = [
        ("CARVE − ASOFormer (full)", "carve_vs_asoformer"),
        ("CARVE − ASOCompass", "carve_vs_asocompass"),
        ("CARVE − OligoAI (ckpt)", "carve_vs_oligoai"),
    ]
    ax2.grid(axis="x", color=BRAND_GRID, linewidth=0.7, zorder=0)
    ax2.axvline(0.0, color=BRAND_GRAY, linestyle="--", linewidth=1.1, zorder=1)

    y_pos = np.arange(len(p_rows))
    for yi, (_, pk) in enumerate(p_rows):
        pr = paired[pk]
        d = float(pr["median_delta"])
        lo = float(pr["ci95_lo"])
        hi = float(pr["ci95_hi"])
        p_adj = float(pr["wilcoxon_p_holm"])
        ax2.errorbar(
            d,
            yi,
            xerr=[[d - lo], [hi - d]],
            fmt="o",
            color=BRAND_EMERALD,
            ecolor=BRAND_EMERALD,
            capsize=4.5,
            capthick=1.6,
            markersize=7.2,
            linewidth=2.0,
            zorder=4,
        )
        ann = rf"{d:+.3f} ($p_{{\mathrm{{adj}}}}$ = {_fmt_sci(p_adj)})"
        ax2.text(
            0.465,
            yi,
            ann,
            va="center",
            ha="right",
            fontsize=8.9,
            color=BRAND_BLACK,
            fontweight="bold",
        )

    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([r[0] for r in p_rows], fontsize=9.5, color=BRAND_BLACK)
    ax2.set_ylim(-0.55, 2.55)
    ax2.set_xlim(-0.025, 0.475)
    ax2.set_xlabel("Paired median Δρ (95% patent-cluster bootstrap CI)", fontsize=9.8)
    ax2.set_title("B. Paired screen-level advantage (Wilcoxon + Holm)", loc="left", pad=10)

    return save_figure(fig, "fig2_track1_h2h_forest")


def make_fig3_scatter_and_strata(res: dict[str, Any], t1_rhos: dict[str, dict[str, float]]) -> list[Path]:
    """Figure 3: Paired screen scatter + Track 1 generalization strata (13.0 x 5.0 in)."""
    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(13.0, 5.0),
        gridspec_kw={"width_ratios": [0.92, 1.26], "wspace": 0.24},
    )

    m_c = t1_rhos["carve"]
    m_oa = t1_rhos["oligoai_ckpt"]
    m_ac = t1_rhos["asocompass"]
    m_af = t1_rhos["asoformer_full"]
    shared = sorted(set(m_c) & set(m_oa))

    xs = np.array([m_oa[s] for s in shared], dtype=np.float64)
    ys = np.array([m_c[s] for s in shared], dtype=np.float64)
    wins_oa = int((ys > xs).sum())
    wins_ac = int(sum(1 for s in shared if m_c[s] > m_ac[s]))
    wins_af = int(sum(1 for s in shared if m_c[s] > m_af[s]))

    mask_win = ys > xs
    lims = [-0.30, 0.88]
    ax1.grid(True, color=BRAND_GRID, linewidth=0.7, zorder=0)
    ax1.plot(lims, lims, linestyle="--", color=BRAND_SPINE, linewidth=1.1, zorder=2)
    ax1.scatter(xs[~mask_win], ys[~mask_win], s=22, alpha=0.75, color=BRAND_GRAY_BLUE, edgecolors="none", zorder=3, label="y ≤ x")
    ax1.scatter(xs[mask_win], ys[mask_win], s=24, alpha=0.78, color=BRAND_EMERALD, edgecolors="none", zorder=4, label="y > x")

    ax1.set_xlim(lims)
    ax1.set_ylim(lims)
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlabel("OligoAI (ckpt) per-screen Spearman ρ", fontsize=9.8)
    ax1.set_ylabel("CARVE per-screen Spearman ρ", fontsize=9.8)
    ax1.set_title("A. Per-screen comparison on Track 1 test (N = 299)", loc="left", pad=10)

    n_tot = len(shared)
    summary_text = (
        f"CARVE wins:\n"
        f"{wins_oa}/{n_tot} ({100.0 * wins_oa / n_tot:.1f}%) vs OligoAI\n"
        f"{wins_ac}/{n_tot} ({100.0 * wins_ac / n_tot:.1f}%) vs ASOCompass\n"
        f"{wins_af}/{n_tot} ({100.0 * wins_af / n_tot:.1f}%) vs ASOFormer"
    )
    ax1.text(
        0.035,
        0.965,
        summary_text,
        transform=ax1.transAxes,
        ha="left",
        va="top",
        fontsize=8.2,
        color=BRAND_BLACK,
        linespacing=1.32,
        bbox=dict(boxstyle="round,pad=0.38", facecolor=BRAND_WHITE, edgecolor=BRAND_SPINE, linewidth=0.85, alpha=0.96),
        zorder=5,
    )

    strata_keys = ["track1_all", "track1_nonempty_ctx", "track1_unseen_gene", "track1_unseen_seq_train_val"]
    strata_lbls = [
        "All Screens\n(N = 299)",
        "Non-empty Context\n(N = 289)",
        "Unseen Genes\n(N = 223)",
        "Unseen Sequences\n(Train+Val, N = 298)",
    ]
    xb = np.arange(len(strata_keys))
    bw = 0.19
    ax2.grid(axis="y", color=BRAND_GRID, linewidth=0.7, zorder=0)
    for mi, mk in enumerate(PRIMARY_ORDER):
        vals = [float(res["strata"][sk]["models"][mk]["median_spearman"]) for sk in strata_keys]
        bars = ax2.bar(
            xb + (mi - 1.5) * bw,
            vals,
            width=bw,
            color=MODEL_PALETTE[mk],
            edgecolor=BRAND_SPINE,
            linewidth=0.5,
            label=MODEL_DISPLAY[mk],
            zorder=3,
        )
        for bar, val in zip(bars, vals):
            ax2.text(
                bar.get_x() + bar.get_width() / 2,
                val + 0.008,
                f"{val:.3f}",
                ha="center",
                va="bottom",
                fontsize=6.8,
                fontweight="bold" if mk == "carve" else "normal",
                color=BRAND_BLACK,
            )

    ax2.set_xticks(xb)
    ax2.set_xticklabels(strata_lbls, fontsize=9.0)
    ax2.set_ylim(0.0, 0.63)
    ax2.set_ylabel("Median per-screen Spearman ρ", fontsize=9.8)
    ax2.set_title("B. Generalization across Track 1 strata", loc="left", pad=10)

    handles, labels = ax2.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=4,
        frameon=False,
        fontsize=9.4,
    )
    fig.subplots_adjust(top=0.84, bottom=0.14, left=0.07, right=0.98)
    return save_figure(fig, "fig3_screen_scatter_and_strata")


def make_fig4_external_tracks(res: dict[str, Any]) -> list[Path]:
    """Figure 4: External generalization on Track 2 & Track 3 (13.2 x 5.0 in)."""
    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(13.2, 5.0),
        gridspec_kw={"width_ratios": [0.88, 1.18], "wspace": 0.24},
    )

    bw = 0.19
    t2_keys = ["track2_all", "track2_mapped"]
    t2_lbls = ["All Screens\n(N = 30)", "GRCh38-mapped\n(N = 25)"]
    xb2 = np.arange(len(t2_keys))
    ax1.grid(axis="y", color=BRAND_GRID, linewidth=0.7, zorder=0)
    for mi, mk in enumerate(PRIMARY_ORDER):
        vals = [float(res["strata"][sk]["models"][mk]["median_spearman"]) for sk in t2_keys]
        bars = ax1.bar(
            xb2 + (mi - 1.5) * bw,
            vals,
            width=bw,
            color=MODEL_PALETTE[mk],
            edgecolor=BRAND_SPINE,
            linewidth=0.5,
            label=MODEL_DISPLAY[mk],
            zorder=3,
        )
        for bar, val in zip(bars, vals):
            ax1.text(
                bar.get_x() + bar.get_width() / 2,
                val + 0.008,
                f"{val:.3f}",
                ha="center",
                va="bottom",
                fontsize=7.8,
                fontweight="bold" if mk == "carve" else "normal",
                color=BRAND_BLACK,
            )

    ax1.set_xticks(xb2)
    ax1.set_xticklabels(t2_lbls, fontsize=9.2)
    ax1.set_ylim(0.0, 0.54)
    ax1.set_ylabel("Median per-screen Spearman ρ", fontsize=9.8)
    ax1.set_title("A. Track 2: Disjoint ASO Atlas 2.0 (Retrospective)", loc="left", pad=10)

    t3_keys = ["track3_all", "track3_lna", "track3_cet_moe"]
    t3_lbls = ["All Screens\n(N = 22)", "LNA Out-of-Chem\n(N = 9)", "cEt/MOE\n(N = 13)"]
    xb3 = np.arange(len(t3_keys))

    ax2.axvspan(1 - 0.44, 1 + 0.44, facecolor=BRAND_SOFT_FILL, edgecolor=BRAND_MINT, linewidth=0.9, zorder=0.5)
    ax2.grid(axis="y", color=BRAND_GRID, linewidth=0.7, zorder=0)
    ax2.text(
        1.0,
        0.575,
        "Exploratory zero-shot LNA",
        ha="center",
        va="center",
        fontsize=8.3,
        fontweight="bold",
        color=BRAND_EMERALD,
        zorder=4,
    )

    for mi, mk in enumerate(PRIMARY_ORDER):
        vals = [float(res["strata"][sk]["models"][mk]["median_spearman"]) for sk in t3_keys]
        bars = ax2.bar(
            xb3 + (mi - 1.5) * bw,
            vals,
            width=bw,
            color=MODEL_PALETTE[mk],
            edgecolor=BRAND_SPINE,
            linewidth=0.5,
            zorder=3,
        )
        for bar, val in zip(bars, vals):
            ax2.text(
                bar.get_x() + bar.get_width() / 2,
                val + 0.008,
                f"{val:.3f}",
                ha="center",
                va="bottom",
                fontsize=7.6,
                fontweight="bold" if mk == "carve" else "normal",
                color=BRAND_BLACK,
            )

    ax2.set_xticks(xb3)
    ax2.set_xticklabels(t3_lbls, fontsize=9.2)
    ax2.set_ylim(0.0, 0.62)
    ax2.set_ylabel("Median per-screen Spearman ρ", fontsize=9.8)
    ax2.set_title("B. Track 3: OligoGym Hwang_2024_1 (unseen LNA)", loc="left", pad=10)

    handles, labels = ax1.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="upper center",
        bbox_to_anchor=(0.5, 1.02),
        ncol=4,
        frameon=False,
        fontsize=9.4,
    )
    fig.subplots_adjust(top=0.84, bottom=0.14, left=0.06, right=0.98)
    return save_figure(fig, "fig4_external_tracks2_3")


def make_fig5_pareto_footprint_and_latency(res: dict[str, Any]) -> list[Path]:
    """IP-safe Figure 5: Pareto accuracy vs serialized disk footprint (MB) and latency."""
    fig, (ax1, ax2) = plt.subplots(
        1,
        2,
        figsize=(13.0, 4.8),
        gridspec_kw={"wspace": 0.24},
    )

    rows = {r["model_key"]: r for r in res["track4_efficiency"]}
    pareto_keys = ["asoformer_full", "carve"]

    ax1.grid(True, which="major", color=BRAND_GRID, linewidth=0.7, zorder=0)
    ax2.grid(True, which="major", color=BRAND_GRID, linewidth=0.7, zorder=0)

    ax1.plot(
        [rows[k]["disk_mb"] for k in pareto_keys],
        [rows[k]["track1_median_spearman"] for k in pareto_keys],
        linestyle="--",
        color=BRAND_EMERALD,
        linewidth=1.5,
        zorder=2,
    )
    ax2.plot(
        [rows[k]["best_device_ms_per_1k"] for k in pareto_keys],
        [rows[k]["track1_median_spearman"] for k in pareto_keys],
        linestyle="--",
        color=BRAND_EMERALD,
        linewidth=1.5,
        zorder=2,
    )

    offsets_disk = {
        "asoformer_full": (10, -4, "left"),
        "oligoai_ckpt": (-10, 12, "right"),
        "asocompass": (-10, -14, "right"),
        "carve": (11, 2, "left"),
    }
    offsets_lat = {
        "asoformer_full": (10, -4, "left"),
        "oligoai_ckpt": (0, 14, "center"),
        "asocompass": (0, -16, "center"),
        "carve": (-11, 2, "right"),
    }

    for mk in PRIMARY_ORDER:
        row = rows[mk]
        y_rho = float(row["track1_median_spearman"])
        col = MODEL_PALETTE[mk]
        marker = "o" if row["hardware"] == "CPU" else "^"
        msize = 110 if mk == "carve" else 92

        x_d = float(row["disk_mb"])
        dx_d, dy_d, ha_d = offsets_disk[mk]
        ax1.scatter(x_d, y_rho, s=msize, color=col, marker=marker, edgecolors=BRAND_SPINE, linewidths=0.75, zorder=4)
        lbl_a = (
            f"{row['display_name']} ({y_rho:.3f})\n{x_d:.1f} MiB"
            if mk == "carve"
            else f"{row['display_name']} ({y_rho:.3f})"
        )
        ax1.annotate(
            lbl_a,
            (x_d, y_rho),
            textcoords="offset points",
            xytext=(dx_d, dy_d),
            ha=ha_d,
            va="center",
            fontsize=8.5,
            fontweight="bold" if mk == "carve" else "normal",
            color=BRAND_BLACK,
        )

        x_l = float(row["best_device_ms_per_1k"])
        dx_l, dy_l, ha_l = offsets_lat[mk]
        ax2.scatter(x_l, y_rho, s=msize, color=col, marker=marker, edgecolors=BRAND_SPINE, linewidths=0.75, zorder=4)
        lbl_b = (
            f"{row['display_name']} ({y_rho:.3f})\n8.44 s CPU"
            if mk == "carve"
            else f"{row['display_name']} ({y_rho:.3f})"
        )
        ax2.annotate(
            lbl_b,
            (x_l, y_rho),
            textcoords="offset points",
            xytext=(dx_l, dy_l),
            ha=ha_l,
            va="center",
            fontsize=8.5,
            fontweight="bold" if mk == "carve" else "normal",
            color=BRAND_BLACK,
        )

    ax1.text(
        0.52,
        0.09,
        "CARVE: 19.8–19.9× smaller weights\n(23.4–24.9× smaller full ckpt)",
        transform=ax1.transAxes,
        fontsize=8.0,
        color=BRAND_EMERALD,
        fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.35", facecolor=BRAND_SOFT_FILL, edgecolor=BRAND_EMERALD, linewidth=0.8),
    )

    ax1.set_xscale("log")
    ax1.set_xlim(1.2, 1.5e4)
    ax1.set_ylim(0.28, 0.58)
    ax1.set_xlabel("Serialized checkpoint footprint (MiB, log scale)", fontsize=9.8)
    ax1.set_ylabel("Track 1 median per-screen Spearman ρ", fontsize=9.8)
    ax1.set_title("A. Accuracy vs. checkpoint footprint", loc="left", pad=10)

    ax2.set_xscale("log")
    ax2.set_xlim(40.0, 5.0e4)
    ax2.set_ylim(0.28, 0.58)
    ax2.set_xlabel("Estimator latency (ms / 1,000 ASOs, cached features)", fontsize=9.8)
    ax2.set_ylabel("Track 1 median per-screen Spearman ρ", fontsize=9.8)
    ax2.set_title("B. Accuracy vs. cached-feature latency", loc="left", pad=10)

    legend_handles = [
        Line2D([0], [0], marker="o", color="none", markerfacecolor="#E5E7EB", markeredgecolor=BRAND_SPINE, markersize=7.5, label="CPU"),
        Line2D([0], [0], marker="^", color="none", markerfacecolor="#E5E7EB", markeredgecolor=BRAND_SPINE, markersize=7.5, label="GPU"),
        Line2D([0], [0], linestyle="--", color=BRAND_EMERALD, linewidth=1.5, label="Pareto frontier"),
    ]
    ax1.legend(handles=legend_handles, loc="upper left", fontsize=8.4, frameon=True, framealpha=0.96)
    ax2.legend(handles=legend_handles, loc="upper left", fontsize=8.4, frameon=True, framealpha=0.96)

    fig.subplots_adjust(top=0.88, bottom=0.14, left=0.06, right=0.98)
    return save_figure(fig, "fig5_pareto_footprint_and_latency")


def main() -> int:
    configure_style()
    if not RESULTS_JSON.exists():
        raise FileNotFoundError(f"Missing {RESULTS_JSON}; run scripts/evaluate_h2h_stats.py first.")
    res = json.loads(RESULTS_JSON.read_text(encoding="utf-8"))
    _ = json.loads(MANIFEST_JSON.read_text(encoding="utf-8"))
    t1_rhos = compute_track1_per_screen_rhos(min_rows=8)

    all_saved: list[Path] = []
    all_saved.extend(make_fig1_benchmark_study_design())
    all_saved.extend(make_fig2_track1_h2h(res, t1_rhos))
    all_saved.extend(make_fig3_scatter_and_strata(res, t1_rhos))
    all_saved.extend(make_fig4_external_tracks(res))
    all_saved.extend(make_fig5_pareto_footprint_and_latency(res))

    for p in all_saved:
        print(f"Generated: {p.relative_to(BENCHMARK_ROOT).as_posix()}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

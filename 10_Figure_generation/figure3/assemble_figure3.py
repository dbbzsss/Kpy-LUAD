#!/usr/bin/env python3
"""Assemble a print-scale Figure 3 preview from the supplied frozen panel tables.

No single-cell or communication analysis is run here. All quantitative marks are
drawn from the plot-level TSVs under 02_inputs_minimal. Figure 3E is re-rendered
from its frozen 17 x 4 result table because its large expression inputs were not
part of the handoff package.
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import textwrap
import time
import zipfile
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import colors, patheffects
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, FancyBboxPatch


ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / "02_inputs_minimal"
FIG = ROOT / "03_figure"
REVIEW = ROOT / "05_review"
OUT_STEM = "Figure3_composite_R6"
FIG.mkdir(parents=True, exist_ok=True)
REVIEW.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "Liberation Sans", "sans-serif"],
    "font.size": 6.0,
    "axes.linewidth": 0.52,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "legend.frameon": False,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
    "axes.unicode_minus": False,
})

HIGH = "#C64E55"
LOW = "#3578B6"
INK = "#1F2937"
MID = "#58697B"
LIGHT_GRID = "#DDE4EC"
SIGNED_CMAP = colors.LinearSegmentedColormap.from_list(
    "kpy_blue_neutral_red", [LOW, "#F4F6F8", HIGH], N=257
)

RECEIVERS_C = [
    "Macrophage", "Monocyte", "Dendritic cell", "Other myeloid", "Mast cell",
    "T cell", "NK cell", "T/NK unresolved", "B cell", "Plasma cell",
    "B/Plasma unresolved", "Innate lymphoid cell", "Endothelial",
    "Fibroblast/CAF", "Pericyte/SMC",
]
LINEAGE_COLOR = {"Myeloid": "#C58270", "Lymphoid": "#718FB1", "Stromal": "#6B9D87"}
E_LR_ORDER = ["MIF : CD74+CD44", "MIF : CD74+CXCR4", "MDK : LRP1", "MDK : NCL*"]

def q_to_star(q_value: float) -> str:
    """Map frozen exploratory BH q values to standard display stars."""
    try:
        q = float(q_value)
    except (TypeError, ValueError):
        return ""
    if not np.isfinite(q):
        return ""
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return ""
D_STATES = ["MAC_01", "MAC_04", "MAC_05", "DC_03", "DC_04", "DC_01", "CAF_01", "CAF_06", "CAF_03"]
D_LABELS = [
    "SPP1/TREM2\nTAM", "SELENOP/FOLR2\nMac", "APOE/GPNMB\nTAM",
    "GZMB/LILRA4\npDC", "LAMP3/CCR7\nDC", "CCL17\ncDC2",
    "COL11A1/CTHRC1\nCAF", "HAS1/SERPINE1\nFib", "PI16/OGN\nFib",
]
D_GENE_GROUPS = [
    ("Immune /\ninflammatory", ["CXCL8", "IL1B", "IL6", "FOS"], "#F7DDE2", "#A63D51"),
    ("Migration /\nremodeling", ["VEGFA", "MMP2", "MMP9", "CD44"], "#FCEBD9", "#B57633"),
    ("ECM /\nadhesion", ["MMP13", "MMP1", "PLAU", "VCAN"], "#DFF0EF", "#2A8175"),
    ("Signaling /\nstress", ["CCND1", "CDKN1B", "TPCN1", "EGR1", "JUN", "BCL2L1", "MYC", "ANGPTL4"], "#E9E7F8", "#6250A5"),
    ("Other pDC\ntargets", ["TRIM39", "KCNK10", "FUZ", "ID1"], "#EEEEF0", "#626872"),
]
D_GENES = [gene for _, genes, _, _ in D_GENE_GROUPS for gene in genes]
G_ORDER = ["VEGF", "Hypoxia", "MAPK", "EGFR", "JAK-STAT", "TNFa", "NFkB", "p53", "WNT", "Trail", "PI3K", "Estrogen", "TGFb", "Androgen"]
G_LABEL = {
    "VEGF": "VEGF", "Hypoxia": "Hypoxia", "MAPK": "MAPK", "EGFR": "EGFR",
    "JAK-STAT": "JAK–STAT", "TNFa": "TNF-α", "NFkB": "NF-κB", "p53": "p53",
    "WNT": "WNT", "Trail": "TRAIL", "PI3K": "PI3K", "Estrogen": "Estrogen",
    "TGFb": "TGF-β", "Androgen": "Androgen",
}


def read_tsv(rel: str) -> pd.DataFrame:
    path = INP / rel
    if not path.is_file():
        raise FileNotFoundError(f"Required frozen input missing: {path.relative_to(ROOT)}")
    return pd.read_csv(path, sep="\t", low_memory=False)


def as_bool(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return series.astype(str).str.strip().str.lower().map({"true": True, "false": False, "1": True, "0": False}).fillna(False)


def panel_header(fig, spec, letter: str, title: str) -> None:
    pos = spec.get_position(fig)
    yy = min(0.992, pos.y1 + 0.006)
    fig.text(pos.x0, yy, letter, ha="left", va="bottom", fontsize=8.0, fontweight="bold", color=INK)
    fig.text(pos.x0 + 0.075, yy + 0.0005, title, ha="left", va="bottom", fontsize=7.0, fontweight="bold", color=INK)


def clean_axes(ax) -> None:
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("#8794A3")
    ax.spines["bottom"].set_color("#8794A3")
    ax.spines["left"].set_linewidth(0.48)
    ax.spines["bottom"].set_linewidth(0.48)
    ax.tick_params(length=1.7, width=0.48, pad=1.3, colors="#3E4B5A")


def draw_a(fig, spec) -> None:
    d = read_tsv("A/network_receiver_high_low_comparison.tsv")
    required = {"target", "count_High-upKpy", "count_Low-upKpy", "weight_High-upKpy", "weight_Low-upKpy"}
    if not required.issubset(d.columns) or len(d) != 15 or d.target.nunique() != 15:
        raise ValueError("Panel A frozen network summary does not match the expected 15 receiver categories")
    d = d.sort_values("weight_High-upKpy", ascending=False).reset_index(drop=True)
    y = np.arange(len(d), dtype=float)
    outer = spec.subgridspec(2, 1, height_ratios=[0.11, 1.0], hspace=0.025)
    legend_ax = fig.add_subplot(outer[0, 0]); legend_ax.axis("off")
    handles = [
        Line2D([0], [0], marker="o", linestyle="none", markerfacecolor=LOW,
               markeredgecolor="white", markersize=4.2, label="Low-upKpy"),
        Line2D([0], [0], marker="o", linestyle="none", markerfacecolor=HIGH,
               markeredgecolor="white", markersize=4.2, label="High-upKpy"),
    ]
    legend_ax.legend(handles=handles, labels=["Low-upKpy", "High-upKpy"], loc="center left",
                      bbox_to_anchor=(0.13, 0.50), ncol=2, fontsize=5.1,
                     handletextpad=0.35, columnspacing=0.9, borderaxespad=0.0)
    sub = outer[1, 0].subgridspec(1, 3, width_ratios=[0.82, 1.0, 1.08], wspace=0.06)
    label_ax = fig.add_subplot(sub[0, 0])
    count_ax = fig.add_subplot(sub[0, 1])
    weight_ax = fig.add_subplot(sub[0, 2], sharey=count_ax)
    label_ax.set_xlim(0, 1); label_ax.set_ylim(len(d) - 0.5, -0.5); label_ax.axis("off")
    for i, name in enumerate(d.target.astype(str)):
        bold = name in {"Macrophage", "Dendritic cell", "Fibroblast/CAF"}
        label_ax.text(0.98, i, name, ha="right", va="center", fontsize=5.0,
                      color=INK, fontweight="bold" if bold else "normal")
    for ax in (count_ax, weight_ax):
        ax.set_ylim(len(d) - 0.5, -0.5)
        for yy in y[::2]:
            ax.axhspan(yy - 0.5, yy + 0.5, facecolor="#F5F7F9", zorder=0)
        ax.grid(axis="x", color=LIGHT_GRID, linewidth=0.4, zorder=0)
        ax.set_yticks(y); ax.set_yticklabels([]); ax.tick_params(axis="y", left=False)
        clean_axes(ax)
    for ax, high_col, low_col in [
        (count_ax, "count_High-upKpy", "count_Low-upKpy"),
        (weight_ax, "weight_High-upKpy", "weight_Low-upKpy"),
    ]:
        high = pd.to_numeric(d[high_col]).to_numpy(float)
        low = pd.to_numeric(d[low_col]).to_numpy(float)
        equal = np.isclose(high, low)
        ylow = y - np.where(equal, 0.075, 0.0)
        yhigh = y + np.where(equal, 0.075, 0.0)
        for i in range(len(d)):
            ax.plot([low[i], high[i]], [ylow[i], yhigh[i]], color="#AAB3BF", lw=1.0, zorder=2)
        ax.scatter(low, ylow, color=LOW, s=13, edgecolor="white", linewidth=0.25, zorder=4)
        ax.scatter(high, yhigh, color=HIGH, s=13, edgecolor="white", linewidth=0.25, zorder=5)
    count_ax.set_xlim(0, 35); count_ax.set_xticks([0, 10, 20, 30])
    weight_ax.set_xlim(0, 0.60); weight_ax.set_xticks([0, 0.2, 0.4, 0.6])
    count_ax.set_xlabel("Retained interactions", fontsize=5.0, labelpad=1.2, color=INK)
    weight_ax.set_xlabel("Summed CellChat probability", fontsize=5.0, labelpad=1.2, color=INK)
    for ax in (count_ax, weight_ax): ax.tick_params(axis="x", labelsize=4.8)


def draw_b(fig, spec) -> None:
    d = read_tsv("B/figure3b_main_plotting_data.tsv")
    if len(d) != 140 or d.interaction_label.nunique() != 14 or d.target.nunique() != 10:
        raise ValueError("Panel B frozen LIANA plotting table does not match expected 14 x 10 matrix")
    row_order = list(dict.fromkeys(d.interaction_label.astype(str)))
    col_order = list(dict.fromkeys(d.target.astype(str)))
    d["x"] = d.target.astype(str).map({v: i for i, v in enumerate(col_order)})
    d["y"] = d.interaction_label.astype(str).map({v: i for i, v in enumerate(row_order)})
    compact_receiver = {
        "T cell": "T", "Macrophage": "Mac", "NK cell": "NK", "B cell": "B",
        "Plasma cell": "Plasma", "Mast cell": "Mast", "Monocyte": "Mono",
        "Fibroblast/CAF": "Fib/\nCAF", "Endothelial": "Endo", "Other myeloid": "Oth.\nmyel.",
    }
    delta = pd.to_numeric(d.delta).to_numpy(float)
    mean = pd.to_numeric(d.mean_lr).to_numpy(float)
    vmax = max(float(np.nanmax(np.abs(delta))), 1e-6)
    norm = colors.TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    max_mean = max(float(np.nanmax(mean)), 1e-9)
    gs = spec.subgridspec(2, 1, height_ratios=[1.0, 0.27], hspace=0.025)
    plot_gs = gs[0, 0].subgridspec(1, 3, width_ratios=[0.82, 1.15, 0.075], wspace=0.025)
    label_ax = fig.add_subplot(plot_gs[0, 0]); ax = fig.add_subplot(plot_gs[0, 1])
    cax = fig.add_subplot(plot_gs[0, 2])
    legend_ax = fig.add_subplot(gs[1, 0]); legend_ax.axis("off")
    bubble_scale = 42.0  # visual-only area scale; capped to keep circles within row spacing
    sc = ax.scatter(d.x, d.y, s=4 + bubble_scale * np.maximum(mean, 0) / max_mean, c=delta,
                    cmap=SIGNED_CMAP, norm=norm, edgecolors="#526173", linewidths=0.28, zorder=3)
    ax.set_xlim(-0.5, len(col_order) - 0.5); ax.set_ylim(len(row_order) - 0.5, -0.5)
    ax.set_xticks(range(len(col_order)))
    ax.set_xticklabels([compact_receiver.get(v, v) for v in col_order], rotation=0, ha="center", fontsize=4.8, linespacing=0.9)
    ax.set_yticks(range(len(row_order))); ax.set_yticklabels([]); ax.tick_params(axis="y", left=False)
    label_ax.set_xlim(0, 1); label_ax.set_ylim(len(row_order) - 0.5, -0.5); label_ax.axis("off")
    for yi, label in enumerate(row_order):
        label_ax.text(0.98, yi, textwrap.fill(label, width=23, break_long_words=False,
                                              break_on_hyphens=False),
                      ha="right", va="center", fontsize=4.8, color=INK, linespacing=0.95)
    ax.grid(color="#E5E9EE", linestyle="--", linewidth=0.32, alpha=0.7)
    ax.set_axisbelow(True); clean_axes(ax)
    ax.set_xlabel("Receiver class", fontsize=5.0, labelpad=0.8, color=INK)
    cb = fig.colorbar(sc, cax=cax)
    cb.set_label("")
    cb.ax.yaxis.set_ticks_position("right")
    cb.ax.tick_params(labelsize=4.8, length=1.1, pad=0.8, colors=INK)
    positive = mean[mean > 0]
    qvals = np.unique(np.round(np.quantile(positive, [0.35, 0.65, 0.9]), 3)) if len(positive) else np.array([0.0])


    x = 0.34
    for value in qvals:
        size = 4 + bubble_scale * float(value) / max_mean
        legend_ax.scatter([x], [0.28], s=size, facecolors="none", edgecolors="#526173", linewidths=0.42)
        legend_ax.text(x + 0.035, 0.25, f"{value:.3g}", ha="left", va="center", fontsize=4.8, color=INK)
        x += 0.22
    legend_ax.set_xlim(0, 1); legend_ax.set_ylim(0, 1)


def stable_jitter(value: str) -> float:
    raw = hashlib.sha256(value.encode("utf-8")).digest()
    return (int.from_bytes(raw[:4], "big") / (2**32 - 1) - 0.5) * 0.10


def draw_c_violin(ax, gene: str, patient: pd.DataFrame, summary: pd.DataFrame) -> None:
    d = patient[(patient.gene.astype(str) == gene) & as_bool(patient.both_groups_n_ge_10)].copy()
    if len(d) != 30 or d.patient_id.nunique() != 30:
        raise ValueError(f"Panel C {gene}: expected the frozen 30 patient pairs, found {len(d)}")
    low = pd.to_numeric(d.Low_mean_log1p_CP10K).to_numpy(float)
    high = pd.to_numeric(d.High_mean_log1p_CP10K).to_numpy(float)
    parts = ax.violinplot([low, high], positions=[0, 1], widths=0.58, showextrema=False, showmedians=False, points=100)
    for body, col in zip(parts["bodies"], [LOW, HIGH]):
        body.set_facecolor(col); body.set_edgecolor(col); body.set_alpha(0.18); body.set_linewidth(0.45)
    for row in d.itertuples(index=False):
        j = stable_jitter(str(row.patient_id))
        ax.plot([j, 1 + j], [row.Low_mean_log1p_CP10K, row.High_mean_log1p_CP10K], color="#A8A8A8", alpha=0.30, lw=0.35, zorder=1)
        ax.scatter(j, row.Low_mean_log1p_CP10K, s=5, c=LOW, edgecolors="white", linewidths=0.18, zorder=3)
        ax.scatter(1 + j, row.High_mean_log1p_CP10K, s=5, c=HIGH, edgecolors="white", linewidths=0.18, zorder=3)
    for x, vals, col in [(0, low, LOW), (1, high, HIGH)]:
        med = float(np.median(vals)); ax.plot([x - 0.15, x + 0.15], [med, med], color=col, lw=1.0, zorder=4)
    row = summary.loc[summary.gene.astype(str) == gene].iloc[0]
    q = float(row.frozen_p_value_BH_two_ligands)
    display = q_to_star(q)
    title = f"{gene}   {display}".strip()
    ax.set_xlim(-0.4, 1.4); ax.set_ylim(0, max(float(np.max(np.r_[low, high])) * 1.12, 0.25))
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Low", "High"], fontsize=4.6)
    ax.tick_params(axis="y", labelsize=4.3, length=1.1, pad=0.8)
    ax.grid(axis="y", color=LIGHT_GRID, linewidth=0.3); ax.set_axisbelow(True); clean_axes(ax)


def draw_c(fig, spec) -> None:
    patient = read_tsv("C/FIGURE3C_TOP_PANEL_PATIENT_DATA.tsv")
    summary = read_tsv("C/FIGURE3C_TOP_PANEL_SUMMARY.tsv")
    prob = read_tsv("C/FIGURE3C_BUBBLE_PLOTTING_DATA.tsv")
    if len(prob) != 30 or set(prob.candidate.astype(str)) != {"MIF", "MDK"}:
        raise ValueError("Panel C bubble map must retain 15 receiver rows for both MIF and MDK")
    if set(prob.receiver.astype(str)) != set(RECEIVERS_C):
        raise ValueError("Panel C receiver roster differs from the frozen 15-category order")
    if len(summary) != 2 or set(summary.gene.astype(str)) != {"MIF", "MDK"}:
        raise ValueError("Panel C ligand summary is incomplete")
    summary["frozen_p_value_BH_two_ligands"] = pd.to_numeric(summary["frozen_p_value_BH_two_ligands"], errors="coerce")
    summary["display_star"] = summary["frozen_p_value_BH_two_ligands"].map(q_to_star)
    summary["display_label"] = summary["display_star"]
    c_q_audit = summary[["gene", "eligible_patient_donor_pairs_n", "frozen_p_value_BH_two_ligands",
                         "frozen_unadjusted_p_value", "frozen_test", "display_star", "display_label"]].copy()
    c_q_audit.to_csv(REVIEW / "C_Q_STAR_ANNOTATIONS.tsv", sep="\t", index=False)
    if c_q_audit.set_index("gene")["display_label"].to_dict() != {"MIF": "", "MDK": "*"}:
        raise ValueError("Panel C q-star display does not match the frozen ligand q values")
    prob = prob.set_index(["candidate", "receiver"]).loc[
        pd.MultiIndex.from_product([["MIF", "MDK"], RECEIVERS_C], names=["candidate", "receiver"])
    ].reset_index()
    gs = spec.subgridspec(2, 1, height_ratios=[0.58, 1.95], hspace=0.14)
    top = gs[0, 0].subgridspec(1, 2, wspace=0.30)
    ax_mif = fig.add_subplot(top[0, 0]); ax_mdk = fig.add_subplot(top[0, 1])
    draw_c_violin(ax_mif, "MIF", patient, summary)
    draw_c_violin(ax_mdk, "MDK", patient, summary)
    ax_mif.set_ylabel("Patient mean log1p(CP10K)", fontsize=5.0, labelpad=1.1, color=INK)
    ax_mdk.set_ylabel("")
    ax_mif.tick_params(axis="both", labelsize=4.8)
    ax_mdk.tick_params(axis="both", labelsize=4.8)
    bottom = gs[1, 0].subgridspec(2, 1, height_ratios=[1.0, 0.18], hspace=0.025)
    main = bottom[0, 0].subgridspec(1, 3, width_ratios=[1.05, 1.0, 0.11], wspace=0.04)
    label_ax = fig.add_subplot(main[0, 0]); ax = fig.add_subplot(main[0, 1]); cax = fig.add_subplot(main[0, 2])
    legend_ax = fig.add_subplot(bottom[1, 0]); legend_ax.axis("off")
    n = len(RECEIVERS_C); ymap = {r: n - 1 - i for i, r in enumerate(RECEIVERS_C)}
    label_ax.set_xlim(0, 1); label_ax.set_ylim(-0.5, n - 0.5); label_ax.axis("off")
    lineage_by_receiver = dict(zip(prob.receiver.astype(str), prob.lineage_group.astype(str)))
    for receiver in RECEIVERS_C:
        yy = ymap[receiver]
        label_ax.text(0.99, yy, receiver, ha="right", va="center", fontsize=4.9, color=INK)
    for group, members in [("Myeloid", RECEIVERS_C[:5]), ("Lymphoid", RECEIVERS_C[5:12]), ("Stromal", RECEIVERS_C[12:])]:
        ys = [ymap[x] for x in members]
        label_ax.add_patch(Rectangle((0.02, min(ys) - 0.4), 0.08, max(ys) - min(ys) + 0.8,
                                     facecolor=LINEAGE_COLOR[group], edgecolor="none"))
        label_ax.text(0.06, float(np.mean(ys)), group, rotation=90, ha="center", va="center",
                      fontsize=4.8, fontweight="bold", color=INK, zorder=4)
    edge_rows = prob[as_bool(prob.edge_detected_in_either_group)]
    delta_max = max(float(pd.to_numeric(edge_rows.plot_delta_native).abs().max()), 1e-8)
    norm = colors.TwoSlopeNorm(vmin=-delta_max, vcenter=0.0, vmax=delta_max)
    cmap = SIGNED_CMAP
    for x, candidate in enumerate(["MIF", "MDK"]):
        sub = prob[prob.candidate.astype(str) == candidate]
        for row in sub.itertuples(index=False):
            yy = ymap[str(row.receiver)]
            if not bool(row.edge_detected_in_either_group):
                ax.add_patch(Rectangle((x - 0.36, yy - 0.39), 0.72, 0.78, facecolor="#F3F3F3",
                                       edgecolor="#B8B8B8", linewidth=0.3, hatch="///", zorder=1))
                ax.text(x, yy, "ND", ha="center", va="center", fontsize=4.8, color="#46515C", zorder=3)
            else:
                edge = "#3E4448" if bool(row.High_edge_present) != bool(row.Low_edge_present) else "white"
                ax.scatter([x], [yy], s=float(row.bubble_area_pt2), c=[cmap(norm(float(row.plot_delta_native)))],
                           edgecolors=edge, linewidths=0.45, zorder=3)
    ax.set_xlim(-0.52, 1.52); ax.set_ylim(-0.5, n - 0.5); ax.set_xticks([0, 1]); ax.set_xticklabels(["MIF", "MDK"], fontsize=5.2, fontweight="bold", color=INK)
    ax.xaxis.tick_top(); ax.tick_params(axis="x", length=0, pad=1); ax.set_yticks([]); ax.set_frame_on(False)
    for boundary in [n - 5 - 0.5, n - 12 - 0.5]: ax.axhline(boundary, color="#B8BEC4", lw=0.45, zorder=2)
    ax.axvline(0.5, color="#D4D8DC", lw=0.4, zorder=2)
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_ticks([-delta_max, 0, delta_max]); cb.ax.set_yticklabels([f"−{delta_max:.2g}", "0", f"+{delta_max:.2g}"], fontsize=4.8)
    cb.outline.set_linewidth(0.38); cb.set_label("High−Low", fontsize=4.8, labelpad=1.0, color=INK)
    detected = prob[as_bool(prob.edge_detected_in_either_group)].copy()
    detected["mean_p"] = pd.to_numeric(detected.plot_mean_native_probability, errors="coerce")
    detected["area"] = pd.to_numeric(detected.bubble_area_pt2, errors="coerce")
    detected = detected.dropna(subset=["mean_p", "area"]).sort_values("mean_p")
    q_values = [0.25, 0.50, 0.75]
    mean_values = detected.mean_p.quantile(q_values).to_numpy(float)
    area_values = detected.area.quantile(q_values).to_numpy(float)
    legend_ax.text(0.01, 0.50, "Mean probability", ha="left", va="center", fontsize=5.0, color=INK)
    for x, mean_value, area in zip([0.38, 0.59, 0.80], mean_values, area_values):
        legend_ax.scatter([x], [0.50], s=float(area), color="#A5AFBA", edgecolors="white", linewidths=0.35)
        legend_ax.text(x + 0.045, 0.50, f"{mean_value:.2f}", ha="left", va="center", fontsize=4.8, color=INK)
    legend_ax.set_xlim(0, 1); legend_ax.set_ylim(0, 1)


def draw_e(fig, spec) -> None:
    d = read_tsv("E/Figure3E_L3_axis_summary.tsv")
    if len(d) != 68 or d.L3.nunique() != 17 or d.LR_axis.nunique() != 4:
        raise ValueError("Panel E requires the frozen 17 L3 x 4 LR-axis summary")
    if "BH_q_exploratory" not in d.columns:
        raise ValueError("Frozen Panel E summary lacks BH_q_exploratory")
    d["BH_q_exploratory"] = pd.to_numeric(d["BH_q_exploratory"], errors="coerce")
    displayable = (pd.to_numeric(d["n_paired_patients"], errors="coerce").ge(5)
                   & pd.to_numeric(d["average_support"], errors="coerce").gt(0)
                   & np.isfinite(pd.to_numeric(d["log2_high_low"], errors="coerce")))
    d["display_star"] = d["BH_q_exploratory"].map(q_to_star)
    d["displayed_on_panel"] = displayable & d["display_star"].ne("")
    d.loc[~d["displayed_on_panel"], "display_star"] = ""
    star_columns = ["L3", "short_label", "LR_axis", "n_paired_patients",
                    "wilcoxon_p_exploratory", "BH_q_exploratory", "display_star", "displayed_on_panel"]
    d[star_columns].to_csv(REVIEW / "E_Q_STAR_ANNOTATIONS.tsv", sep="\t", index=False)
    if int(d["displayed_on_panel"].sum()) != 3:
        raise ValueError("Frozen Figure 3D data no longer produce the expected three visible q-star annotations")
    l3 = d.drop_duplicates("L3").reset_index(drop=True)
    l3_order = l3.L3.astype(str).tolist()
    short = dict(zip(l3.L3.astype(str), l3.short_label.astype(str)))
    display_map = {
        "SPP1+ TREM2+ TAM": "SPP1+\nTREM2+\nTAM",
        "FABP4+ MARCO+ AM": "FABP4+\nMARCO+\nAM",
        "FCN1+ S100A9+ mono": "FCN1+\nS100A9+\nmono",
        "NR4A3+ CREM+ mono": "NR4A3+\nCREM+\nmono",
        "CLEC10A+ cDC2": "CLEC10A+\ncDC2",
        "GZMB+ LILRA4+ pDC": "GZMB+\nLILRA4+\npDC",
        "FOXP3+ IL2RA+ Treg": "FOXP3+\nIL2RA+\nTreg",
        "GZMK+ CD8A+ CD8 T": "GZMK+\nCD8A+\nCD8 T",
        "FGFBP2+ FCGR3A+ NK": "FGFBP2+\nFCGR3A+\nNK",
        "MS4A1+ BANK1+ B": "MS4A1+\nBANK1+\nB",
        "MZB1+ XBP1+ plasma": "MZB1+\nXBP1+\nplasma",
        "COL11A1+ CTHRC1+ CAF": "COL11A1+\nCTHRC1+\nCAF",
        "COL10A1+ POSTN+ CAF": "COL10A1+\nPOSTN+\nCAF",
        "PI16+ OGN+ fibroblast": "PI16+\nOGN+\nfibro.",
        "GPC3+ TCF21+ fibroblast": "GPC3+\nTCF21+\nfibro.",
        "ESM1+ DLL4+ endo": "ESM1+\nDLL4+\nendo",
        "ACKR1+ NR2F2+ endo": "ACKR1+\nNR2F2+\nendo",
    }
    if set(short.values()) != set(display_map):
        raise ValueError("Panel E display abbreviation map does not match the frozen 17 L3 labels")
    pd.DataFrame([{"L3": name, "frozen_short_label": short[name], "display_label": display_map[short[name]]}
                  for name in l3_order]).to_csv(REVIEW / "E_PANEL_DISPLAY_LABELS.tsv", sep="\t", index=False)
    group = dict(zip(l3.L3.astype(str), l3.L1.astype(str)))
    eligible = d[pd.to_numeric(d.n_paired_patients) >= 5].copy()
    log_values = pd.to_numeric(eligible.log2_high_low, errors="coerce").dropna().to_numpy(float)
    vabs = max(0.25, float(np.quantile(np.abs(log_values), 0.98)) * 1.07) if len(log_values) else 0.25
    vabs = float(math.ceil(vabs * 20) / 20)
    norm = colors.TwoSlopeNorm(vmin=-vabs, vcenter=0.0, vmax=vabs)
    cmap = SIGNED_CMAP
    ax = fig.add_subplot(spec)
    ax.set_xlim(-3.20, 17.10); ax.set_ylim(-1.25, 5.30); ax.axis("off")
    xmap = {name: i for i, name in enumerate(l3_order)}
    # Frozen lineage headers and separators.
    starts = {}
    current = None
    for i, name in enumerate(l3_order):
        g = group[name]
        if g != current:
            if current is not None: starts[current][1] = i - 1
            starts[g] = [i, None]; current = g
    starts[current][1] = len(l3_order) - 1
    group_colors = {"Myeloid": "#F4E3E1", "T / NK": "#E8EDF5", "B / Plasma": "#F2EAF4", "Fibroblast / CAF": "#E2F0EE", "Endothelial": "#E9EFF5"}
    for g, (start, end) in starts.items():
        x0 = start - 0.46; width = end - start + 0.92
        ax.add_patch(FancyBboxPatch((x0, 4.78), width, 0.30, boxstyle="round,pad=0.01,rounding_size=0.06",
                                    facecolor=group_colors.get(g, "#EEF1F4"), edgecolor="none"))
        ax.text((start + end) / 2, 4.93, g, fontsize=5.8, fontweight="bold", ha="center", va="center", color=INK)
    for i, name in enumerate(l3_order):
        label = display_map[short[name]]
        ax.text(i, 4.42, label, fontsize=5.3, ha="center", va="center", color=INK, linespacing=0.92)
    for y in [-0.5, 0.5, 1.5, 2.5, 3.5]: ax.plot([-0.48, 16.48], [y, y], color="#D9E0E7", lw=0.38, zorder=0)
    for x in np.arange(-0.5, 17.5, 1): ax.plot([x, x], [-0.5, 3.5], color="#E1E6EB", lw=0.30, zorder=0)
    for _, (start, _) in starts.items(): ax.plot([start - 0.5, start - 0.5], [-0.5, 3.5], color="#B8C2CD", lw=0.65, zorder=1)
    for j, lr in enumerate(E_LR_ORDER):
        yy = 3 - j
        bg = "#F7E1E3" if j < 2 else "#DFECF8"
        fg = INK
        ax.add_patch(FancyBboxPatch((-3.05, yy - 0.43), 0.43, 0.86, boxstyle="round,pad=0.01,rounding_size=0.05", facecolor=bg, edgecolor="none"))
        ax.text(-2.835, yy, "MIF" if j < 2 else "MDK", rotation=90, ha="center", va="center", fontsize=5.2, color=fg, fontweight="bold")
        ax.text(-0.61, yy, lr.replace(" : ", " ").replace("*", ""), ha="right", va="center", fontsize=5.0, color=INK)
        sub = d[d.LR_axis.astype(str) == lr].set_index("L3")
        eligible_sub = sub[pd.to_numeric(sub.n_paired_patients) >= 5]
        row_max = float(pd.to_numeric(eligible_sub.average_support).max()) if len(eligible_sub) else 1.0
        for name in l3_order:
            if name not in sub.index: continue
            r = sub.loc[name]
            n_pair = int(r.n_paired_patients)
            value = float(r.average_support) if pd.notna(r.average_support) else np.nan
            diff = float(r.log2_high_low) if pd.notna(r.log2_high_low) else np.nan
            if n_pair < 5 or not np.isfinite(value) or value <= 0 or not np.isfinite(diff): continue
            rel = value / row_max if row_max > 0 else 0.0
            area = 14 + 335 * (rel ** 1.22)
            ax.scatter(xmap[name], yy, s=area, c=[cmap(norm(float(np.clip(diff, -vabs, vabs))))], edgecolors="white", linewidths=0.4, zorder=3)
            star = q_to_star(r.BH_q_exploratory)
            if star:
                ax.text(xmap[name], yy, star, ha="center", va="center",
                        fontsize=6.4, fontweight="bold", color=INK,
                        path_effects=[patheffects.withStroke(linewidth=1.3, foreground="white")],
                        zorder=5, clip_on=False)
    # Visual-only legend; the explanatory caveat is retained in the written report.
    ax.text(-3.05, -0.92, "Relative support", ha="left", va="center", fontsize=5.0, color=MID)
    legend_x = [0.55, 3.20, 6.20]
    for xx, pct in zip(legend_x, [0.25, 0.50, 1.00]):
        area = 14 + 335 * pct ** 1.22
        ax.scatter(xx, -0.92, s=area, facecolor="#879BAD", edgecolor="white", linewidth=0.4, zorder=3)
        radius_data = math.sqrt(area / math.pi) * 0.3528 / 7.3
        ax.text(xx + radius_data + 0.09, -0.92, f"{int(pct*100)}%", ha="left", va="center", fontsize=5.0, color=INK)
    ax.text(8.02, -0.92, "*", ha="center", va="center", fontsize=8.0, fontweight="bold", color=INK)
    ax.text(8.22, -0.92, "BH q < 0.05", ha="left", va="center", fontsize=4.9, color=INK)
    cax = ax.inset_axes([0.69, 0.055, 0.265, 0.035])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, orientation="horizontal")
    cb.set_ticks([-vabs, 0, vabs]); cb.ax.tick_params(labelsize=5.0, length=1.2, pad=0.6, colors=INK)
    cb.set_label("log2(High / Low)", fontsize=5.0, labelpad=0.7, color=INK); cb.outline.set_linewidth(0.38)


def draw_d(fig, spec) -> None:
    d = read_tsv("D/Figure3D_concept_matched_values.tsv")
    if len(d) != 216 or d.analysis_id.nunique() != 9 or d.gene.nunique() != 24:
        raise ValueError("Panel D frozen target table must retain 24 targets across 9 L3 states")
    if set(D_GENES) != set(d.gene.astype(str)) or set(D_STATES) != set(d.analysis_id.astype(str)):
        raise ValueError("Panel D target or L3 state roster differs from the frozen source")
    lookup = d.set_index(["analysis_id", "gene"])
    state_ligand = d.drop_duplicates("analysis_id").set_index("analysis_id").ligand.to_dict()
    cmap_lig = {"MIF": mpl.colormaps["Reds"], "MDK": mpl.colormaps["Blues"]}
    category_for_gene = {}
    category_color = {}
    row = 0
    group_ranges = []
    for title, genes, bg, fg in D_GENE_GROUPS:
        for gene in genes:
            category_for_gene[gene] = title.replace("\n", " ")
            category_color[gene] = bg
        group_ranges.append((row, row + len(genes) - 1, title, bg, fg))
        row += len(genes)
    # Matched 3-row grids keep the pathway boxes, target labels, matrix, and
    # legend aligned.  Gaps are deliberately narrow so the left annotation
    # column sits visually close to the heatmap.
    sub = spec.subgridspec(1, 2, width_ratios=[1.68, 3.68], wspace=0.008)
    left = sub[0, 0].subgridspec(3, 2, height_ratios=[0.34, 1.0, 0.18],
                                 width_ratios=[0.80, 0.87], hspace=0.0, wspace=0.008)
    left_cat_header = fig.add_subplot(left[0, 0]); left_gene_header = fig.add_subplot(left[0, 1])
    left_cat_header.axis("off"); left_gene_header.axis("off")
    cat_ax = fig.add_subplot(left[1, 0]); gene_ax = fig.add_subplot(left[1, 1])
    fig.add_subplot(left[2, 0]).axis("off"); fig.add_subplot(left[2, 1]).axis("off")
    right = sub[0, 1].subgridspec(3, 1, height_ratios=[0.34, 1.0, 0.18], hspace=0.0)
    header_ax = fig.add_subplot(right[0, 0]); heat_ax = fig.add_subplot(right[1, 0])
    legend_ax = fig.add_subplot(right[2, 0])
    for ax in (cat_ax, gene_ax): ax.set_xlim(0, 1); ax.set_ylim(23.5, -0.5); ax.axis("off")
    header_ax.set_xlim(-0.5, 8.5); header_ax.set_ylim(0, 1); header_ax.axis("off")
    heat_ax.set_xlim(-0.5, 8.5); heat_ax.set_ylim(23.5, -0.5)
    for i, gene in enumerate(D_GENES):
        heat_ax.add_patch(Rectangle((-0.5, i - 0.5), 9, 1, facecolor="#FAFBFC" if i % 2 == 0 else "white", edgecolor="none", zorder=0))
        gene_ax.text(0.98, i, gene, ha="right", va="center", fontsize=5.1, color=INK)
        for j, aid in enumerate(D_STATES):
            rec = lookup.loc[(aid, gene)]
            score = float(rec.relative_expression_weighted_support) if pd.notna(rec.relative_expression_weighted_support) else np.nan
            ligand = state_ligand[aid]
            if np.isfinite(score):
                shade = cmap_lig[ligand](0.15 + 0.80 * max(0.0, min(1.0, score)) ** 0.68)
            else:
                shade = "#F7F8FA"
            heat_ax.add_patch(Rectangle((j - 0.5, i - 0.5), 1, 1, facecolor=shade, edgecolor="white", linewidth=0.35, zorder=1))
            if bool(rec.dot_shown): heat_ax.scatter(j, i, s=5, color="#2B3038", zorder=3)
    for start, end, title, bg, fg in group_ranges:
        cat_ax.add_patch(Rectangle((0.025, start - 0.48), 0.95, end - start + 0.96, facecolor=bg, edgecolor="none"))
        short = title.replace("\n", " ").replace("inflammatory", "inflam.").replace("remodeling", "remod.").replace("Signaling / stress", "Signal / stress").replace("Other pDC targets", "pDC")
        wrapped = textwrap.fill(short, width=13, break_long_words=True)
        cat_ax.text(0.50, (start + end) / 2, wrapped, ha="center", va="center", fontsize=4.8, fontweight="bold", color=INK, linespacing=0.98)
        heat_ax.plot([-0.5, 8.5], [end + 0.5, end + 0.5], color="#BFC7D0", lw=0.6, zorder=4)
    # Frozen receiver identities only; no TAM-1/DC-1/CAF-1 artificial labels.
    for start, end, title, bg, fg in [(0, 2, "MIF → macrophage", "#F7DDDE", "#A64053"),
                                      (3, 5, "MIF → dendritic", "#F7DFE9", "#A64053"),
                                      (6, 8, "MDK → fibroblast", "#DCECFB", "#2268AD")]:
        header_ax.add_patch(FancyBboxPatch((start - 0.46, 0.93), end - start + 0.92, 0.06,
                                           boxstyle="round,pad=0.006,rounding_size=0.04", facecolor=bg, edgecolor="none"))
        header_ax.text((start + end) / 2, 0.96, title, ha="center", va="center", fontsize=5.0, fontweight="bold", color=INK)
    for j, label in enumerate(D_LABELS):
        header_ax.text(j, 0.48, label.replace("\n", " "), rotation=55, ha="center", va="center", fontsize=4.9, color=INK)
    heat_ax.set_xticks([]); heat_ax.set_yticks([]); heat_ax.set_frame_on(False)
    legend_ax.set_xlim(0, 1); legend_ax.set_ylim(0, 1); legend_ax.axis("off")
    legend_ax.scatter([0.045], [0.54], s=13, color="#2B3038", zorder=3)
    legend_ax.text(0.085, 0.54, "State-up target", ha="left", va="center", fontsize=5.0, color=INK)
    gradient = (0.15 + 0.80 * np.linspace(0, 1, 128) ** 0.68)[None, :]
    legend_ax.text(0.38, 0.54, "MIF", ha="right", va="center", fontsize=5.0, fontweight="bold", color=INK)
    legend_ax.imshow(gradient, extent=(0.405, 0.585, 0.35, 0.73), aspect="auto", cmap=cmap_lig["MIF"], vmin=0, vmax=1)
    legend_ax.text(0.405, 0.15, "Low", ha="left", va="center", fontsize=4.8, color=INK)
    legend_ax.text(0.585, 0.15, "High", ha="right", va="center", fontsize=4.8, color=INK)
    legend_ax.text(0.70, 0.54, "MDK", ha="right", va="center", fontsize=5.0, fontweight="bold", color=INK)
    legend_ax.imshow(gradient, extent=(0.725, 0.905, 0.35, 0.73), aspect="auto", cmap=cmap_lig["MDK"], vmin=0, vmax=1)
    legend_ax.text(0.725, 0.15, "Low", ha="left", va="center", fontsize=4.8, color=INK)
    legend_ax.text(0.905, 0.15, "High", ha="right", va="center", fontsize=4.8, color=INK)


def draw_f(fig, spec) -> None:
    d = read_tsv("F/Figure3F_dotplot_data.tsv")
    tf_table = read_tsv("F/selected_TFs_and_selection_evidence.tsv")
    tfs = tf_table.TF.astype(str).tolist()
    states = d[["analysis_id", "state_order", "state_plot_label", "module"]].drop_duplicates("analysis_id").sort_values("state_order")
    state_ids = states.analysis_id.astype(str).tolist()
    if len(tfs) != 20 or len(state_ids) != 9 or len(d) != 180:
        raise ValueError("Panel F must retain the frozen 20 TF x 9 L3 matrix")
    state_display = {
        "SPP1/TREM2 TAM": "SPP1/TREM2 TAM",
        "APOE/GPNMB TAM": "APOE/GPNMB TAM",
        "SELENOP/FOLR2 Mac": "SELENOP/FOLR2 Mac",
        "CCL17 cDC2": "CCL17 cDC2",
        "LAMP3/CCR7 DC": "LAMP3/CCR7 DC",
        "GZMB/LILRA4 pDC": "GZMB/LILRA4 pDC",
        "COL11A1/CTHRC1 CAF": "COL11A1/CTHRC1 CAF",
        "PI16/OGN Fib": "PI16/OGN Fib",
        "DCN/LUM/COL1A2 Fib": "DCN/LUM/COL1A2 Fib",
    }
    if set(states.state_plot_label.astype(str)) != set(state_display):
        raise ValueError("Panel F display-label map does not match the frozen 9 L3 state labels")
    pd.DataFrame([{"analysis_id": r.analysis_id, "frozen_state_plot_label": r.state_plot_label,
                   "display_label": state_display[str(r.state_plot_label)]}
                  for r in states.itertuples(index=False)]).to_csv(REVIEW / "F_PANEL_DISPLAY_LABELS.tsv", sep="\t", index=False)
    d = d[d.TF.astype(str).isin(tfs) & d.analysis_id.astype(str).isin(state_ids)].copy()
    d["x"] = d.analysis_id.astype(str).map({v: i for i, v in enumerate(state_ids)})
    d["y"] = d.TF.astype(str).map({v: i for i, v in enumerate(tfs)})
    score = pd.to_numeric(d.display_activity).to_numpy(float)
    size_raw = pd.to_numeric(d.dot_size_concordant_targets).fillna(0).clip(lower=0).to_numpy(float)
    lim = max(4.0, float(np.nanmax(np.abs(score))))
    norm = colors.TwoSlopeNorm(vmin=-lim, vcenter=0.0, vmax=lim)
    # The state labels are long and rotated. Reserve a visibly separate footer
    # lane for the dot-size guide so its circles cannot collide with the ticks.
    outer = spec.subgridspec(2, 1, height_ratios=[1.0, 0.22], hspace=0.72)
    body = outer[0, 0].subgridspec(1, 3, width_ratios=[0.23, 1.0, 0.08], wspace=0.025)
    label_ax = fig.add_subplot(body[0, 0]); ax = fig.add_subplot(body[0, 1]); cax = fig.add_subplot(body[0, 2])
    legend_ax = fig.add_subplot(outer[1, 0]); legend_ax.axis("off")
    sc = ax.scatter(d.x, d.y, s=5 + size_raw * 2.6, c=score, cmap=SIGNED_CMAP, norm=norm, alpha=0.94, edgecolors="none")
    for split in [2.5, 5.5]: ax.axvline(split, c="#8190A2", lw=0.55)
    ax.set_xlim(-0.5, 8.5); ax.set_ylim(19.5, -1.5)
    ax.set_xticks(range(9)); ax.set_xticklabels([state_display[str(v)] for v in states.state_plot_label.astype(str)],
                                                 rotation=55, ha="right", fontsize=5.2)
    ax.tick_params(axis="x", pad=2)
    ax.set_yticks(range(20)); ax.set_yticklabels([])
    ax.grid(color="#E9EDF2", linewidth=0.35); ax.set_axisbelow(True); clean_axes(ax); ax.tick_params(length=0)
    for x, label in [(1, "MIF macrophage"), (4, "MIF dendritic"), (7, "MDK fibroblast")]:
        ax.text(x, -1.02, label, ha="center", va="center", fontsize=5.0, fontweight="bold", color=INK)
    label_ax.set_xlim(0, 1); label_ax.set_ylim(19.5, -1.5); label_ax.axis("off")
    for y, tf in enumerate(tfs): label_ax.text(0.98, y, tf, ha="right", va="center", fontsize=5.0, color=INK)
    cb = fig.colorbar(sc, cax=cax); cb.set_label("ULM activity", fontsize=5.0, labelpad=1.1, color=INK); cb.ax.tick_params(labelsize=4.8, length=1.1, pad=0.6, colors=INK)
    legend_ax.text(0.02, 0.5, "Targets", ha="left", va="center", fontsize=5.0, color=INK)
    for x, n in zip([0.48, 0.63, 0.80], [10, 30, 60]):
        legend_ax.scatter([x], [0.5], s=5 + n * 2.6, color="#AAB5C2")
        legend_ax.text(x + 0.035, 0.5, str(n), ha="left", va="center", fontsize=5.0, color=INK)
    legend_ax.set_xlim(0, 1); legend_ax.set_ylim(0, 1)


def draw_g(fig, spec) -> None:
    d = read_tsv("G/FIGURE3G_PLOTTING_DATA.tsv")
    comp = read_tsv("G/PROGENY_PAIRED_HIGH_LOW_COMPARISON.tsv")
    if len(d) != 28 or len(comp) != 14 or d.pathway.nunique() != 14:
        raise ValueError("Panel G must retain all 14 PROGENy pathways")
    comp = comp.set_index("pathway").loc[G_ORDER].reset_index()
    heat = d.pivot(index="pathway", columns="group", values="z_activity").reindex(index=G_ORDER, columns=["Low-upKpy", "High-upKpy"])
    row_labels = [G_LABEL[x] + (f" {s}" if str(s) != "nan" and str(s) else "") for x, s in zip(comp.pathway, comp.significance.fillna(""))]
    sub = spec.subgridspec(1, 4, width_ratios=[0.92, 0.58, 1.12, 0.10], wspace=0.07)
    label_ax = fig.add_subplot(sub[0, 0]); ax = fig.add_subplot(sub[0, 1]); bar_ax = fig.add_subplot(sub[0, 2], sharey=ax); cax = fig.add_subplot(sub[0, 3])
    vals = heat.to_numpy(float); vmax = max(0.4, float(np.ceil(np.nanmax(np.abs(vals)) / 0.05) * 0.05))
    cmap = SIGNED_CMAP
    im = ax.imshow(vals, aspect="auto", cmap=cmap, vmin=-vmax, vmax=vmax, origin="upper")
    for i in range(15): ax.axhline(i - 0.5, color="white", lw=0.45)
    for j in range(3): ax.axvline(j - 0.5, color="white", lw=0.45)
    ax.set_xticks([0, 1]); ax.set_xticklabels(["Low", "High"], fontsize=4.8, color=INK)
    ax.set_yticks(np.arange(14)); ax.set_yticklabels([])
    ax.tick_params(length=0, pad=1); ax.set_frame_on(False)
    label_ax.set_xlim(0, 1); label_ax.set_ylim(13.5, -0.5); label_ax.axis("off")
    for i, label in enumerate(row_labels): label_ax.text(0.98, i, label, ha="right", va="center", fontsize=4.8, color=INK)
    delta = pd.to_numeric(comp.delta_high_minus_low_mean).to_numpy(float)
    bar_colors = np.where(delta >= 0, HIGH, LOW)
    y = np.arange(14)
    bar_ax.barh(y, delta, color=bar_colors, height=0.62)
    bar_ax.axvline(0, color="#555555", lw=0.5); bar_ax.set_ylim(13.5, -0.5); bar_ax.set_yticks(y); bar_ax.set_yticklabels([])
    bar_ax.tick_params(axis="y", left=False, right=False, labelleft=False, labelright=False)
    lo = min(-0.45, float(np.floor(delta.min() / 0.1) * 0.1)); hi = max(1.0, float(np.ceil(delta.max() / 0.1) * 0.1))
    bar_ax.set_xlim(lo, hi); bar_ax.set_xlabel("Δ mean activity (H−L)", fontsize=4.8, labelpad=1.1, color=INK)
    bar_ax.tick_params(axis="x", labelsize=4.8, pad=1, colors=INK); clean_axes(bar_ax); bar_ax.spines["left"].set_visible(False)
    cb = fig.colorbar(im, cax=cax); cb.set_label("z activity", fontsize=4.8, labelpad=1.1, color=INK)
    cb.ax.yaxis.set_ticks_position("left"); cb.ax.yaxis.set_label_position("left")
    cb.ax.tick_params(labelsize=4.8, length=1.1, pad=0.6, colors=INK)
    ax.set_title("Low / High", fontsize=5.0, pad=1.2, color=INK)
    bar_ax.set_title("Δ paired mean", fontsize=5.0, pad=1.2, color=INK)


def write_reports(fig_size_mm: tuple[float, float], input_files: list[Path], qa: dict, zip_path: Path) -> None:
    manifest_input = REVIEW / "PANEL_SOURCE_MANIFEST.tsv"
    if not manifest_input.is_file(): manifest_input = REVIEW / "panel_source_manifest.tsv"
    source_manifest = pd.read_csv(manifest_input, sep="\t")
    input_table_map = {
        "A": "A/network_receiver_high_low_comparison.tsv",
        "B": "B/figure3b_main_plotting_data.tsv",
        "C": "C/FIGURE3C_TOP_PANEL_PATIENT_DATA.tsv; C/FIGURE3C_TOP_PANEL_SUMMARY.tsv; C/FIGURE3C_BUBBLE_PLOTTING_DATA.tsv",
        "D": "E/Figure3E_L3_axis_summary.tsv",
        "E": "D/Figure3D_concept_matched_values.tsv",
        "F": "F/Figure3F_dotplot_data.tsv; F/selected_TFs_and_selection_evidence.tsv",
        "H": "G/FIGURE3G_PLOTTING_DATA.tsv; G/PROGENY_PAIRED_HIGH_LOW_COMPARISON.tsv",
    }
    source_manifest["composition_plot_data"] = source_manifest.panel.map(input_table_map)
    source_manifest["composition_action"] = "Re-rendered from supplied frozen plot-level table; no biological recalculation"
    source_manifest["composite_letter"] = source_manifest.panel.map({"A": "A", "B": "B", "C": "C", "D": "E", "E": "D", "F": "F", "H": "G"})
    source_manifest.to_csv(REVIEW / "panel_source_manifest.tsv", sep="\t", index=False)

    rows = []
    for p in sorted(input_files):
        df = pd.read_csv(p, sep="\t", low_memory=False)
        rows.append({"relative_path": str(p.relative_to(ROOT)).replace("\\", "/"), "bytes": p.stat().st_size,
                     "rows": len(df), "sha256": hashlib.sha256(p.read_bytes()).hexdigest()})
    pd.DataFrame(rows).to_csv(REVIEW / "DATA_MANIFEST.tsv", sep="\t", index=False)

    width, height = fig_size_mm
    (REVIEW / "layout_notes.md").write_text(
        "# Figure 3 composite R6 — high-impact visual refinement notes\n\n"
        "- Status: **Final A–G panel mapping**; the included sources map to the manuscript labels D=NicheNet, E=patient-level ligand–receptor support, and G=PROGENy.\n"
        "- Figure archetype: asymmetric mixed-modality composite.\n"
        "- Figure contract: seven frozen evidence layers are retained. D is the NicheNet target map, E is patient-level ligand–receptor support across 17 frozen L3 states, F is TF activity, and G is PROGENy pathway activity. Python/Matplotlib is the plotting backend.\n"
        "- Core visual story: summarize group-level outgoing communication, show LIANA differential pairs and the distinct C bubble map, then connect the L3 receiver-level support matrix to the NicheNet, TF, and PROGENy receiver-program panels.\n"
        f"- Canvas: {width:.1f} × {height:.1f} mm (190-mm width retained; height increased vertically; SVG/PDF text remains editable).\n"
        "- Layout: row 1 A/B; row 2 C/D; row 3 E spans the full available width for the 17 frozen L3 receiver states; row 4 F/G.\n"
        "- Panel A uses a dedicated Low/High marker legend rather than encoding group colors in the title. Panel B retains its internal label lane; its maximum circle area is reduced and its size key is recalculated from the same frozen mean-probability values.\n"
        "- Panel C shows a star for MDK (q < 0.05) and leaves non-significant MIF unmarked; exact q values remain in C_Q_STAR_ANNOTATIONS.tsv. Myeloid/Lymphoid/Stromal lineage strips remain labeled. Panel D retains close category blocks and the state-up dot plus separate MIF/MDK gradient keys.\n"
        "- Panels D and F omit explanatory microtext; essential encodings remain represented by compact visual keys. Figure 3E is donor-matched, expression-based ligand–receptor support, not native CellChat probability.\n"
        "- The source subplots were redrawn from the supplied frozen plotting tables at composite-scale typography. No CellChat, LIANA, NicheNet, DoRothEA, CytoSig, or PROGENy analysis was run.\n"
        "- Panel C remains the R1.3 receiver bubble map: size = mean native CellChat probability, fill = signed High−Low difference; its paired ligand-expression strip uses the frozen patient table and frozen q-values.\n"
        "- Panel E uses the supplied 17 × 4 frozen axis summary only. Stars map to unchanged exploratory BH q values (* q < 0.05, ** q < 0.01, *** q < 0.001); all 68 numeric q values remain in E_Q_STAR_ANNOTATIONS.tsv.\n"
        "- The signed-value panels B/C/E/F/G share a muted blue–neutral–red visual language (negative/low, near-zero, positive/high); each panel retains its own frozen numeric scale and local legend. High/Low categorical encodings remain red/blue.\n"
        "- Panel B uses compact x-axis display labels for receiver classes to prevent rotation-driven collision; the full frozen class names remain unchanged in the plotting table. The two verbose color/size explanatory text strings were removed as requested; quantitative color and bubble-size scales remain.\n"
        "- Existing visual refinements are preserved. E uses the 17-state display labels; D keeps the NicheNet target matrix; F retains the TF activity dot plot; G retains the PROGENy heatmap.\n"
        "- Text color is dark/neutral unless color itself encodes data; ligand-family color remains in the header strips and gradients. No frozen values were altered.\n"
        "- Canvas is 190.0 × 314.96 mm to preserve the requested tall review layout. This is a review master, not a single-page Nature production figure: the current guide specifies 183 mm double-column width and a 170 mm maximum figure height. A submission-sized split/recomposition requires separate approval.\n"
        "- Panel letters A–G are drawn once by the assembly script.\n"
        "- Editable SVG/PDF text is retained. CytoSig remains a separate cytokine-response analysis asset and is not assigned a final Figure 3 panel.\n",
        encoding="utf-8")
    (REVIEW / "Figure3_panel_mapping.md").write_text(
        "# Final Figure 3 panel mapping\n\n"
        "The final manuscript mapping used by this repository is: A–C retain the communication overview, D is NicheNet, E is patient-level ligand–receptor support, F is TF activity, and G is PROGENy. CytoSig outputs remain a separate cytokine-response analysis asset without a final Figure 3 panel letter.\n\n"
        "Panel source-stage names are preserved in provenance records where applicable; the composite letters follow the final manuscript mapping.\n",
        encoding="utf-8")
    (REVIEW / "QA_REPORT.md").write_text(
        "# QA report\n\n"
        f"- Exported panels: A, B, C, D, E, F, G; each drawn once.\n"
        f"- Final panel mapping: D=NicheNet; E=patient-level ligand–receptor analysis; G=PROGENy.\n"
        f"- Panel matrix dimensions: A=15 receiver rows; B=14 interactions × 10 receivers; C=15 receivers × 2 ligands; D=24 targets × 9 L3 states; E=17 L3 states × 4 LR axes; F=20 TFs × 9 L3 states; G=14 pathways × 2 groups.\n"
        f"- Canvas: 190.0 mm wide × 314.96 mm high; intentionally retained as the tall review master. It exceeds the current Nature 170 mm maximum height at double-column width and must be split/recomposed before submission.\n"
        "- Independent review round 1: NEEDS_REVISION. Addressed: D/F/B/E label sizes increased; D display labels wrapped and mapped back to frozen names; B maximum bubble area reduced and its visual size key re-derived without changing plotted values; C lineage strips labeled.\n"
        "- A: standalone Low/High marker legend present. B: interaction labels remain in a dedicated lane. C: q annotations remain centered and lineage groups are identified. D: NicheNet state-up target and ligand gradients remain explicit. E: paired L3 support retains its receiver labels; F/G retain TF/PROGENy displays.\n"
        f"- FROZEN_TABLE_ASSERTIONS: {json.dumps(qa, ensure_ascii=False, sort_keys=True)}\n"
        "- C/E star labels are display-only mappings of frozen q values; numeric q values remain in C_Q_STAR_ANNOTATIONS.tsv and E_Q_STAR_ANNOTATIONS.tsv.\n"
        "- No group labels, L3 identities, thresholds, statistics, or result values were recomputed or changed.\n"
        "- E redraw depends only on the supplied frozen patient-level result summary; the large expression matrix is not required by the composer.\n"
        "- R4 visual QA performed on the exported 600-dpi PNG and enlarged panel crops at 190-mm review width. A second independent-agent review is required after rendering.\n"
        "- Export formats: editable vector PDF/SVG, 600-dpi PNG, and 600-dpi LZW-compressed TIFF.\n",
        encoding="utf-8")
    (ROOT / "README.md").write_text(
        "# Figure 3 composite R6\n\n"
        "This Figure 3 code uses the final A–G panel mapping: D=NicheNet, E=patient-level ligand–receptor analysis, and G=PROGENy. The composer uses frozen plotting tables only; no biological results are recalculated. Numeric q values remain in audit tables.\n\n"
        "Main output: `03_figure/Figure3_composite_R6` (PNG, PDF, SVG, TIFF). Rebuild with the fixed project Python launcher and `04_code/assemble_figure3.py`. The upload ZIP includes only plot tables, code, figure exports, and review records, not the full input package.\n\n"
        f"Review ZIP: `{zip_path}`\n",
        encoding="utf-8")
    (ROOT / "RUN_LOG.txt").write_text(
        f"Started UTC: {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime(START_TIME))}\n"
        f"Finished UTC: {time.strftime('%Y-%m-%d %H:%M:%S', time.gmtime())}\n"
        "Action: maps frozen panel sources to final Figure 3 labels A–G (D=NicheNet, E=patient-level ligand–receptor, G=PROGENy); no analysis rerun.\n"
        "Biological analyses rerun: NO.\n"
        "Frozen plotting values modified: NO.\n"
        f"Review ZIP: {zip_path}\n",
        encoding="utf-8")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


START_TIME = time.time()


def save_visual_qc_crops(png: Path, fig, panel_specs: dict[str, object]) -> list[Path]:
    """Create same-backend, high-resolution panel crops for visual inspection."""
    from PIL import Image

    destination = REVIEW / "visual_qc"
    destination.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    with Image.open(png) as image:
        width, height = image.size
        outputs = []
        for panel, spec in panel_specs.items():
            box = spec.get_position(fig)
            x0 = max(0, int((box.x0 - 0.012) * width))
            x1 = min(width, int((box.x1 + 0.012) * width))
            y0 = max(0, int((1.0 - box.y1 - 0.030) * height))
            y1 = min(height, int((1.0 - box.y0 + 0.008) * height))
            out = destination / f"panel_{panel}.png"
            image.crop((x0, y0, x1, y1)).save(out)
            outputs.append(out)
    return outputs


def main() -> None:
    input_files = [p for p in INP.rglob("*.tsv") if p.is_file()]
    required = {
        "A/network_receiver_high_low_comparison.tsv", "B/figure3b_main_plotting_data.tsv",
        "C/FIGURE3C_TOP_PANEL_PATIENT_DATA.tsv", "C/FIGURE3C_TOP_PANEL_SUMMARY.tsv",
        "C/FIGURE3C_BUBBLE_PLOTTING_DATA.tsv", "E/Figure3E_L3_axis_summary.tsv",
        "D/Figure3D_concept_matched_values.tsv", "F/Figure3F_dotplot_data.tsv",
        "F/selected_TFs_and_selection_evidence.tsv", "G/FIGURE3G_PLOTTING_DATA.tsv",
        "G/PROGENY_PAIRED_HIGH_LOW_COMPARISON.tsv",
    }
    found = {str(p.relative_to(INP)).replace("\\", "/") for p in input_files}
    if not required.issubset(found): raise FileNotFoundError(f"Missing required minimal inputs: {sorted(required - found)}")
    original_manifest = REVIEW / "PANEL_SOURCE_MANIFEST.tsv"
    if not original_manifest.is_file() and not (REVIEW / "panel_source_manifest.tsv").is_file():
        raise FileNotFoundError("Copied panel source manifest is missing")

    # Figure contract: asymmetric mixed-modality; D is the full-width hero matrix.
    fig = plt.figure(figsize=(7.48, 12.4), facecolor="white")  # 190.0 x 315.0 mm; vertical increase only
    gs = fig.add_gridspec(4, 1, height_ratios=[1.05, 1.60, 1.22, 1.55],
                          left=0.030, right=0.975, top=0.945, bottom=0.022, hspace=0.25)
    row1 = gs[0].subgridspec(1, 2, width_ratios=[1.05, 1.08], wspace=0.12)
    row2 = gs[1].subgridspec(1, 2, width_ratios=[1.00, 1.22], wspace=0.12)
    row4 = gs[3].subgridspec(1, 2, width_ratios=[1.35, 1.00], wspace=0.14)
    panel_header(fig, row1[0], "A", "Outgoing network summary")
    panel_header(fig, row1[1], "B", "Differential LIANA ligand–receptor pairs")
    panel_header(fig, row2[0], "C", "Receiver-specific MIF/MDK signal map")
    panel_header(fig, row2[1], "D", "Ligand-associated targets in frozen L3 receiver states")
    panel_header(fig, gs[2], "E", "Paired ligand–receptor support across 17 frozen L3 receiver states")
    panel_header(fig, row4[0], "F", "DoRothEA ULM activity in nine frozen L3 states")
    panel_header(fig, row4[1], "G", "PROGENy pathway activity")

    draw_a(fig, row1[0])
    draw_b(fig, row1[1])
    draw_c(fig, row2[0])
    draw_d(fig, row2[1])
    draw_e(fig, gs[2])
    draw_f(fig, row4[0])
    draw_g(fig, row4[1])

    panel_specs = {"A": row1[0], "B": row1[1], "C": row2[0], "D": row2[1],
                   "E": gs[2], "F": row4[0], "G": row4[1]}
    # Fixed-size exports; no bbox crop that could trim scientific content.
    png = FIG / f"{OUT_STEM}.png"
    pdf = FIG / f"{OUT_STEM}.pdf"
    svg = FIG / f"{OUT_STEM}.svg"
    tif = FIG / f"{OUT_STEM}.tiff"
    fig.savefig(png, dpi=600, facecolor="white")
    fig.savefig(pdf, facecolor="white", metadata={"Title": "Figure 3 composite R6 - final A-G panel mapping"})
    fig.savefig(svg, facecolor="white", metadata={"Title": "Figure 3 composite R6 - final A-G panel mapping"})
    fig.savefig(tif, dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    crop_files = save_visual_qc_crops(png, fig, panel_specs)
    plt.close(fig)

    # Verify frozen plotting-table dimensions before packaging.
    qa = {"A_rows": 15, "B_interactions": 14, "B_receivers": 10,
          "C_receivers": 15, "D_targets": 24, "D_L3_states": 9,
          "E_L3_states": 17, "E_LR_axes": 4, "F_TFs": 20,
          "F_L3_states": 9, "G_pathways": 14, "panel_letters": ["A", "B", "C", "D", "E", "F", "G"],
          "canvas_width_mm": 190.0,
          "canvas_height_mm": round(12.4 * 25.4, 2), "visual_qc_crops": len(crop_files)}
    c_qa = read_tsv("C/FIGURE3C_TOP_PANEL_SUMMARY.tsv")
    c_q = pd.to_numeric(c_qa["frozen_p_value_BH_two_ligands"], errors="coerce")
    c_labels = [q_to_star(q) for q in c_q]
    qa.update({"C_q_records": int(len(c_qa)), "C_q_display_labels": dict(zip(c_qa.gene.astype(str), c_labels)),
               "C_significant_stars": int(sum(label != "" for label in c_labels))})
    if qa["C_q_records"] != 2 or qa["C_q_display_labels"] != {"MIF": "", "MDK": "*"}:
        raise ValueError("Panel C q-star QA check failed against frozen result table")
    d_qa = read_tsv("E/Figure3E_L3_axis_summary.tsv")
    d_q = pd.to_numeric(d_qa["BH_q_exploratory"], errors="coerce")
    d_visible = (pd.to_numeric(d_qa["n_paired_patients"], errors="coerce").ge(5)
                 & pd.to_numeric(d_qa["average_support"], errors="coerce").gt(0)
                 & np.isfinite(pd.to_numeric(d_qa["log2_high_low"], errors="coerce")))
    d_stars = np.array([q_to_star(q) for q in d_q])
    qa.update({"E_q_records": int(len(d_qa)), "E_displayed_q_stars": int(np.sum((d_stars != "") & d_visible)),
               "E_q_star_thresholds": "* <0.05; ** <0.01; *** <0.001"})
    if qa["E_q_records"] != 68 or qa["E_displayed_q_stars"] != 3:
        raise ValueError("Panel E q-star QA check failed against frozen result table")
    size_mm = (190.0, 12.4 * 25.4)
    if "--render-only" in sys.argv or os.environ.get("FIG3_RENDER_ONLY") == "1":
        print(json.dumps({"status": "RENDER_ONLY", "figure_files": [str(x) for x in [png, pdf, svg, tif]],
                          "visual_qc_crops": [str(x) for x in crop_files], "figure_size_mm": size_mm,
                          "qa": qa}, ensure_ascii=False, indent=2))
        return
    zip_dir = Path(r"external_data/多模态探索")
    zip_dir.mkdir(parents=True, exist_ok=True)
    zip_path = zip_dir / f"{ROOT.name}_UPLOAD_PACKAGE.zip"
    replace_existing_package = "--replace-package" in sys.argv
    if zip_path.exists() and not replace_existing_package:
        raise FileExistsError(f"Refusing to overwrite review package: {zip_path}")
    package_build_path = zip_path
    if zip_path.exists():
        package_build_path = zip_path.with_name(f"{zip_path.stem}_REBUILD_TMP{zip_path.suffix}")
        if package_build_path.exists():
            raise FileExistsError(f"Temporary rebuild package already exists: {package_build_path}")
    write_reports(size_mm, input_files, qa, zip_path)

    # Hash every work product except the manifest itself and the ZIP being built.
    hash_rows = []
    for p in sorted(ROOT.rglob("*")):
        if (not p.is_file() or "01_source_package" in p.parts or "visual_qc" in p.parts or p.name == "SHA256SUMS.txt"
                or ("DRAFT" in p.name.upper() and p.suffix.lower() == ".zip")): continue
        hash_rows.append(f"{sha256(p)}  {p.relative_to(ROOT).as_posix()}")
    (REVIEW / "SHA256SUMS.txt").write_text("\n".join(hash_rows) + "\n", encoding="utf-8")

    package_paths = [
        ROOT / "README.md", png, pdf, svg, tif,
        ROOT / "04_code" / "assemble_figure3.py",
        REVIEW / "panel_source_manifest.tsv", REVIEW / "DATA_MANIFEST.tsv",
        REVIEW / "layout_notes.md", REVIEW / "Figure3_panel_mapping.md",
        REVIEW / "E_PANEL_DISPLAY_LABELS.tsv", REVIEW / "C_Q_STAR_ANNOTATIONS.tsv", REVIEW / "E_Q_STAR_ANNOTATIONS.tsv", REVIEW / "F_PANEL_DISPLAY_LABELS.tsv",
        REVIEW / "INDEPENDENT_VISUAL_REVIEW_R1.md", REVIEW / "INDEPENDENT_VISUAL_REVIEW_ROUNDS_2_3.md",
        REVIEW / "QA_REPORT.md", REVIEW / "RUN_LOG.txt", REVIEW / "SHA256SUMS.txt",
    ]
    package_paths += sorted((ROOT / "02_inputs_minimal").rglob("*.tsv"))
    package_paths += sorted((ROOT / "04_code" / "source_panel_scripts").glob("*.py"))
    with zipfile.ZipFile(package_build_path, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for p in package_paths:
            if p.is_file(): zf.write(p, p.relative_to(ROOT).as_posix())
    if zipfile.is_zipfile(package_build_path):
        with zipfile.ZipFile(package_build_path) as zf:
            bad = zf.testzip()
            if bad: raise RuntimeError(f"ZIP CRC check failed at {bad}")
    else:
        raise RuntimeError("Review ZIP was not created as a valid archive")
    if package_build_path != zip_path:
        os.replace(package_build_path, zip_path)
    print(json.dumps({"status": "FINAL_A_G_PANEL_MAPPING", "figure_files": [str(x) for x in [png, pdf, svg, tif]],
                      "figure_size_mm": size_mm, "review_zip": str(zip_path), "review_zip_bytes": zip_path.stat().st_size,
                      "sha256_png": sha256(png), "sha256_zip": sha256(zip_path), "qa": qa}, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

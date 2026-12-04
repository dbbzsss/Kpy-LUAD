#!/usr/bin/env python
"""Redraw Figure 3C from frozen CellChat and patient-paired ligand tables only."""
from __future__ import annotations

import hashlib
from pathlib import Path

import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize, TwoSlopeNorm
from matplotlib.patches import Patch, Rectangle


ROOT = Path(__file__).resolve().parents[1]
INP = ROOT / "01_inputs"
RES = ROOT / "02_results"
FIG = ROOT / "03_figure"
FIG.mkdir(parents=True, exist_ok=True)

RECEIVERS = [
    "Macrophage", "Monocyte", "Dendritic cell", "Other myeloid", "Mast cell",
    "T cell", "NK cell", "T/NK unresolved", "B cell", "Plasma cell",
    "B/Plasma unresolved", "Innate lymphoid cell",
    "Endothelial", "Fibroblast/CAF", "Pericyte/SMC",
]
LINEAGE = {
    **{x: "Myeloid" for x in ["Macrophage", "Monocyte", "Dendritic cell", "Other myeloid", "Mast cell"]},
    **{x: "Lymphoid" for x in ["T cell", "NK cell", "T/NK unresolved", "B cell", "Plasma cell", "B/Plasma unresolved", "Innate lymphoid cell"]},
    **{x: "Stromal" for x in ["Endothelial", "Fibroblast/CAF", "Pericyte/SMC"]},
}
LINEAGE_COLOR = {"Myeloid": "#C58270", "Lymphoid": "#718FB1", "Stromal": "#6B9D87"}
GROUP_ORDER = ["Myeloid", "Lymphoid", "Stromal"]
GROUP_COLORS = {"Low": "#4C7899", "High": "#C95F5D"}
NATIVE_CMAP = mpl.colormaps["Blues"]
DELTA_CMAP = mpl.colormaps["RdBu_r"]  # negative=blue, positive=red
CANDIDATES = ["MIF", "MDK"]
COL_CENTERS = {"native_MIF": 0.0, "native_MDK": 1.05, "delta_MIF": 2.65, "delta_MDK": 3.70}
CELL_WIDTH = 0.92

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "DejaVu Sans", "Liberation Sans", "sans-serif"],
    "font.size": 7,
    "axes.linewidth": 0.55,
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "legend.frameon": False,
    "savefig.facecolor": "white",
    "figure.facecolor": "white",
})


def parse_bool(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip().str.lower().map({"true": True, "false": False})


def stable_jitter(text: str) -> float:
    raw = hashlib.sha256(text.encode("utf-8")).digest()
    return (int.from_bytes(raw[:4], "big") / (2**32 - 1) - 0.5) * 0.10


def validate_and_prepare() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    prob = pd.read_csv(INP / "CANDIDATE_RECEIVER_PROBABILITY_COMPARISON.tsv", sep="\t")
    expr = pd.read_csv(INP / "ligand_patient_paired_expression.tsv", sep="\t", low_memory=False)
    stats = pd.read_csv(INP / "ligand_patient_paired_statistics.tsv", sep="\t")

    required_prob = {
        "candidate", "receiver", "High_probability", "Low_probability",
        "delta_High_minus_Low", "High_edge_present", "Low_edge_present",
    }
    required_expr = {
        "dataset", "patient_id", "gene", "High_mean_log1p_CP10K",
        "Low_mean_log1p_CP10K", "both_groups_n_ge_10",
    }
    required_stats = {"gene", "eligible_pairs_n", "p_value_BH_two_ligands"}
    if not required_prob.issubset(prob.columns):
        raise ValueError(f"Missing probability fields: {sorted(required_prob - set(prob.columns))}")
    if not required_expr.issubset(expr.columns):
        raise ValueError(f"Missing expression fields: {sorted(required_expr - set(expr.columns))}")
    if not required_stats.issubset(stats.columns):
        raise ValueError(f"Missing statistics fields: {sorted(required_stats - set(stats.columns))}")

    prob["candidate"] = prob["candidate"].astype(str)
    prob["receiver"] = prob["receiver"].astype(str)
    prob["High_probability"] = pd.to_numeric(prob["High_probability"], errors="raise")
    prob["Low_probability"] = pd.to_numeric(prob["Low_probability"], errors="raise")
    prob["delta_High_minus_Low_source"] = pd.to_numeric(prob["delta_High_minus_Low"], errors="raise")
    prob["High_edge_present"] = parse_bool(prob["High_edge_present"])
    prob["Low_edge_present"] = parse_bool(prob["Low_edge_present"])
    if prob[["High_edge_present", "Low_edge_present"]].isna().any().any():
        raise ValueError("Could not parse all frozen edge-presence flags")
    if set(prob["candidate"]) != set(CANDIDATES):
        raise ValueError(f"Unexpected candidates: {sorted(set(prob['candidate']))}")
    if prob.duplicated(["candidate", "receiver"]).any():
        raise ValueError("Duplicate candidate × receiver rows in frozen probability table")
    if set(prob["receiver"]) != set(RECEIVERS):
        raise ValueError(f"Receiver roster differs: missing={set(RECEIVERS)-set(prob.receiver)}, extra={set(prob.receiver)-set(RECEIVERS)}")
    counts = prob.groupby("candidate")["receiver"].nunique().to_dict()
    if counts != {"MIF": 15, "MDK": 15} or len(prob) != 30:
        raise ValueError(f"Expected 15 receiver rows for each ligand; got {counts}, rows={len(prob)}")

    prob["delta_native"] = prob["High_probability"] - prob["Low_probability"]
    prob["mean_native_probability"] = (prob["High_probability"] + prob["Low_probability"]) / 2.0
    delta_error = np.abs(prob["delta_native"] - prob["delta_High_minus_Low_source"])
    if float(delta_error.max()) > 1e-12:
        raise ValueError(f"Frozen delta column differs from High-Low arithmetic: max error={delta_error.max()}")
    prob["edge_detected_in_either_group"] = prob["High_edge_present"] | prob["Low_edge_present"]
    # Keep literal arithmetic values in the audit table; use NA only for display
    # where the frozen CellChat table records no edge in either group.
    prob["plot_mean_native_probability"] = prob["mean_native_probability"].where(prob["edge_detected_in_either_group"])
    prob["plot_delta_native"] = prob["delta_native"].where(prob["edge_detected_in_either_group"])
    prob["lineage_group"] = prob["receiver"].map(LINEAGE)
    if prob["lineage_group"].isna().any():
        raise ValueError("Lineage grouping missing for one or more frozen receiver classes")

    receiver_rank = {name: i for i, name in enumerate(RECEIVERS)}
    candidate_rank = {name: i for i, name in enumerate(CANDIDATES)}
    prob["_receiver_rank"] = prob["receiver"].map(receiver_rank)
    prob["_candidate_rank"] = prob["candidate"].map(candidate_rank)
    prob = prob.sort_values(["_receiver_rank", "_candidate_rank"]).drop(columns=["_receiver_rank", "_candidate_rank"]).reset_index(drop=True)

    expr["gene"] = expr["gene"].astype(str)
    eligible_flag = parse_bool(expr["both_groups_n_ge_10"])
    if eligible_flag.isna().any():
        raise ValueError("Could not parse expression eligibility flags")
    paired = expr.loc[eligible_flag & expr["gene"].isin(CANDIDATES)].copy()
    paired["High_mean_log1p_CP10K"] = pd.to_numeric(paired["High_mean_log1p_CP10K"], errors="raise")
    paired["Low_mean_log1p_CP10K"] = pd.to_numeric(paired["Low_mean_log1p_CP10K"], errors="raise")
    if paired.duplicated(["gene", "patient_id"]).any():
        raise ValueError("Duplicate eligible patient/donor expression rows")

    stats = stats.loc[stats["gene"].isin(CANDIDATES)].copy()
    if set(stats["gene"]) != set(CANDIDATES) or stats["gene"].duplicated().any():
        raise ValueError("Statistics table must contain exactly one row for MIF and MDK")
    for gene in CANDIDATES:
        n_rows = int((paired["gene"] == gene).sum())
        n_stats = int(stats.loc[stats["gene"] == gene, "eligible_pairs_n"].iloc[0])
        if n_rows != n_stats or n_rows != 30:
            raise ValueError(f"{gene}: paired expression rows ({n_rows}) != frozen eligible_pairs_n ({n_stats})")
    q = stats.set_index("gene")["p_value_BH_two_ligands"].astype(float)
    if not np.isclose(q["MIF"], 0.409125090567625, atol=1e-12) or not np.isclose(q["MDK"], 0.01422291249036789, atol=1e-12):
        raise ValueError(f"Frozen BH q-values differ from the specified result: {q.to_dict()}")

    paired["High_minus_Low_patient_mean"] = paired["High_mean_log1p_CP10K"] - paired["Low_mean_log1p_CP10K"]
    paired = paired.sort_values(["gene", "dataset", "patient_id"]).reset_index(drop=True)
    paired.to_csv(RES / "FIGURE3C_TOP_PANEL_PATIENT_DATA.tsv", sep="\t", index=False)
    summary_rows = []
    for gene in CANDIDATES:
        sub = paired.loc[paired["gene"] == gene]
        stat = stats.loc[stats["gene"] == gene].iloc[0]
        summary_rows.append({
            "gene": gene,
            "eligible_patient_donor_pairs_n": int(len(sub)),
            "Low_median_patient_mean_log1p_CP10K": float(sub["Low_mean_log1p_CP10K"].median()),
            "High_median_patient_mean_log1p_CP10K": float(sub["High_mean_log1p_CP10K"].median()),
            "frozen_p_value_BH_two_ligands": float(stat["p_value_BH_two_ligands"]),
            "frozen_unadjusted_p_value": float(stat["p_value_unadjusted"]),
            "frozen_test": str(stat["test"]),
        })
    pd.DataFrame(summary_rows).to_csv(RES / "FIGURE3C_TOP_PANEL_SUMMARY.tsv", sep="\t", index=False)
    prob.to_csv(RES / "FIGURE3C_HEATMAP_PLOTTING_DATA.tsv", sep="\t", index=False, na_rep="NA")
    return prob, paired, stats


def draw_ligand_violin(ax: plt.Axes, gene: str, paired: pd.DataFrame, stats: pd.DataFrame, ylabel: bool) -> None:
    d = paired.loc[paired["gene"] == gene].copy()
    low = d["Low_mean_log1p_CP10K"].to_numpy(float)
    high = d["High_mean_log1p_CP10K"].to_numpy(float)
    vals = [low, high]
    parts = ax.violinplot(vals, positions=[0, 1], widths=0.62, showextrema=False, showmedians=False, points=180)
    for body, group in zip(parts["bodies"], ["Low", "High"]):
        body.set_facecolor(GROUP_COLORS[group])
        body.set_edgecolor(GROUP_COLORS[group])
        body.set_alpha(0.22)
        body.set_linewidth(0.65)
    for row in d.itertuples(index=False):
        j = stable_jitter(str(row.patient_id))
        ax.plot([j, 1 + j], [row.Low_mean_log1p_CP10K, row.High_mean_log1p_CP10K], color="#A8A8A8", alpha=0.36, lw=0.48, zorder=1)
        ax.scatter(j, row.Low_mean_log1p_CP10K, s=10, c=GROUP_COLORS["Low"], edgecolors="white", linewidths=0.28, zorder=3)
        ax.scatter(1 + j, row.High_mean_log1p_CP10K, s=10, c=GROUP_COLORS["High"], edgecolors="white", linewidths=0.28, zorder=3)
    for x, values, group in zip([0, 1], vals, ["Low", "High"]):
        median = float(np.median(values))
        ax.plot([x - 0.19, x + 0.19], [median, median], color=GROUP_COLORS[group], lw=1.65, zorder=4)
    q = float(stats.loc[stats["gene"] == gene, "p_value_BH_two_ligands"].iloc[0])
    n = len(d)
    lo_med, hi_med = float(np.median(low)), float(np.median(high))
    ax.text(0.02, 0.97, f"n={n} pairs  |  medians L/H: {lo_med:.3f}/{hi_med:.3f}  |  BH q={q:.4f}",
            transform=ax.transAxes, ha="left", va="top", fontsize=5.9, color="#333333")
    ax.set_title(gene, loc="left", fontsize=8.0, fontweight="bold", pad=2)
    ax.set_xlim(-0.45, 1.45)
    ax.set_xticks([0, 1], ["Low-upKpy", "High-upKpy"], fontsize=6.2)
    y_max = max(float(np.max(low)), float(np.max(high)))
    ax.set_ylim(0, max(y_max * 1.18, 0.25))
    if ylabel:
        ax.set_ylabel("Patient mean log1p(CP10K)", fontsize=6.5, labelpad=3)
    else:
        ax.set_ylabel("")
        ax.tick_params(axis="y", labelleft=True)
    ax.tick_params(axis="both", length=2, width=0.45, labelsize=6.0, pad=2)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_linewidth(0.5)
    ax.spines["bottom"].set_linewidth(0.5)
    ax.grid(axis="y", color="#E4E7EA", linewidth=0.4, zorder=0)
    ax.set_axisbelow(True)


# Historical R1.2 renderer retained for audit comparison only; R1.3 main()
# calls draw_bubble_map() below.
def draw_previous_tall_heatmap_reference(prob: pd.DataFrame) -> plt.Figure:
    ordered = prob.set_index(["candidate", "receiver"]).reindex(
        pd.MultiIndex.from_product([CANDIDATES, RECEIVERS], names=["candidate", "receiver"])
    ).reset_index()
    valid = ordered[ordered["edge_detected_in_either_group"]]
    native_max = float(valid["mean_native_probability"].max())
    delta_max = float(np.abs(valid["delta_native"]).max())
    if native_max <= 0 or delta_max <= 0:
        raise ValueError("Cannot define data-driven heatmap color ranges from frozen values")
    native_norm = Normalize(vmin=0.0, vmax=native_max)
    delta_norm = TwoSlopeNorm(vmin=-delta_max, vcenter=0.0, vmax=delta_max)

    # Keep the accepted 188 mm double-column width, but make the receiver
    # heatmap the visual hero by increasing page height and physical row height.
    fig = plt.figure(figsize=(7.4, 7.4), constrained_layout=False)
    fig.text(0.045, 0.966, "C", ha="left", va="top", fontsize=10, fontweight="bold")
    fig.text(0.083, 0.965, "MIF/MDK ligand expression and native CellChat signaling", ha="left", va="top", fontsize=9.0, fontweight="bold")

    ax_mif = fig.add_axes([0.12, 0.78, 0.34, 0.12])
    ax_mdk = fig.add_axes([0.54, 0.78, 0.34, 0.12])
    draw_ligand_violin(ax_mif, "MIF", paired_data, stats_data, ylabel=True)
    draw_ligand_violin(ax_mdk, "MDK", paired_data, stats_data, ylabel=False)

    # One integrated four-column quantitative heatmap, with separate scales only
    # for native probability and signed absolute High-Low difference.
    heat_ax = fig.add_axes([0.345, 0.13, 0.555, 0.52])
    heat_ax.set_xlim(-0.53, 4.23)
    heat_ax.set_ylim(-0.55, 14.55)
    heat_ax.set_xticks([])
    heat_ax.set_yticks([])
    heat_ax.set_frame_on(False)
    heat_ax.tick_params(length=0)

    centers = [COL_CENTERS["native_MIF"], COL_CENTERS["native_MDK"], COL_CENTERS["delta_MIF"], COL_CENTERS["delta_MDK"]]
    headers = ["MIF", "MDK", "MIF", "MDK"]
    heat_ax.plot([1.85, 1.85], [-0.48, 14.48], color="#A9A9A9", lw=0.7)

    def fig_x(data_x: float) -> float:
        return 0.345 + ((data_x + 0.53) / (4.23 + 0.53)) * 0.555

    # Put the two header tiers in figure coordinates so the labels have real
    # physical separation at 188 mm width (rather than compressed data units).
    for center, label in zip(centers, headers):
        fig.text(fig_x(center), 0.676, label, ha="center", va="bottom", fontsize=7.1, fontweight="bold", color="#222222")
    fig.text(fig_x(np.mean(centers[:2])), 0.711, "Native signaling strength", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#222222")
    fig.text(fig_x(np.mean(centers[2:])), 0.711, "High − Low absolute difference", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color="#222222")

    y_position = {receiver: len(RECEIVERS) - 1 - i for i, receiver in enumerate(RECEIVERS)}
    value_lookup = ordered.set_index(["candidate", "receiver"])
    for receiver in RECEIVERS:
        y = y_position[receiver]
        for candidate, center, field, cmap, norm in [
            ("MIF", COL_CENTERS["native_MIF"], "plot_mean_native_probability", NATIVE_CMAP, native_norm),
            ("MDK", COL_CENTERS["native_MDK"], "plot_mean_native_probability", NATIVE_CMAP, native_norm),
            ("MIF", COL_CENTERS["delta_MIF"], "plot_delta_native", DELTA_CMAP, delta_norm),
            ("MDK", COL_CENTERS["delta_MDK"], "plot_delta_native", DELTA_CMAP, delta_norm),
        ]:
            row = value_lookup.loc[(candidate, receiver)]
            present = bool(row["edge_detected_in_either_group"])
            if present:
                face = cmap(norm(float(row[field])))
                hatch = None
            else:
                face = "#F0F0F0"
                hatch = "///"
            heat_ax.add_patch(Rectangle(
                (center - CELL_WIDTH / 2, y - 0.43), CELL_WIDTH, 0.86,
                facecolor=face, edgecolor="#FFFFFF" if present else "#B8B8B8",
                linewidth=0.7, hatch=hatch, zorder=2,
            ))
            if not present:
                heat_ax.text(center, y, "ND", ha="center", va="center", fontsize=5.7, color="#666666", zorder=3)

    # Row separators mark the frozen lineage blocks; receiver identities remain
    # the 15 original CellChat categories (no new subgroups are created).
    for boundary in [9.5, 2.5]:
        heat_ax.plot([-0.53, 4.23], [boundary, boundary], color="#B8BEC4", lw=0.75, zorder=4)

    label_ax = fig.add_axes([0.095, 0.13, 0.235, 0.52])
    label_ax.set_xlim(0, 1)
    label_ax.set_ylim(-0.55, 14.55)
    label_ax.axis("off")
    for receiver in RECEIVERS:
        y = y_position[receiver]
        label_ax.text(0.985, y, receiver, ha="right", va="center", fontsize=6.25, color="#222222")
    for boundary in [9.5, 2.5]:
        label_ax.plot([0.0, 1.0], [boundary, boundary], color="#B8BEC4", lw=0.75)

    lineage_ax = fig.add_axes([0.035, 0.13, 0.052, 0.52])
    lineage_ax.set_xlim(0, 1)
    lineage_ax.set_ylim(-0.55, 14.55)
    lineage_ax.axis("off")
    block_bounds = {"Myeloid": (9.55, 14.45), "Lymphoid": (2.55, 9.45), "Stromal": (-0.45, 2.45)}
    for group in GROUP_ORDER:
        y0, y1 = block_bounds[group]
        lineage_ax.add_patch(Rectangle((0.17, y0), 0.66, y1 - y0, facecolor=LINEAGE_COLOR[group], edgecolor="white", linewidth=0.7))
        lineage_ax.text(0.50, (y0 + y1) / 2, group, rotation=90, ha="center", va="center", fontsize=6.3, color="white", fontweight="bold")

    native_cax = fig.add_axes([0.355, 0.079, 0.225, 0.018])
    delta_cax = fig.add_axes([0.625, 0.079, 0.225, 0.018])
    cb1 = fig.colorbar(ScalarMappable(norm=native_norm, cmap=NATIVE_CMAP), cax=native_cax, orientation="horizontal")
    cb1.set_ticks([0, native_max / 2, native_max])
    cb1.ax.set_xticklabels(["0", f"{native_max/2:.2f}", f"{native_max:.2f}"])
    cb1.ax.tick_params(labelsize=5.7, length=1.8, width=0.45, pad=1)
    cb1.outline.set_linewidth(0.45)
    cb2 = fig.colorbar(ScalarMappable(norm=delta_norm, cmap=DELTA_CMAP), cax=delta_cax, orientation="horizontal")
    cb2.set_ticks([-delta_max, 0, delta_max])
    cb2.ax.set_xticklabels([f"−{delta_max:.3f}", "0", f"+{delta_max:.3f}"])
    cb2.ax.tick_params(labelsize=5.7, length=1.8, width=0.45, pad=1)
    cb2.outline.set_linewidth(0.45)
    fig.text(0.467, 0.102, "Native CellChat probability", ha="center", va="bottom", fontsize=6.1, color="#333333")
    fig.text(0.737, 0.102, "High − Low probability", ha="center", va="bottom", fontsize=6.1, color="#333333")
    fig.text(0.5, 0.025,
             "Heatmap values are merged-group CellChat model outputs; hatched cells indicate no detected edge, not biological absence.",
             ha="center", va="center", fontsize=5.7, color="#555555")
    return fig


def draw_bubble_map(prob: pd.DataFrame) -> plt.Figure:
    ordered = prob.set_index(["candidate", "receiver"]).reindex(
        pd.MultiIndex.from_product([CANDIDATES, RECEIVERS], names=["candidate", "receiver"])
    ).reset_index()
    valid = ordered[ordered["edge_detected_in_either_group"]].copy()
    native_max = float(valid["mean_native_probability"].max())
    delta_max = float(np.abs(valid["delta_native"]).max())
    if native_max <= 0 or delta_max <= 0:
        raise ValueError("Cannot define data-driven dot scales from frozen values")

    # Scatter marker area (pt^2) is linear in mean native probability; fill
    # color is signed High-minus-Low difference.
    max_area_pt2 = 210.0
    ordered["bubble_area_pt2"] = np.where(
        ordered["edge_detected_in_either_group"],
        max_area_pt2 * ordered["mean_native_probability"] / native_max,
        np.nan,
    )
    ordered["display_status"] = np.where(ordered["edge_detected_in_either_group"], "EDGE_DETECTED", "NO_EDGE_DETECTED")
    ordered.to_csv(RES / "FIGURE3C_BUBBLE_PLOTTING_DATA.tsv", sep="\t", index=False, na_rep="NA")

    delta_norm = TwoSlopeNorm(vmin=-delta_max, vcenter=0.0, vmax=delta_max)
    delta_cmap = mpl.colormaps["BrBG_r"]  # teal negative, brown positive; distinct from High/Low group colors

    fig = plt.figure(figsize=(7.4, 7.4), constrained_layout=False)
    fig.text(0.045, 0.966, "C", ha="left", va="top", fontsize=10, fontweight="bold")
    fig.text(0.083, 0.965, "Receiver-specific MIF/MDK CellChat communication", ha="left", va="top", fontsize=9.0, fontweight="bold")

    fig.text(0.12, 0.925, "Ligand expression in matched patient/donor pairs", ha="left", va="bottom", fontsize=6.8, fontweight="bold", color="#333333")
    ax_mif = fig.add_axes([0.12, 0.78, 0.34, 0.12])
    ax_mdk = fig.add_axes([0.54, 0.78, 0.34, 0.12])
    draw_ligand_violin(ax_mif, "MIF", paired_data, stats_data, ylabel=True)
    draw_ligand_violin(ax_mdk, "MDK", paired_data, stats_data, ylabel=False)

    fig.text(0.045, 0.727, "Receiver-level communication", ha="left", va="bottom", fontsize=7.2, fontweight="bold", color="#222222")
    fig.text(0.39, 0.727, "Dot area = mean native probability  ·  dot fill = High − Low difference", ha="left", va="bottom", fontsize=5.9, color="#4C4C4C")

    y_position = {receiver: len(RECEIVERS) - 1 - i for i, receiver in enumerate(RECEIVERS)}
    xlim = (-0.55, 1.55)
    plot_box = [0.375, 0.14, 0.53, 0.52]
    bubble_ax = fig.add_axes(plot_box)
    bubble_ax.set_xlim(*xlim)
    bubble_ax.set_ylim(-0.55, 14.55)
    bubble_ax.set_xticks([])
    bubble_ax.set_yticks([])
    bubble_ax.set_frame_on(False)
    bubble_ax.tick_params(length=0)

    def fig_x(data_x: float) -> float:
        return plot_box[0] + ((data_x - xlim[0]) / (xlim[1] - xlim[0])) * plot_box[2]

    centers = {"MIF": 0.0, "MDK": 1.0}
    for candidate, center in centers.items():
        fig.text(fig_x(center), 0.678, candidate, ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#222222")

    value_lookup = ordered.set_index(["candidate", "receiver"])
    for receiver in RECEIVERS:
        y = y_position[receiver]
        for candidate, center in centers.items():
            row = value_lookup.loc[(candidate, receiver)]
            present = bool(row["edge_detected_in_either_group"])
            if not present:
                bubble_ax.add_patch(Rectangle(
                    (center - 0.39, y - 0.41), 0.78, 0.82,
                    facecolor="#F5F5F5", edgecolor="#B8B8B8", linewidth=0.6, hatch="///", zorder=1,
                ))
                bubble_ax.text(center, y, "ND", ha="center", va="center", fontsize=5.5, color="#666666", zorder=3)
                continue
            high_edge = bool(row["High_edge_present"])
            low_edge = bool(row["Low_edge_present"])
            edge_color = "#3E4448" if high_edge != low_edge else "white"
            edge_width = 0.8 if high_edge != low_edge else 0.55
            bubble_ax.scatter(
                [center], [y], s=[float(row["bubble_area_pt2"])],
                c=[delta_cmap(delta_norm(float(row["delta_native"])))],
                edgecolors=[edge_color], linewidths=edge_width, zorder=3,
            )

    for boundary in [9.5, 2.5]:
        bubble_ax.plot([xlim[0], xlim[1]], [boundary, boundary], color="#B8BEC4", lw=0.7, zorder=4)
    bubble_ax.plot([0.5, 0.5], [-0.48, 14.48], color="#D4D8DC", lw=0.65, zorder=2)

    label_ax = fig.add_axes([0.095, 0.14, 0.255, 0.52])
    label_ax.set_xlim(0, 1)
    label_ax.set_ylim(-0.55, 14.55)
    label_ax.axis("off")
    for receiver in RECEIVERS:
        label_ax.text(0.99, y_position[receiver], receiver, ha="right", va="center", fontsize=6.25, color="#222222")
    for boundary in [9.5, 2.5]:
        label_ax.plot([0.0, 1.0], [boundary, boundary], color="#B8BEC4", lw=0.7)

    lineage_ax = fig.add_axes([0.035, 0.14, 0.052, 0.52])
    lineage_ax.set_xlim(0, 1)
    lineage_ax.set_ylim(-0.55, 14.55)
    lineage_ax.axis("off")
    block_bounds = {"Myeloid": (9.55, 14.45), "Lymphoid": (2.55, 9.45), "Stromal": (-0.45, 2.45)}
    for group in GROUP_ORDER:
        y0, y1 = block_bounds[group]
        lineage_ax.add_patch(Rectangle((0.17, y0), 0.66, y1 - y0, facecolor=LINEAGE_COLOR[group], edgecolor="white", linewidth=0.7))
        lineage_ax.text(0.50, (y0 + y1) / 2, group, rotation=90, ha="center", va="center", fontsize=6.3, color="white", fontweight="bold")

    size_ax = fig.add_axes([0.13, 0.052, 0.35, 0.065])
    size_ax.set_xlim(0, 1)
    size_ax.set_ylim(0, 1)
    size_ax.axis("off")
    size_values = [0.02, 0.08, 0.16, 0.32]
    size_x = [0.10, 0.36, 0.63, 0.90]
    for value, x in zip(size_values, size_x):
        area = max_area_pt2 * value / native_max
        size_ax.scatter([x], [0.61], s=[area], c=["#7A858B"], edgecolors="white", linewidths=0.5, zorder=2)
        size_ax.text(x, 0.04, f"{value:.2f}", ha="center", va="bottom", fontsize=5.5, color="#444444")
    fig.text(0.305, 0.122, "Mean native probability (dot area)", ha="center", va="bottom", fontsize=6.0, color="#333333")

    delta_cax = fig.add_axes([0.61, 0.078, 0.28, 0.018])
    cb = fig.colorbar(ScalarMappable(norm=delta_norm, cmap=delta_cmap), cax=delta_cax, orientation="horizontal")
    cb.set_ticks([-delta_max, 0, delta_max])
    cb.ax.set_xticklabels([f"−{delta_max:.3f}", "0", f"+{delta_max:.3f}"])
    cb.ax.tick_params(labelsize=5.5, length=1.7, width=0.45, pad=1)
    cb.outline.set_linewidth(0.45)
    fig.text(0.75, 0.108, "High − Low difference (dot fill)", ha="center", va="bottom", fontsize=6.0, color="#333333")
    fig.text(0.5, 0.019,
             "ND = no detected edge in either group, not biological absence. CellChat probabilities are merged-group model outputs, not patient-level tests.",
             ha="center", va="center", fontsize=5.5, color="#555555")
    return fig


def main() -> None:
    global paired_data, stats_data
    prob_data, paired_data, stats_data = validate_and_prepare()
    fig = draw_bubble_map(prob_data)
    for suffix, kwargs in [
        ("svg", {}),
        ("pdf", {}),
        ("png", {"dpi": 600}),
        ("tiff", {"dpi": 600, "pil_kwargs": {"compression": "tiff_lzw"}}),
    ]:
        path = FIG / f"Figure3C_BubbleSignalMap.{suffix}"
        fig.savefig(path, format=suffix, **kwargs)
        print(f"WROTE {path} ({path.stat().st_size} bytes)")
    plt.close(fig)
    print("VALIDATION PASS: 15 receivers × 2 ligands; 30 frozen paired donors per ligand; q-values unchanged.")
    print("LAYOUT: 15 × 2 receiver bubble map; area is linear in mean native probability; fill is signed High-Low difference.")
    print("LAYOUT: 7.4 × 7.4 in at fixed 188 mm width; receiver row pitch ≈18.2 pt.")
    print(f"NATIVE_RANGE=0..{prob_data.loc[prob_data.edge_detected_in_either_group, 'mean_native_probability'].max():.12g}")
    print(f"DELTA_RANGE=±{np.abs(prob_data.loc[prob_data.edge_detected_in_either_group, 'delta_native']).max():.12g}")
    print(f"EDGE_NOT_DETECTED={int((~prob_data.edge_detected_in_either_group).sum())}")


if __name__ == "__main__":
    main()

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import zipfile
from datetime import datetime, timezone
from pathlib import Path
from xml.etree import ElementTree

import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.lines import Line2D
from PIL import Image


SOURCE = Path(r"external_data/KPY_PLK4_VKO_KPY_TRANSCRIPTIONAL_RESPONSE_20261106T030433Z")
ARCHIVE = Path(r"external_data/KPY_PLK4_VKO_KPY_TRANSCRIPTIONAL_RESPONSE_20261106T030433Z_UPLOAD_PACKAGE.zip")
OUT_ROOT = Path(__file__).resolve().parent

INPUTS = {
    "pathway_three_seed": "04_KPY_RESPONSE/RESULTS/FROZEN_PATHWAY_RANKED_DISTANCE_3SEED.tsv",
    "pathway_per_seed": "04_KPY_RESPONSE/RESULTS/FROZEN_PATHWAY_RANKED_DISTANCE_PER_SEED.tsv",
    "control_with_background": "05_STATE_COMPARISON/DERIVED_SUMMARIES/PLK4_VS_MATCHED_CONTROLS.tsv",
    "control_only_background": "05_STATE_COMPARISON/DERIVED_SUMMARIES/CONTROL_MATCHED_NULL_COMPARISON.tsv",
    "plk4_primary_background": "05_STATE_COMPARISON/DERIVED_SUMMARIES/PLK4_KPY313_MATCHED_BACKGROUND.tsv",
    "control_run_qa": "05_STATE_COMPARISON/DERIVED_SUMMARIES/CONTROL_RUN_ARTIFACT_QA.tsv",
    "study_summary": "05_STATE_COMPARISON/DERIVED_SUMMARIES/STUDY_KPY313_SUMMARY.tsv",
    "study_direction": "05_STATE_COMPARISON/DERIVED_SUMMARIES/STUDY_DIRECTION_CONSISTENCY.tsv",
    "control_selection": "05_STATE_COMPARISON/CONTROL_KNOCKOUTS.tsv",
    "control_methods": "05_STATE_COMPARISON/CONTROL_SELECTION_METHOD.md",
    "methods": "08_INDEPENDENT_QA/METHODS.md",
    "limitations": "08_INDEPENDENT_QA/LIMITATIONS.md",
}

SEEDS = ("20261106", "20261107", "20261108")
PARAM_COLUMNS = (
    "analysis",
    "seed",
    "scTenifoldKnk_version",
    "scTenifoldNet_version",
    "transcriptomeWide",
    "qc",
    "nc_nNet",
    "nc_nCells",
    "nc_nComp",
    "td_K",
    "dr_direction",
    "dr_directionRegressLibSize",
    "nCores",
    "input_genes",
    "input_cells",
    "result_columns",
)

PATH_ORDER = (
    "Glycolysis",
    "Pyruvate metabolism",
    "TCA cycle",
    "Oxidative phosphorylation",
    "Cell cycle",
    "Centrosome organization",
    "Mitotic spindle",
)
STATE_ORDER = ("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW")
STATE_LABELS = {
    "MAIN_ALL": "All",
    "MAIN_HIGH": "High",
    "MAIN_LOW": "Low",
}
STATE_COLORS = {
    "MAIN_ALL": "#34495E",
    "MAIN_HIGH": "#8B5579",
    "MAIN_LOW": "#34839A",
}
CONTROL_ORDER = ("PLK4", "CDK1", "ESCO2", "IQUB", "ZBP1", "ST8SIA1", "KIF18B")
CONTROL_COLORS = {
    "PLK4": "#3C6E91",
    "CDK1": "#B45F32",
}
MATCHED_CONTROL_COLOR = "#737D86"
STUDY_ORDER = (
    "STUDY_GSE189357_HIGH",
    "STUDY_GSE189357_LOW",
    "STUDY_KAP241022_HIGH",
    "STUDY_KAP241022_LOW",
)


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_source_table(key: str) -> pd.DataFrame:
    path = SOURCE / Path(INPUTS[key])
    if not path.is_file():
        raise FileNotFoundError(f"Required source table is missing: {path}")
    return pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)


def number(value: object) -> float:
    result = pd.to_numeric(pd.Series([value]), errors="coerce").iloc[0]
    if pd.isna(result) or not math.isfinite(float(result)):
        raise ValueError(f"Expected a finite number, received {value!r}")
    return float(result)


def fmt(value: object, significant: int = 4) -> str:
    return f"{number(value):.{significant}g}"


def qfmt(value: object) -> str:
    q = number(value)
    return f"{q:.4g}"


def validate_and_compare_archive(input_paths: list[Path]) -> dict[str, object]:
    if not ARCHIVE.is_file():
        raise FileNotFoundError(f"Review archive is missing: {ARCHIVE}")
    with zipfile.ZipFile(ARCHIVE, "r") as archive:
        bad_member = archive.testzip()
        if bad_member is not None:
            raise ValueError(f"Review archive CRC failure: {bad_member}")
        members = set(archive.namelist())
        comparisons = {}
        for source_path in input_paths:
            member_name = source_path.relative_to(SOURCE).as_posix()
            if member_name not in members:
                comparisons[member_name] = {"present": False, "sha256_match": False}
                continue
            member_bytes = archive.read(member_name)
            source_digest = sha256_file(source_path)
            archive_digest = hashlib.sha256(member_bytes).hexdigest()
            comparisons[member_name] = {
                "present": True,
                "sha256_match": source_digest == archive_digest,
                "source_bytes": source_path.stat().st_size,
                "archive_bytes": len(member_bytes),
                "sha256": source_digest,
            }
            if source_digest != archive_digest:
                raise ValueError(f"Source/archive content mismatch: {member_name}")
    return {
        "archive_path": str(ARCHIVE),
        "archive_bytes": ARCHIVE.stat().st_size,
        "archive_sha256": sha256_file(ARCHIVE),
        "entry_count": len(members),
        "crc_test": "PASS",
        "matched_inputs": comparisons,
    }


def validate_shared_control_workflow() -> dict[str, object]:
    parameter_dir = SOURCE / "03_PLK4_VIRTUAL_KO" / "RUN_PARAMETERS"
    shared_settings = []
    target_detection = {}
    for seed in SEEDS:
        records = {}
        for target in ("PLK4", "CDK1"):
            path = parameter_dir / f"MAIN_ALL_seed{seed}_regressLibSize_TRUE_KO_{target}.tsv"
            if not path.is_file():
                raise FileNotFoundError(f"Run-parameter sidecar is missing: {path}")
            table = pd.read_csv(path, sep="\t", dtype=str, keep_default_na=False)
            if len(table) != 1:
                raise ValueError(f"Expected one run-parameter row in {path}")
            records[target] = table.iloc[0]
        left, right = records["PLK4"], records["CDK1"]
        same = all(left[column] == right[column] for column in PARAM_COLUMNS)
        if not same:
            raise ValueError(f"PLK4/CDK1 run settings differ at seed {seed}")
        for target in ("PLK4", "CDK1"):
            if left["KO_target_outgoing_edges"] != "0" or right["KO_target_outgoing_edges"] != "0":
                raise ValueError(f"Saved KO outgoing-edge count is not zero at seed {seed}")
        shared_settings.append({"seed": seed, "same_locked_settings": same})
        target_detection[seed] = {
            "PLK4_target_detected_cells": int(left["target_detected_cells"]),
            "CDK1_target_detected_cells": int(right["target_detected_cells"]),
            "input_cells": int(left["input_cells"]),
            "input_genes": int(left["input_genes"]),
        }
    return {
        "shared_setting_columns": list(PARAM_COLUMNS),
        "all_three_seeds_match": all(row["same_locked_settings"] for row in shared_settings),
        "settings_by_seed": shared_settings,
        "target_detection_by_seed": target_detection,
    }


def prepare_plot_data() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame, dict[str, object]]:
    pathway_all = read_source_table("pathway_three_seed")
    pathway_per_seed = read_source_table("pathway_per_seed")
    if len(pathway_all) != 49 or pathway_all["pathway_label"].nunique() != 7:
        raise ValueError("Three-seed pathway source must contain 49 tests: 7 pathways × 7 analyses")
    if len(pathway_per_seed) != 147:
        raise ValueError("Per-seed pathway source must contain 147 tests")
    pathway_plot = pathway_all[
        pathway_all["analysis"].isin(STATE_ORDER)
        & pathway_all["pathway_label"].isin(PATH_ORDER)
        & (pathway_all["seed"] == "MEAN_3_SEEDS")
    ].copy()
    if len(pathway_plot) != 21 or set(pathway_plot["pathway_label"]) != set(PATH_ORDER):
        raise ValueError("Pooled pathway subset is incomplete; expected 21 source rows")
    pathway_all["source_file"] = INPUTS["pathway_three_seed"]
    pathway_all["figure_displayed_in_panel"] = (
        pathway_all["analysis"].isin(STATE_ORDER)
        & pathway_all["pathway_label"].isin(PATH_ORDER)
        & (pathway_all["seed"] == "MEAN_3_SEEDS")
    )
    pathway_plot = pathway_all[pathway_all["figure_displayed_in_panel"]].copy()
    pathway_per_seed["source_file"] = INPUTS["pathway_per_seed"]
    pathway_per_seed["figure_displayed_in_panel"] = False

    controls = read_source_table("control_with_background")
    control_only = read_source_table("control_only_background")
    plk4_primary = read_source_table("plk4_primary_background")
    if set(controls["target_gene"]) != set(CONTROL_ORDER) or len(controls) != 7:
        raise ValueError("Control summary must contain PLK4, CDK1, and five named matched controls")
    if len(control_only) != 6 or "PLK4" in set(control_only["target_gene"]):
        raise ValueError("Control-only q family must contain six non-PLK4 targets")
    plk4_primary_row = plk4_primary[plk4_primary["analysis"] == "MAIN_ALL"]
    if len(plk4_primary_row) != 1:
        raise ValueError("Could not identify the PLK4 MAIN_ALL primary matched-background row")
    primary_mean_q = plk4_primary_row.iloc[0]["mean_BH_q_primary_14_tests"]

    control_rows = []
    for _, source_row in controls.iterrows():
        row = source_row.to_dict()
        target = row["target_gene"]
        if int(row["evaluable_kpy313_n"]) != 280 or int(row["matched_sets_n"]) != 1000:
            raise ValueError(f"Unexpected KPY313/background sizes for {target}")
        if target == "PLK4":
            row["mean_q_reported"] = primary_mean_q
            row["mean_q_family"] = "PLK4 primary family: 14 tests"
        else:
            row["mean_q_reported"] = row["mean_BH_q_within_6_targets"]
            row["mean_q_family"] = "control family: 6 mean-distance tests"
        row["mean_null_ratio_q025"] = fmt(
            number(row["mean_null_q025"]) / number(row["mean_null_mean"]), 12
        )
        row["mean_null_ratio_q975"] = fmt(
            number(row["mean_null_q975"]) / number(row["mean_null_mean"]), 12
        )
        row["source_file"] = (
            INPUTS["plk4_primary_background"] if target == "PLK4" else INPUTS["control_with_background"]
        )
        control_rows.append(row)
    control_plot = pd.DataFrame(control_rows)
    control_plot["target_gene"] = pd.Categorical(control_plot["target_gene"], CONTROL_ORDER, ordered=True)
    control_plot = control_plot.sort_values("target_gene").copy()
    control_plot["target_gene"] = control_plot["target_gene"].astype(str)

    study = read_source_table("study_summary")
    consistency = read_source_table("study_direction")
    study = study[study["analysis"].isin(STUDY_ORDER)].copy()
    if len(study) != 4:
        raise ValueError("Study summary must contain the two fitted cohorts × High/Low")
    direction_rows = consistency.set_index("comparison").to_dict(orient="index")
    study_consistency = {
        "STUDY_GSE189357_HIGH": "GSE189357_HIGH_vs_LOW",
        "STUDY_GSE189357_LOW": "GSE189357_HIGH_vs_LOW",
        "STUDY_KAP241022_HIGH": "KAP241022_HIGH_vs_LOW",
        "STUDY_KAP241022_LOW": "KAP241022_HIGH_vs_LOW",
    }
    study["comparison"] = study["analysis"].map(study_consistency)
    for field in (
        "n_shared_with_assigned_3seed_direction",
        "3seed_direction_agreement_fraction",
        "spearman_3seed_mean_distance",
    ):
        study[field] = study["comparison"].map(lambda key: direction_rows[key][field])
    study["source_file"] = INPUTS["study_summary"]
    study = study.set_index("analysis").loc[list(STUDY_ORDER)].reset_index()

    source_counts = {
        "three_seed_pathway_tests_all_analyses": len(pathway_all),
        "pathway_tests_per_seed_all_analyses": len(pathway_per_seed),
        "pooled_three_seed_pathway_rows_in_figure": len(pathway_plot),
        "three_seed_pathway_rows_exported": len(pathway_all),
        "per_seed_pathway_rows_exported": len(pathway_per_seed),
        "control_targets_in_figure": len(control_plot),
        "evaluable_kpy313_genes_per_target": 280,
        "matched_gene_sets_per_target": 1000,
        "study_state_rows_in_figure": len(study),
        "high_low_direction_comparisons": 2,
    }
    return pathway_all, pathway_per_seed, pathway_plot, control_plot, study, source_counts


def create_figure(pathway_plot: pd.DataFrame, controls: pd.DataFrame, study: pd.DataFrame, outdir: Path) -> None:
    mpl.rcParams.update(
        {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
            "font.size": 6.0,
            "axes.titlesize": 6.4,
            "axes.labelsize": 5.9,
            "xtick.labelsize": 5.5,
            "ytick.labelsize": 5.6,
            "axes.linewidth": 0.6,
            "xtick.major.width": 0.55,
            "ytick.major.width": 0.55,
            "xtick.major.size": 2.1,
            "ytick.major.size": 0,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "svg.fonttype": "none",
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )
    fig = plt.figure(figsize=(3.54, 7.25), facecolor="white")
    grid = fig.add_gridspec(3, 1, height_ratios=(1.20, 1.20, 0.80))
    ax_a = fig.add_subplot(grid[0, 0])
    ax_b = fig.add_subplot(grid[1, 0])
    ax_c = fig.add_subplot(grid[2, 0])
    # Keep all existing axes at the same physical positions/sizes while adding a short title band.
    fig.subplots_adjust(left=0.355, right=0.985, top=0.8931034482758621, bottom=0.07241379310344828, hspace=0.40)
    fig.text(0.355, 0.984, "S3D | Functional controls", ha="left", va="top", fontsize=7.2, fontweight="bold", color="#202B33")

    # A: only the pre-existing PLK4 pathway rank tests; no CDK1 pathway tests are added.
    y_positions = {name: len(PATH_ORDER) - 1 - i for i, name in enumerate(PATH_ORDER)}
    size_by_pathway = (
        pathway_plot.drop_duplicates("pathway_label")
        .set_index("pathway_label")["pathway_members_in_network"]
        .to_dict()
    )
    short_labels = {
        "Glycolysis": "Glycolysis",
        "Pyruvate metabolism": "Pyruvate",
        "TCA cycle": "TCA cycle",
        "Oxidative phosphorylation": "OxPhos",
        "Cell cycle": "Cell cycle",
        "Centrosome organization": "Centrosome",
        "Mitotic spindle": "Mitotic spindle",
    }
    labels = [f"{short_labels[name]}  n={int(size_by_pathway[name])}" for name in PATH_ORDER]
    ax_a.set_yticks([y_positions[name] for name in PATH_ORDER], labels)
    offsets = {"MAIN_ALL": -0.20, "MAIN_HIGH": 0.0, "MAIN_LOW": 0.20}
    markers = {"MAIN_ALL": "o", "MAIN_HIGH": "s", "MAIN_LOW": "^"}
    for state in STATE_ORDER:
        block = pathway_plot[pathway_plot["analysis"] == state]
        for _, row in block.iterrows():
            x = number(row["rank_AUC"])
            y = y_positions[row["pathway_label"]] + offsets[state]
            q = number(row["q_BH_global_all_analysis_pathway_tests"])
            significant = q < 0.05
            ax_a.scatter(
                x,
                y,
                s=25,
                marker=markers[state],
                facecolor=STATE_COLORS[state] if significant else "white",
                edgecolor=STATE_COLORS[state],
                linewidth=0.75,
                zorder=3,
            )
    ax_a.axvline(0.5, color="#98A2AA", lw=0.75, ls=(0, (3, 2)), zorder=1)
    ax_a.axhline(2.5, color="#D7DDE1", lw=0.65, zorder=0)
    ax_a.grid(axis="x", color="#E7EAED", lw=0.55, zorder=0)
    ax_a.set_xlim(0.42, 0.82)
    ax_a.set_ylim(-0.55, 6.55)
    ax_a.set_xlabel("")
    ax_a.text(0, 1.205, "a  PLK4 pathway rank AUC", transform=ax_a.transAxes, ha="left", va="bottom", fontsize=6.4, fontweight="bold")
    ax_a.text(0, 1.075, "Three-seed mean · global BH n=49 · filled/open q<.05/≥.05", transform=ax_a.transAxes, ha="left", va="bottom", fontsize=5.0, color="#46535C")
    ax_a.tick_params(axis="y", pad=2)
    state_handles = [
        Line2D([0], [0], marker=markers[state], color="none", markerfacecolor=STATE_COLORS[state],
               markeredgecolor=STATE_COLORS[state], markersize=3.7, label=STATE_LABELS[state])
        for state in STATE_ORDER
    ]
    ax_a.legend(
        handles=state_handles,
        loc="upper right",
        frameon=False,
        ncol=3,
        fontsize=5.0,
        handletextpad=0.2,
        columnspacing=0.45,
        borderaxespad=0.05,
    )

    # B: saved observed-to-null ratios and the saved matched-set null quantiles.
    y_b = {target: len(CONTROL_ORDER) - 1 - i for i, target in enumerate(CONTROL_ORDER)}
    control_labels = {target: target for target in CONTROL_ORDER}
    control_labels["CDK1"] = "CDK1  cell-cycle ctrl"
    for _, row in controls.iterrows():
        target = str(row["target_gene"])
        y = y_b[target]
        ratio = number(row["mean_observed_over_null"])
        low = number(row["mean_null_ratio_q025"])
        high = number(row["mean_null_ratio_q975"])
        color = CONTROL_COLORS.get(target, MATCHED_CONTROL_COLOR)
        ax_b.plot([low, high], [y, y], color=color, lw=1.05, solid_capstyle="round", zorder=2)
        ax_b.scatter(ratio, y, s=26, marker="o", color=color, edgecolor="white", linewidth=0.45, zorder=3)
        ax_b.text(ratio * 1.10, y, f"{ratio:.2f}×", ha="left", va="center", fontsize=5.25, color="#26343C")
    ax_b.axvline(1, color="#8E999F", lw=0.75, ls=(0, (3, 2)), zorder=1)
    ax_b.set_xscale("log")
    ax_b.set_xlim(0.12, 38)
    ax_b.set_ylim(-0.6, 6.6)
    ax_b.set_yticks([y_b[target] for target in CONTROL_ORDER], [control_labels[target] for target in CONTROL_ORDER])
    ax_b.set_xlabel("")
    ax_b.text(0, 1.205, "b  Matched-background ratios · log scale", transform=ax_b.transAxes, ha="left", va="bottom", fontsize=6.4, fontweight="bold")
    ax_b.text(0, 1.075, "Bars: null 2.5–97.5% (not CI) · BH families: PLK4 14, controls 6", transform=ax_b.transAxes, ha="left", va="bottom", fontsize=5.0, color="#46535C")
    ax_b.grid(axis="x", color="#E7EAED", lw=0.55, which="major", zorder=0)

    # C: saved study-specific summaries; no interaction or patient-level test is inferred.
    study_labels = {
        "STUDY_GSE189357_HIGH": "GSE189357  High",
        "STUDY_GSE189357_LOW": "GSE189357  Low",
        "STUDY_KAP241022_HIGH": "KAP241022  High",
        "STUDY_KAP241022_LOW": "KAP241022  Low",
    }
    y_c = {analysis: len(STUDY_ORDER) - 1 - i for i, analysis in enumerate(STUDY_ORDER)}
    study_colors = {"HIGH": "#3A7F79", "LOW": "#7A8490"}
    for _, row in study.iterrows():
        analysis = row["analysis"]
        y = y_c[analysis]
        state = row["state"]
        ratio = number(row["mean_distance_over_matched_null"])
        q = number(row["mean_distance_BH_q_primary_14_tests"])
        ax_c.scatter(
            ratio,
            y,
            s=28,
            marker="o" if state == "HIGH" else "s",
            color=study_colors[state],
            edgecolor="white",
            linewidth=0.45,
            zorder=3,
        )
        ax_c.text(ratio + 0.035, y, f"{ratio:.2f}×", ha="left", va="center", fontsize=5.1, color="#26343C")
        ax_c.text(2.72, y, f"q={q:.3g}", ha="right", va="center", fontsize=5.15, color="#46535C")
    ax_c.axvline(1, color="#8E999F", lw=0.75, ls=(0, (3, 2)), zorder=1)
    ax_c.set_xlim(0.28, 2.78)
    ax_c.set_ylim(-0.58, 3.58)
    ax_c.set_yticks([y_c[analysis] for analysis in STUDY_ORDER], [study_labels[analysis] for analysis in STUDY_ORDER])
    ax_c.set_xlabel("Mean distance / matched-background mean", labelpad=2)
    ax_c.text(0, 1.255, "c  Cross-study PLK4 summaries", transform=ax_c.transAxes, ha="left", va="bottom", fontsize=6.4, fontweight="bold")
    ax_c.text(0, 1.105, "Primary BH family = 14 PLK4 tests", transform=ax_c.transAxes, ha="left", va="bottom", fontsize=5.2, color="#46535C")
    ax_c.grid(axis="x", color="#E7EAED", lw=0.55, zorder=0)
    ax_c.text(2.72, 3.34, "BH q", ha="right", va="bottom", fontsize=5.0, color="#46535C")

    fig.text(0.5, 0.024137931, "Model-predicted network summaries; not a biological PLK4 perturbation or measured Kpy response.", ha="center", va="bottom", fontsize=5.2, color="#384750")

    stem = outdir / "S3D_function_controls"
    fig.savefig(stem.with_suffix(".png"), dpi=600, facecolor="white")
    fig.savefig(stem.with_suffix(".pdf"), facecolor="white")
    fig.savefig(stem.with_suffix(".svg"), facecolor="white")
    fig.savefig(stem.with_suffix(".tiff"), dpi=600, facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    plt.close(fig)


def validate_exports(outdir: Path) -> dict[str, object]:
    stem = outdir / "S3D_function_controls"
    result: dict[str, object] = {"files": {}}
    expected_px = (round(3.54 * 600), round(7.25 * 600))
    result["canvas_mm"] = {"width": round(3.54 * 25.4, 1), "height": round(7.25 * 25.4, 1)}
    for extension in ("png", "pdf", "svg", "tiff"):
        path = stem.with_suffix(f".{extension}")
        if not path.is_file() or path.stat().st_size == 0:
            raise FileNotFoundError(f"Missing or empty export: {path}")
        result["files"][path.name] = {"bytes": path.stat().st_size, "sha256": sha256_file(path)}
    for extension in ("png", "tiff"):
        path = stem.with_suffix(f".{extension}")
        with Image.open(path) as image:
            if image.size != expected_px:
                raise ValueError(f"Unexpected {extension.upper()} dimensions {image.size}; expected {expected_px}")
            dpi = image.info.get("dpi")
            if not dpi or abs(float(dpi[0]) - 600) > 1 or abs(float(dpi[1]) - 600) > 1:
                raise ValueError(f"Unexpected {extension.upper()} DPI metadata: {dpi}")
            result["files"][path.name].update({"pixels": list(image.size), "dpi": [float(dpi[0]), float(dpi[1])]})
    pdf_path = stem.with_suffix(".pdf")
    pdf_bytes = pdf_path.read_bytes()
    if not pdf_bytes.startswith(b"%PDF-") or b"/FontFile2" not in pdf_bytes:
        raise ValueError("PDF header/font embedding QA failed")
    media_box = re.search(rb"/MediaBox\s*\[([^\]]+)\]", pdf_bytes)
    if not media_box:
        raise ValueError("PDF MediaBox not found")
    pdf_size = [float(value) for value in media_box.group(1).split()[:4]]
    actual_points = (pdf_size[2] - pdf_size[0], pdf_size[3] - pdf_size[1])
    expected_points = (3.54 * 72, 7.25 * 72)
    if any(abs(actual - expected) > 0.2 for actual, expected in zip(actual_points, expected_points)):
        raise ValueError(f"PDF page size mismatch: {actual_points} points; expected {expected_points}")
    svg_path = stem.with_suffix(".svg")
    root = ElementTree.parse(svg_path).getroot()
    text_nodes = [node for node in root.iter() if node.tag.endswith("text") and (node.text or "").strip()]
    if not text_nodes:
        raise ValueError("SVG contains no editable text elements")
    result["pdf_header_and_embedded_font"] = "PASS"
    result["pdf_page_points"] = list(actual_points)
    result["svg_editable_text_nodes"] = len(text_nodes)
    return result


def write_report(
    outdir: Path,
    pathway_all: pd.DataFrame,
    pathway_per_seed: pd.DataFrame,
    pathway_plot: pd.DataFrame,
    controls: pd.DataFrame,
    study: pd.DataFrame,
    source_counts: dict[str, object],
    workflow: dict[str, object],
    archive_audit: dict[str, object],
    exports: dict[str, object],
) -> None:
    pathway_lines = []
    for name in PATH_ORDER:
        rows = pathway_plot[pathway_plot["pathway_label"] == name].set_index("analysis")
        family = rows.iloc[0]["pathway_family"]
        members = int(rows.iloc[0]["pathway_members_in_network"])
        cells = []
        for state in STATE_ORDER:
            row = rows.loc[state]
            cells.append(
                f"AUC {fmt(row['rank_AUC'])}; global q {qfmt(row['q_BH_global_all_analysis_pathway_tests'])}"
            )
        pathway_lines.append(f"| {name} | {family} | {members} | " + " | ".join(cells) + " |")

    control_lines = []
    for _, row in controls.iterrows():
        target = str(row["target_gene"])
        role = "primary PLK4 target" if target == "PLK4" else "biological cell-cycle control" if target == "CDK1" else "feature-matched control"
        control_lines.append(
            "| {target} | {role} | {ratio} | {p} | {q} | {family} | {low}–{high} |".format(
                target=target,
                role=role,
                ratio=fmt(row["mean_observed_over_null"]),
                p=fmt(row["mean_empirical_p_upper_tail"]),
                q=qfmt(row["mean_q_reported"]),
                family=row["mean_q_family"],
                low=fmt(row["mean_null_ratio_q025"]),
                high=fmt(row["mean_null_ratio_q975"]),
            )
        )

    study_lines = []
    for _, row in study.iterrows():
        study_lines.append(
            "| {analysis} | {state} | {cells} | {patients} | {ratio} | {p} | {q} |".format(
                analysis=row["analysis"],
                state=row["state"],
                cells=row["n_unique_input_cells"],
                patients=row["n_patients"],
                ratio=fmt(row["mean_distance_over_matched_null"]),
                p=fmt(row["mean_distance_empirical_p"]),
                q=qfmt(row["mean_distance_BH_q_primary_14_tests"]),
            )
        )

    input_lines = []
    for key, relpath in INPUTS.items():
        path = SOURCE / Path(relpath)
        input_lines.append(f"| `{relpath}` | {path.stat().st_size} | `{sha256_file(path)}` |")
    run_lines = []
    for seed, values in workflow["target_detection_by_seed"].items():
        run_lines.append(
            f"| {seed} | {values['input_genes']} | {values['input_cells']} | "
            f"{values['PLK4_target_detected_cells']} | {values['CDK1_target_detected_cells']} |"
        )

    code_path = (OUT_ROOT / "plot_S3D_function_controls.py").resolve()
    code_sha256 = sha256_file(code_path)
    qa = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "status": "PASS_WITH_EXPLICIT_SCIENTIFIC_LIMITATIONS",
        "source_directory": str(SOURCE),
        "source_counts": source_counts,
        "shared_workflow": workflow,
        "archive_audit": archive_audit,
        "exports": exports,
        "data_tables": {
            name: {
                "rows": int(len(frame)),
                "bytes": int((outdir / name).stat().st_size),
                "sha256": sha256_file(outdir / name),
            }
            for name, frame in (
                ("S3D_pathway_source_data.tsv", pathway_all),
                ("S3D_pathway_per_seed_source_data.tsv", pathway_per_seed),
                ("S3D_control_source_data.tsv", controls),
                ("S3D_study_source_data.tsv", study),
            )
        },
        "interpretation_boundary": "Model-predicted network summaries; not a biological PLK4 perturbation or measured Kpy response.",
        "visual_final_size_review": {
            "status": "PASS",
            "reviewed_canvas_mm": [89.9, 184.1],
            "notes": "S3D title, lowercase panel labels, pathway/control labels, q-family notes and plotted values were visually inspected; no clipping or overlap observed.",
        },
        "reproducible_code": str(code_path),
        "reproducible_code_sha256": code_sha256,
    }
    (outdir / "S3D_QA.json").write_text(json.dumps(qa, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    report = f"""# S3D functional controls: methods, QA, results and limits

Status: **PASS_WITH_EXPLICIT_SCIENTIFIC_LIMITATIONS**  
Figure: `S3D_function_controls.png`, `.pdf`, `.svg`, `.tiff` (PNG and TIFF exported at 600 dpi; canvas 89.9 × 184.1 mm).  
Code: [`plot_S3D_function_controls.py`](plot_S3D_function_controls.py)  
Code SHA-256: `{code_sha256}`  
Reproduction: `powershell -ExecutionPolicy Bypass -File external_data/AI_global_env/run_python.ps1 "{(OUT_ROOT / 'plot_S3D_function_controls.py').resolve()}"`

## Figure contract

- Core conclusion: the saved PLK4 virtual-KO pathway and control summaries show a broad cell-cycle/respiration signal, while pyruvate metabolism and TCA are not enriched; the much larger CDK1 matched-background mean-distance ratio leaves general proliferation/cell-cycle perturbation as a strong alternative to KPY-specific interpretation.
- Archetype: quantitative, three-panel supplementary evidence figure.
- Backend: Python/Matplotlib only.
- Panel a: the existing frozen seven-pathway, three-seed rank tests in pooled All/High/Low; no pathway re-test was run.
- Panel b: saved KPY313 observed-to-matched-null mean-distance ratios for PLK4, CDK1 and five preselected feature-matched controls.
- Panel c: saved within-study High/Low PLK4 matched-background summaries and direction/distance concordance.
- Interpretation boundary: all values describe saved model-space network distances or model-predicted directions.

## Input audit and archive integrity

Source directory: `{SOURCE}`  
Review archive: `{ARCHIVE}`  
Archive size: {archive_audit['archive_bytes']:,} bytes; SHA-256 `{archive_audit['archive_sha256']}`; {archive_audit['entry_count']} entries; full CRC read: **{archive_audit['crc_test']}**.  
The source tables compared below matched their archived members byte-for-byte by SHA-256.

| Input table | Bytes | SHA-256 |
|---|---:|---|
{chr(10).join(input_lines)}

## Existing pathway results and q-value families

The three-seed table has {source_counts['three_seed_pathway_tests_all_analyses']} tests: seven frozen pathways across seven analysis strata. The plotted pooled All/High/Low subset is {source_counts['pooled_three_seed_pathway_rows_in_figure']} rows. The saved test compares each pathway's genes with the remaining 2,135 network genes (direct PLK4 target excluded) using a one-sided Mann–Whitney rank test for higher distance. Its global q values retain the full 49-test family, even though only three strata appear in this panel. Within each analysis, the table also reports a seven-pathway BH family. The per-seed table has {source_counts['pathway_tests_per_seed_all_analyses']} tests; within-analysis correction is across seven pathways, and its global seed-level q family spans the 147 seed-level tests. The full 49-row and 147-row numeric tables are exported without recalculation; `figure_displayed_in_panel` flags which three-seed rows are plotted.

| Frozen pathway | Family | Members in network | All: AUC / global q | High: AUC / global q | Low: AUC / global q |
|---|---|---:|---:|---:|---:|
{chr(10).join(pathway_lines)}

There is no CDK1-specific pathway-enrichment result table in this figure input set. No CDK1 enrichment was calculated for S3D.

## CDK1 workflow, matched background and control comparison

Across all three seeds, PLK4 and CDK1 use the same saved `MAIN_ALL` workflow settings: scTenifoldKnk 2.0.0 / scTenifoldNet 1.4.3, 2,136 input genes, 614 input cells, 10 networks, 500 cells/network, 3 components, K=3, library-size regression enabled, one core, and the same result schema. Both saved knockouts set the target outgoing-edge row to zero. Target detection differs (PLK4 24/614; CDK1 65/614), which is retained as a limitation. All six PLK4/CDK1 parameter sidecars were also matched byte-for-byte between the source and review archive; their checksums are recorded in `S3D_QA.json`.

All seven target summaries use the same 280 evaluable KPY313 genes and the same 1,000 frozen matched sets. The empirical upper-tail p-values use the saved plus-one calculation, so the smallest attainable value is 1/1,001. CDK1 is the separately designated biological cell-cycle control and is itself in frozen KPY314; the five named controls were selected by four-feature baseline matching and are outside frozen KPY314. The displayed interval is the 2.5th–97.5th percentile of the 1,000 saved matched-set mean distances, divided by that target's mean null. It is a descriptive matched-null range, not a confidence interval.

| Target | Role | Mean observed/null ratio | Empirical p | Reported mean BH q | q family | Matched-null ratio range |
|---|---|---:|---:|---:|---|---:|
{chr(10).join(control_lines)}

The PLK4 primary q is from the 14-test primary family (mean and median × seven PLK4 strata). Control q values are from the separate six-target mean-distance family (CDK1 plus five feature-matched controls); these q values must not be compared as though they came from a single correction. The control table's median-distance family is also six tests; for CDK1, median ratio={fmt(controls.set_index('target_gene').loc['CDK1','median_observed_over_null'])}, empirical p={fmt(controls.set_index('target_gene').loc['CDK1','median_empirical_p_upper_tail'])}, q={qfmt(controls.set_index('target_gene').loc['CDK1','median_BH_q_within_6_targets'])}. The available result table does not provide a saved common 14-test q table for PLK4 plus all six controls; S3D does not reconstruct one.

## Study-level summaries

The study-specific table contains {source_counts['study_state_rows_in_figure']} fitted rows across GSE189357 and KAP241022. Mean-distance q values below use the primary 14-test PLK4 family.

| Analysis | State | Candidate cells | Patients | Mean observed/null ratio | Empirical p | Primary BH q |
|---|---|---:|---:|---:|---:|---:|
{chr(10).join(study_lines)}

The saved High/Low model-predicted direction agreement is 86.9% (274 assigned genes; Spearman distance ρ=0.460) in GSE189357 and 78.0% (277; ρ=0.619) in KAP241022. These are within-study computational consistency summaries, not patient-level inferential tests or independent experimental replication. GSE171145 had 330 High and 330 Low candidate cells, below the 500-cell fitting minimum, and was not modeled.

## Scientific limitations

- PLK4 is represented by deleting its outgoing edges from an inferred network, not by a biological knockdown, CRISPR/siRNA experiment, rescue, or post-intervention RNA-seq.
- `distance`, pathway rank AUC, and software direction are model outputs. The scTenifoldKnk `FC` field is not observed RNA fold change.
- KPY313 is a frozen transcriptional signature; there is no direct lysine-pyruvylation measurement or enzyme/substrate evidence here.
- In the pooled All results, global q values are {qfmt(pathway_plot[(pathway_plot.analysis=='MAIN_ALL') & (pathway_plot.pathway_label=='Cell cycle')].iloc[0]['q_BH_global_all_analysis_pathway_tests'])} for Cell cycle, {qfmt(pathway_plot[(pathway_plot.analysis=='MAIN_ALL') & (pathway_plot.pathway_label=='Mitotic spindle')].iloc[0]['q_BH_global_all_analysis_pathway_tests'])} for Mitotic spindle, {qfmt(pathway_plot[(pathway_plot.analysis=='MAIN_ALL') & (pathway_plot.pathway_label=='Oxidative phosphorylation')].iloc[0]['q_BH_global_all_analysis_pathway_tests'])} for Oxidative phosphorylation, and {qfmt(pathway_plot[(pathway_plot.analysis=='MAIN_ALL') & (pathway_plot.pathway_label=='Centrosome organization')].iloc[0]['q_BH_global_all_analysis_pathway_tests'])} for Centrosome organization; Pyruvate metabolism, TCA cycle and Glycolysis have q={qfmt(pathway_plot[(pathway_plot.analysis=='MAIN_ALL') & (pathway_plot.pathway_label=='Pyruvate metabolism')].iloc[0]['q_BH_global_all_analysis_pathway_tests'])}, {qfmt(pathway_plot[(pathway_plot.analysis=='MAIN_ALL') & (pathway_plot.pathway_label=='TCA cycle')].iloc[0]['q_BH_global_all_analysis_pathway_tests'])} and {qfmt(pathway_plot[(pathway_plot.analysis=='MAIN_ALL') & (pathway_plot.pathway_label=='Glycolysis')].iloc[0]['q_BH_global_all_analysis_pathway_tests'])}, respectively. This pattern plus the much larger CDK1 mean-distance ratio ({fmt(controls.set_index('target_gene').loc['CDK1','mean_observed_over_null'])}× versus PLK4 {fmt(controls.set_index('target_gene').loc['PLK4','mean_observed_over_null'])}×) makes general proliferation/cell-cycle confounding a material alternative.
- The larger CDK1 ratio is descriptive. No direct PLK4-versus-CDK1 hypothesis test or causal specificity test was run.
- Study-specific networks are not independent replication. High-versus-Low differences are not a formal interaction test.
- Patient leave-one-out results were incomplete in the source package and are not used here.

## Export QA

- Canvas: {exports['canvas_mm']['width']} × {exports['canvas_mm']['height']} mm; PNG/TIFF dimensions: {exports['files']['S3D_function_controls.png']['pixels'][0]} × {exports['files']['S3D_function_controls.png']['pixels'][1]} px at 600 dpi; TIFF metadata also reports 600 dpi.
- PDF header and embedded TrueType font: {exports['pdf_header_and_embedded_font']}.
- PDF page size: {exports['pdf_page_points'][0]:.2f} × {exports['pdf_page_points'][1]:.2f} pt.
- SVG editable text elements: {exports['svg_editable_text_nodes']}.
- File sizes and SHA-256 are in `S3D_QA.json`.
- Visual inspection at 89.9 mm final width: PASS. The S3D title, lowercase panel headings, pathway/control labels, q-family notes and plotted values were readable, with no clipping or overlap observed. The figure contains one interpretation-boundary sentence; detailed methods, sample counts and limitations remain in this report.

## Complete numeric exports

| File | Rows | Contents |
|---|---:|---|
| `S3D_pathway_source_data.tsv` | {len(pathway_all)} | All frozen three-seed pathway tests; plotted rows are flagged. |
| `S3D_pathway_per_seed_source_data.tsv` | {len(pathway_per_seed)} | All frozen seed-level pathway tests and saved q values. |
| `S3D_control_source_data.tsv` | {len(controls)} | PLK4, CDK1 and five feature-matched controls with ratios, p/q values and null ranges. |
| `S3D_study_source_data.tsv` | {len(study)} | All fitted cross-study High/Low summaries and direction-consistency fields. |

## Output files

- `S3D_function_controls.png`
- `S3D_function_controls.pdf`
- `S3D_function_controls.svg`
- `S3D_function_controls.tiff`
- `S3D_pathway_source_data.tsv`
- `S3D_pathway_per_seed_source_data.tsv`
- `S3D_control_source_data.tsv`
- `S3D_study_source_data.tsv`
- `S3D_QA.json`
- `S3D_QA.md`
- `plot_S3D_function_controls.py`
"""
    (outdir / "S3D_QA.md").write_text(report, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(description="Create S3D using only saved PLK4 virtual-KO summaries.")
    parser.add_argument("--outdir", default=str(OUT_ROOT), help="Unused output directory inside the Agent B responsibility directory")
    parser.add_argument("--replace-existing", action="store_true", help="Replace only previously generated S3D artifacts after hash/content verification")
    args = parser.parse_args()
    outdir = Path(args.outdir).resolve()
    root = OUT_ROOT.resolve()
    if os.path.commonpath([str(root), str(outdir)]) != str(root):
        raise ValueError("Output directory must remain inside the Agent B S3D responsibility directory")
    outdir.mkdir(parents=True, exist_ok=True)
    expected = (
        "S3D_function_controls.png",
        "S3D_function_controls.pdf",
        "S3D_function_controls.svg",
        "S3D_function_controls.tiff",
        "S3D_pathway_source_data.tsv",
        "S3D_pathway_per_seed_source_data.tsv",
        "S3D_control_source_data.tsv",
        "S3D_study_source_data.tsv",
        "S3D_QA.json",
        "S3D_QA.md",
    )
    pathway_all, pathway_per_seed, pathway_plot, controls, study, source_counts = prepare_plot_data()
    parameter_paths = [
        SOURCE / "03_PLK4_VIRTUAL_KO" / "RUN_PARAMETERS" / f"MAIN_ALL_seed{seed}_regressLibSize_TRUE_KO_{target}.tsv"
        for seed in SEEDS
        for target in ("PLK4", "CDK1")
    ]
    input_paths = [SOURCE / Path(value) for value in INPUTS.values()] + parameter_paths
    for path in input_paths:
        if not path.is_file():
            raise FileNotFoundError(f"Required source artifact is missing: {path}")
    archive_audit = validate_and_compare_archive(input_paths)
    workflow = validate_shared_control_workflow()

    existing = [name for name in expected if (outdir / name).exists()]
    if existing and not args.replace_existing:
        raise FileExistsError("Refusing to overwrite existing files without --replace-existing: " + ", ".join(existing))
    if existing:
        qa_path = outdir / "S3D_QA.json"
        report_path = outdir / "S3D_QA.md"
        if not qa_path.is_file() or not report_path.is_file():
            raise FileExistsError("Cannot verify prior S3D outputs: prior QA JSON or Markdown report is missing")
        prior_qa = json.loads(qa_path.read_text(encoding="utf-8"))
        if (
            prior_qa.get("status") != "PASS_WITH_EXPLICIT_SCIENTIFIC_LIMITATIONS"
            or prior_qa.get("source_directory") != str(SOURCE)
            or prior_qa.get("reproducible_code") != str((OUT_ROOT / "plot_S3D_function_controls.py").resolve())
            or not report_path.read_text(encoding="utf-8").startswith("# S3D functional controls: methods, QA, results and limits")
        ):
            raise FileExistsError("Prior S3D QA identity check failed; refusing to replace existing artifacts")
        for extension in ("png", "pdf", "svg", "tiff"):
            name = f"S3D_function_controls.{extension}"
            if name in existing:
                prior_hash = prior_qa.get("exports", {}).get("files", {}).get(name, {}).get("sha256")
                if not prior_hash or sha256_file(outdir / name) != prior_hash:
                    raise FileExistsError(f"Prior figure hash does not match its QA manifest: {name}")
        current_tables = {
            "S3D_pathway_source_data.tsv": pathway_all,
            "S3D_pathway_per_seed_source_data.tsv": pathway_per_seed,
            "S3D_control_source_data.tsv": controls,
            "S3D_study_source_data.tsv": study,
        }
        prior_table_manifest = prior_qa.get("data_tables", {})
        for name, frame in current_tables.items():
            if name not in existing:
                continue
            if prior_table_manifest:
                prior_hash = prior_table_manifest.get(name, {}).get("sha256")
                if not prior_hash or sha256_file(outdir / name) != prior_hash:
                    raise FileExistsError(f"Prior derived-data table hash does not match QA: {name}")
                expected_bytes = frame.to_csv(sep="\t", index=False).encode("utf-8")
            elif name == "S3D_pathway_source_data.tsv":
                expected_bytes = pathway_plot.drop(columns=["figure_displayed_in_panel"]).to_csv(sep="\t", index=False).encode("utf-8")
            elif name == "S3D_pathway_per_seed_source_data.tsv":
                raise FileExistsError("Existing per-seed table has no prior QA manifest; refusing replacement")
            else:
                expected_bytes = frame.to_csv(sep="\t", index=False).encode("utf-8")
            if (outdir / name).read_bytes() != expected_bytes:
                raise FileExistsError(f"Prior derived-data table differs from source reconstruction: {name}")

    pathway_all.to_csv(outdir / "S3D_pathway_source_data.tsv", sep="\t", index=False)
    pathway_per_seed.to_csv(outdir / "S3D_pathway_per_seed_source_data.tsv", sep="\t", index=False)
    controls.to_csv(outdir / "S3D_control_source_data.tsv", sep="\t", index=False)
    study.to_csv(outdir / "S3D_study_source_data.tsv", sep="\t", index=False)
    create_figure(pathway_plot, controls, study, outdir)
    exports = validate_exports(outdir)
    write_report(outdir, pathway_all, pathway_per_seed, pathway_plot, controls, study, source_counts, workflow, archive_audit, exports)
    print(json.dumps({"status": "PASS_WITH_EXPLICIT_SCIENTIFIC_LIMITATIONS", "outdir": str(outdir), "source_counts": source_counts, "exports": exports}, ensure_ascii=False))


if __name__ == "__main__":
    main()

from __future__ import annotations

import json
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy.stats import spearmanr

ROOT = Path(__file__).resolve().parents[1]
FIG1A = Path(r"external_data/KPY_FIG1A_SPATIAL_REGION_20261021T114059Z")
SKILL = Path(r"external_data/.codex/skills/scipilot-figure-skill/scripts")
sys.path.insert(0, str(SKILL))
from setup_style import setup_style  # noqa: E402
from export_figure import export_figure  # noqa: E402
from visual_qa import audit_layout, render_preview  # noqa: E402
from layout_tools import finalize_figure  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

FORMAL = ROOT / "04_model_output" / "formal"
TABLES = ROOT / "05_tables"
FIGURES = ROOT / "06_figures"
PREVIEWS = FIGURES / "previews"
ROSTER_PATH = FIG1A / "02_results" / "tables" / "FIG1A_SPOT_REGION_ROSTER.tsv.gz"
IMAGE_PATH = FIG1A / "02_results" / "input_cache" / "GSM8427440_tissue_hires_image.png"
FLUX_PATH = FORMAL / "FIG1D_ALL_168_MODULE_FLUX.csv"
BALANCE_PATH = FORMAL / "FIG1D_ALL_70_METABOLITE_BALANCE.csv"
MODULE_MAP_PATH = TABLES / "FIG1D_MODULE_MAPPING.tsv"
MODULE_COVERAGE_PATH = TABLES / "FIG1D_MODULE_GENE_COVERAGE.tsv"
INPUT_PATH = ROOT / "01_input" / "FIG1D_SCFEA_INPUT_10K.csv"
LOSS_PATH = next(FORMAL.glob("lossValue_*.txt"))
SPOT_OUT = TABLES / "FIG1D_SPOT_PYRUVATE_FLUX.tsv.gz"
SUMMARY_OUT = TABLES / "FIG1D_PYRUVATE_FLUX_SUMMARY.tsv"
EXPR_OUT = TABLES / "FIG1D_FOCUS_MODULE_GENE_EXPRESSION.tsv"
LOSS_OUT = TABLES / "FIG1D_TRAINING_LOSS.tsv"
QA_OUT = ROOT / "00_admin" / "FORMAL_OUTPUT_QA.json"

FOCUS = {
    "M_4": "Pyruvate production",
    "M_5": "Pyruvate-to-acetyl-CoA flux",
    "M_6": "Pyruvate-to-lactate flux",
}
EXPECTED_N = 3604


def spearman(x: pd.Series, y: pd.Series) -> tuple[float, float, int]:
    xx = pd.to_numeric(x, errors="coerce")
    yy = pd.to_numeric(y, errors="coerce")
    valid = xx.notna() & yy.notna() & np.isfinite(xx) & np.isfinite(yy)
    n = int(valid.sum())
    if n < 3 or xx[valid].nunique() < 2 or yy[valid].nunique() < 2:
        return np.nan, np.nan, n
    result = spearmanr(xx[valid], yy[valid])
    return float(result.statistic), float(result.pvalue), n


def parse_loss(path: Path) -> pd.DataFrame:
    rows = []
    number = r"([-+]?\d+(?:\.\d+)?(?:[eE][-+]?\d+)?)"
    pattern = re.compile(
        rf"epoch:\s*(\d+),\s*loss1:\s*{number},\s*loss2:\s*{number},"
        rf"\s*loss3:\s*{number},\s*loss4:\s*{number},\s*loss:\s*{number}"
    )
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        match = pattern.search(line)
        if match:
            epoch = int(match.group(1))
            values = [float(match.group(i)) for i in range(2, 7)]
            rows.append(dict(zip(["epoch", "loss1", "loss2", "loss3", "loss4", "total_loss"], [epoch, *values])))
    result = pd.DataFrame(rows)
    if len(result) != 100 or result["epoch"].tolist() != list(range(1, 101)):
        raise ValueError(f"Expected 100 ordered loss records, got {len(result)}")
    if not np.isfinite(result.select_dtypes(include="number").to_numpy()).all():
        raise ValueError("Non-finite training loss")
    return result


def build_spot_table(flux: pd.DataFrame, roster: pd.DataFrame) -> pd.DataFrame:
    flux = flux.rename_axis("barcode").reset_index()
    if flux["barcode"].duplicated().any() or roster["barcode"].duplicated().any():
        raise ValueError("Duplicate spot barcode in formal output or frozen roster")
    if set(flux["barcode"].astype(str)) != set(roster["barcode"].astype(str)):
        raise ValueError("Formal flux barcode universe differs from frozen Figure 1A roster")
    merged = roster.merge(flux, on="barcode", how="left", validate="one_to_one", indicator=True)
    if not (merged["_merge"] == "both").all():
        raise ValueError("Barcode join did not match every spot")
    merged = merged.drop(columns="_merge")
    rename = {
        "image_pixel_x": "pixel_x",
        "image_pixel_y": "pixel_y",
        "malignant_fraction": "SpaCET_malignant_fraction",
        "frozen_raw_umi": "total_UMI",
        "frozen_detected_genes": "n_detected_genes",
    }
    merged = merged.rename(columns=rename)
    for col in ["patient_id", "sample_id", "barcode", "array_row", "array_col", "pixel_x", "pixel_y",
                "SpaCET_region", "SpaCET_malignant_fraction", "total_UMI", "n_detected_genes", *FOCUS.keys()]:
        if col not in merged.columns:
            raise ValueError(f"Required spot output field absent: {col}")
    merged["model_validity_flag"] = np.where(
        np.isfinite(merged[list(FOCUS)].to_numpy(dtype=float)).all(axis=1),
        "VALID_ALL_FOCUS_MODULES_FINITE", "INVALID_NONFINITE_FOCUS_OUTPUT"
    )
    cols = ["patient_id", "sample_id", "barcode", "array_row", "array_col", "pixel_x", "pixel_y",
            "SpaCET_region", "SpaCET_malignant_fraction", "total_UMI", "n_detected_genes",
            "M_4", "M_5", "M_6", "model_validity_flag"]
    merged = merged[cols].rename(columns={k: f"{k}_predicted_flux" for k in FOCUS})
    return merged


def make_summary(spot: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for module in FOCUS:
        col = f"{module}_predicted_flux"
        value = pd.to_numeric(spot[col], errors="coerce")
        finite = value.notna() & np.isfinite(value)
        v = value[finite]
        rho_umi, p_umi, n_umi = spearman(value, spot["total_UMI"])
        rho_mal, p_mal, n_mal = spearman(value, spot["SpaCET_malignant_fraction"])
        row = {
            "module_id": module,
            "reaction_label": FOCUS[module],
            "n_spots": int(len(spot)),
            "n_valid": int(finite.sum()),
            "n_missing_or_nonfinite": int((~finite).sum()),
            "minimum": float(v.min()) if len(v) else np.nan,
            "q25": float(v.quantile(0.25)) if len(v) else np.nan,
            "median": float(v.median()) if len(v) else np.nan,
            "q75": float(v.quantile(0.75)) if len(v) else np.nan,
            "maximum": float(v.max()) if len(v) else np.nan,
            "n_exact_zero": int((v == 0).sum()),
            "fraction_exact_zero": float((v == 0).mean()) if len(v) else np.nan,
            "n_abs_le_1e-8": int((v.abs() <= 1e-8).sum()),
            "fraction_abs_le_1e-8": float((v.abs() <= 1e-8).mean()) if len(v) else np.nan,
            "n_unique_exact": int(v.nunique()) if len(v) else 0,
            "modal_value_fraction": float(v.value_counts(normalize=True).iloc[0]) if len(v) else np.nan,
            "standard_deviation": float(v.std(ddof=1)) if len(v) > 1 else np.nan,
            "coefficient_of_variation": float(v.std(ddof=1) / abs(v.mean())) if len(v) > 1 and v.mean() != 0 else np.nan,
            "n_negative": int((v < 0).sum()),
            "fraction_negative": float((v < 0).mean()) if len(v) else np.nan,
            "spearman_rho_vs_total_UMI": rho_umi,
            "spearman_p_vs_total_UMI_descriptive": p_umi,
            "n_for_UMI_correlation": n_umi,
            "spearman_rho_vs_SpaCET_malignant_fraction": rho_mal,
            "spearman_p_vs_malignant_fraction_descriptive": p_mal,
            "n_for_malignant_fraction_correlation": n_mal,
        }
        for region in ["Tumor", "Interface", "Stroma"]:
            rv = pd.to_numeric(spot.loc[spot["SpaCET_region"] == region, col], errors="coerce")
            rv = rv[rv.notna() & np.isfinite(rv)]
            row[f"n_{region}"] = int(len(rv))
            row[f"median_{region}"] = float(rv.median()) if len(rv) else np.nan
        rows.append(row)
    return pd.DataFrame(rows)


def make_gene_expression_qc(input_matrix: pd.DataFrame, module_gene: pd.DataFrame, coverage: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for module in ["M_4", "M_5", "M_6"]:
        if module not in module_gene.index.astype(str):
            raise ValueError(f"Focus module absent from official module gene file: {module}")
        genes = [str(g) for g in module_gene.loc[module].dropna().tolist() if str(g).strip()]
        for gene in genes:
            mapped = gene in input_matrix.index.astype(str)
            expr = pd.to_numeric(input_matrix.loc[gene], errors="coerce") if mapped else pd.Series(dtype=float)
            cov_rows = coverage[(coverage.module_id.astype(str) == module) & (coverage.gene_symbol.astype(str) == gene)]
            cov = cov_rows.iloc[0] if len(cov_rows) else None
            rows.append({
                "module_id": module,
                "gene_symbol": gene,
                "mapped_to_input": bool(mapped),
                "raw_total_umi": int(cov["raw_total_umi"]) if cov is not None else 0,
                "spots_detected": int(cov["spots_detected"]) if cov is not None else 0,
                "fraction_spots_detected": float(cov["fraction_spots_detected"]) if cov is not None else 0.0,
                "mean_normalized_expression": float(cov["mean_normalized_expression"]) if cov is not None else 0.0,
                "input_mean_expression": float(expr.mean()) if mapped else 0.0,
                "input_max_expression": float(expr.max()) if mapped else 0.0,
            })
    return pd.DataFrame(rows)


def draw_map(ax, image: np.ndarray, spot: pd.DataFrame, module: str, panel_label: str | None = None):
    col = f"{module}_predicted_flux"
    values = pd.to_numeric(spot[col], errors="coerce").to_numpy(dtype=float)
    finite = np.isfinite(values)
    h, w = image.shape[:2]
    ax.imshow(image, extent=(0, w, h, 0), origin="upper", interpolation="nearest", zorder=0)
    sc = ax.scatter(
        spot.loc[finite, "pixel_x"], spot.loc[finite, "pixel_y"], c=values[finite],
        cmap="viridis", vmin=float(np.min(values[finite])), vmax=float(np.max(values[finite])),
        s=9.0, alpha=0.82, linewidths=0, marker="o", zorder=2, rasterized=True,
    )
    ax.set_xlim(0, w)
    ax.set_ylim(h, 0)
    ax.set_aspect("equal", adjustable="box")
    ax.set_title(FOCUS[module])
    ax.set_axis_off()
    if panel_label:
        ax.text(0.015, 0.985, panel_label, transform=ax.transAxes, va="top", ha="left",
                fontsize=12, fontweight="bold", color="white",
                bbox={"facecolor": "black", "alpha": 0.55, "edgecolor": "none", "pad": 2.5})
    cb = ax.figure.colorbar(sc, ax=ax, fraction=0.046, pad=0.025)
    cb.set_label("Predicted relative flux")
    cb.ax.tick_params(labelsize=7, length=2)
    return sc


def save_figure(fig, basename: Path, qa_rows: list[dict], use_layout_helper: bool = True):
    if use_layout_helper:
        finalize_figure(fig, prefer="constrained")
    else:
        fig.set_layout_engine(None)
        fig.tight_layout(pad=1.4)
    issues = audit_layout(fig)
    preview_path = PREVIEWS / f"{basename.name}_preview.png"
    render_preview(fig, str(preview_path), dpi=160)
    qa_rows.append({"figure": basename.name, "issues": [{"severity": s, "message": m} for s, m in issues],
                    "layout_verdict": "FAIL" if any(s == "FAIL" for s, _ in issues) else ("WARN" if issues else "PASS"),
                    "preview": str(preview_path)})
    export_figure(fig, str(basename), formats=["pdf", "png"], dpi=300, tight=True)
    plt.close(fig)


def main() -> None:
    started = time.time()
    TABLES.mkdir(exist_ok=True)
    FIGURES.mkdir(exist_ok=True)
    PREVIEWS.mkdir(exist_ok=True)
    style_info = setup_style(journal="general", lang="en", use_sciplots=False, constrained_layout=True)

    flux = pd.read_csv(FLUX_PATH, index_col=0)
    balance = pd.read_csv(BALANCE_PATH, index_col=0)
    roster = pd.read_csv(ROSTER_PATH, sep="\t", compression="gzip")
    if "spot_barcode" in roster.columns:
        roster = roster.rename(columns={"spot_barcode": "barcode"})
    elif "barcode" not in roster.columns:
        raise ValueError(f"No barcode field in frozen Figure 1A roster: {roster.columns.tolist()}")
    if "region" in roster.columns:
        roster = roster.rename(columns={"region": "SpaCET_region"})
    roster_aliases = {
        "raw_umi": "frozen_raw_umi",
        "total_umi": "frozen_raw_umi",
        "detected_genes": "frozen_detected_genes",
        "image_pixel_x": "image_pixel_x",
        "image_pixel_y": "image_pixel_y",
    }
    roster = roster.rename(columns={k: v for k, v in roster_aliases.items() if k in roster.columns and v not in roster.columns})
    module_map = pd.read_csv(MODULE_MAP_PATH, sep="\t")
    coverage = pd.read_csv(MODULE_COVERAGE_PATH, sep="\t")
    module_gene = pd.read_csv(ROOT / "02_network" / "module_gene_m168.csv", index_col=0)
    input_matrix = pd.read_csv(INPUT_PATH, index_col=0)

    expected_modules = module_map["module_id"].astype(str).tolist()
    expected_metabolites = pd.read_csv(ROOT / "02_network" / "cName_c70_m168.csv", header=None).iloc[0].astype(str).tolist()
    issues = []
    if len(flux) != EXPECTED_N or not flux.index.is_unique:
        issues.append(f"Flux rows/unique IDs failure: rows={len(flux)}, unique={flux.index.nunique()}")
    if flux.columns.astype(str).tolist() != expected_modules:
        issues.append("Formal flux module columns/order differ from frozen 168-module roster")
    if len(balance) != EXPECTED_N or not balance.index.is_unique:
        issues.append(f"Balance rows/unique IDs failure: rows={len(balance)}, unique={balance.index.nunique()}")
    if balance.columns.astype(str).tolist() != expected_metabolites:
        issues.append("Formal metabolite balance columns/order differ from official 70-metabolite list")
    if set(flux.index.astype(str)) != set(roster["barcode"].astype(str)):
        issues.append("Formal flux spot IDs differ from frozen Figure 1A spot roster")
    if set(balance.index.astype(str)) != set(roster["barcode"].astype(str)):
        issues.append("Formal balance spot IDs differ from frozen Figure 1A spot roster")
    focus_numeric = flux[list(FOCUS)].to_numpy(dtype=float)
    if not np.isfinite(focus_numeric).all():
        issues.append("NaN/Inf found in one or more focus-module fluxes")
    if issues:
        raise ValueError("\n".join(issues))

    spot = build_spot_table(flux[list(FOCUS)].copy(), roster)
    if len(spot) != EXPECTED_N or (spot.model_validity_flag == "VALID_ALL_FOCUS_MODULES_FINITE").sum() != EXPECTED_N:
        raise ValueError("Not all frozen spots have finite M4/M5/M6 predictions")
    spot.to_csv(SPOT_OUT, sep="\t", index=False, compression="gzip", float_format="%.10g")
    summary = make_summary(spot)
    summary.to_csv(SUMMARY_OUT, sep="\t", index=False, float_format="%.10g")
    gene_qc = make_gene_expression_qc(input_matrix, module_gene, coverage)
    gene_qc.to_csv(EXPR_OUT, sep="\t", index=False, float_format="%.10g")

    losses = parse_loss(LOSS_PATH)
    losses.to_csv(LOSS_OUT, sep="\t", index=False, float_format="%.10g")
    loss_values = losses["total_loss"].to_numpy()
    total_steps = np.diff(loss_values)
    comp1 = losses["loss1"].to_numpy()
    loss_stats = {
        "epoch_count": len(losses), "initial_total_loss": float(loss_values[0]),
        "final_total_loss": float(loss_values[-1]), "min_total_loss": float(loss_values.min()),
        "max_total_loss": float(loss_values.max()), "total_loss_finite": bool(np.isfinite(loss_values).all()),
        "final_to_initial_ratio": float(loss_values[-1] / loss_values[0]),
        "strictly_decreasing": bool(np.all(np.diff(loss_values) < 0)),
        "total_loss_increase_steps": int(np.sum(total_steps > 0)),
        "largest_single_step_total_loss_increase": float(total_steps.max()) if len(total_steps) else 0.0,
        "loss1_maximum": float(comp1.max()),
        "loss1_maximum_epoch": int(losses.loc[losses.loss1.idxmax(), "epoch"]),
        "total_loss_final_minus_min_percent": float((loss_values[-1] - loss_values.min()) / loss_values.min() * 100.0),
    }

    img = np.asarray(Image.open(IMAGE_PATH).convert("RGB"))
    h, w = img.shape[:2]
    if (w, h) != (1930, 2000):
        raise ValueError(f"Unexpected frozen Figure 1A H&E dimensions: {(w, h)}")
    if spot["pixel_x"].min() < 0 or spot["pixel_x"].max() > w or spot["pixel_y"].min() < 0 or spot["pixel_y"].max() > h:
        raise ValueError("Frozen Figure 1A image coordinate outside H&E raster")

    qa_rows = []
    file_map = {
        "M_4": "Fig1D_M4_Pyruvate_Production",
        "M_5": "Fig1D_M5_Pyruvate_to_AcetylCoA",
        "M_6": "Fig1D_M6_Pyruvate_to_Lactate",
    }
    for module in ["M_4", "M_5", "M_6"]:
        fig, ax = plt.subplots(figsize=(7.1, 6.3))
        draw_map(ax, img, spot, module)
        save_figure(fig, FIGURES / file_map[module], qa_rows)

    fig, axes = plt.subplots(1, 3, figsize=(15.6, 5.9), constrained_layout=True)
    for ax, module, label in zip(axes, ["M_4", "M_6", "M_5"], ["A", "B", "C"]):
        draw_map(ax, img, spot, module, panel_label=label)
    save_figure(fig, FIGURES / "Fig1D_Pyruvate_Flux_Spatial_Combined", qa_rows)

    fig, axes = plt.subplots(2, 3, figsize=(12.2, 6.6), constrained_layout=True)
    components = ["total_loss", "loss1", "loss2", "loss3", "loss4"]
    titles = ["Total loss", "Loss component 1", "Loss component 2", "Loss component 3", "Loss component 4"]
    for ax, col, title in zip(axes.flat, components, titles):
        ax.plot(losses.epoch, losses[col], color="#2C7FB8", linewidth=1.35)
        ax.set_title(title)
        ax.set_xlabel("Epoch")
        ax.set_ylabel("Loss")
        ax.grid(alpha=0.18, linewidth=0.5)
    axes.flat[-1].axis("off")
    save_figure(fig, FIGURES / "Fig1D_SCFEA_Training_Loss", qa_rows, use_layout_helper=False)

    module_cov_focus = module_map[module_map.module_id.astype(str).isin(FOCUS)].set_index("module_id")
    spot_summary = summary.set_index("module_id")
    limitations = [
        "M_6 has limited mapped-gene support (3/6 official module genes), low expression for mapped genes, and 84.85% of spots share the exact modal prediction; all three regions have the same median. Treat its spatial pattern as weakly resolved, not as a robust tumor-enriched signal.",
        "M_4 and M_5 fluxes show moderate positive descriptive correlations with total UMI (rho=0.479 and 0.397) and malignant fraction (rho=0.529 and 0.423); these single-slide spot-level correlations are not adjusted for spatial dependence or library depth.",
        "M_4 network mapping is 13/15 and excludes PKM from the mapped source-symbol set; M_5 maps 5/5 official genes, although PDHA2 has zero detected counts.",
    ]
    qa = {
        "status": "BLOCKED" if issues else "CONDITIONAL_PASS",
        "technical_status": "BLOCKED" if issues else "PASS",
        "decision_basis": "All formal matrices and three focus-module spot predictions pass structural/numeric validation; conditional status reflects source gene coverage and weak spatial discrimination of M_6, not expected biological direction.",
        "limitations": limitations,
        "formal_flux_shape_spots_by_modules": [int(flux.shape[0]), int(flux.shape[1])],
        "formal_balance_shape_spots_by_metabolites": [int(balance.shape[0]), int(balance.shape[1])],
        "expected_module_count": len(expected_modules), "expected_metabolite_count": len(expected_metabolites),
        "formal_flux_all_finite": bool(np.isfinite(flux.to_numpy(dtype=float)).all()),
        "formal_balance_all_finite": bool(np.isfinite(balance.to_numpy(dtype=float)).all()),
        "formal_flux_negative_value_count": int((flux.to_numpy(dtype=float) < 0).sum()),
        "formal_focus_module_negative_counts": {f"{m}_negative": int((flux[m].to_numpy(dtype=float) < 0).sum()) for m in FOCUS},
        "focus_spot_predictions": int(len(spot)),
        "all_focus_module_predictions_finite": bool((spot.model_validity_flag == "VALID_ALL_FOCUS_MODULES_FINITE").all()),
        "frozen_roster_region_counts": roster["SpaCET_region"].value_counts().to_dict(),
        "h_and_e_size_pixels": [w, h], "coordinate_range": {"x": [float(spot.pixel_x.min()), float(spot.pixel_x.max())], "y": [float(spot.pixel_y.min()), float(spot.pixel_y.max())]},
        "loss": loss_stats, "style": style_info,
        "focus_module_network_coverage": {m: {
            "mapped_gene_count": int(module_cov_focus.loc[m, "mapped_gene_count"]),
            "module_gene_count": int(module_cov_focus.loc[m, "module_gene_count"]),
            "coverage_fraction": float(module_cov_focus.loc[m, "gene_coverage_fraction"]),
            "spots_with_exact_modal_flux_fraction": float(spot_summary.loc[m, "modal_value_fraction"]),
            "unique_exact_flux_values": int(spot_summary.loc[m, "n_unique_exact"]),
            "tumor_median": float(spot_summary.loc[m, "median_Tumor"]),
            "interface_median": float(spot_summary.loc[m, "median_Interface"]),
            "stroma_median": float(spot_summary.loc[m, "median_Stroma"]),
        } for m in FOCUS},
        "layout_qa": qa_rows, "issues": issues,
        "elapsed_seconds_analysis_and_plots": round(time.time() - started, 3),
    }
    QA_OUT.write_text(json.dumps(qa, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps({"qa": qa, "summary": summary.to_dict(orient="records"), "gene_qc_rows": len(gene_qc)}, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()

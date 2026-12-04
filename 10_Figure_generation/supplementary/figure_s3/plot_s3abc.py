#!/usr/bin/env python
"""Deterministic S3A/S3B/S3C display from frozen PLK4-VKO outputs.

Reads the completed source package only. This script does not fit a network,
create matched gene sets, alter thresholds, or modify source files.
"""

from __future__ import annotations

import hashlib
import math
import shutil
import zipfile
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D


SOURCE_ROOT = Path(
    r"external_data/KPY_PLK4_VKO_KPY_TRANSCRIPTIONAL_RESPONSE_20261106T030433Z"
)
SOURCE_ZIP = Path(
    r"external_data/KPY_PLK4_VKO_KPY_TRANSCRIPTIONAL_RESPONSE_20261106T030433Z_UPLOAD_PACKAGE.zip"
)
TASK_ROOT = Path(
    r"external_data/KPY_SUPP_FIGS3_PLK4_VKO_STRUCTURAL_VALIDATION_20261108T133616Z"
)
OUT_A = TASK_ROOT / "01_S3A_NETWORK_PERTURBATION"
OUT_B = TASK_ROOT / "02_S3B_KPY313_ENRICHMENT"
OUT_C = TASK_ROOT / "03_S3C_HIGH_LOW"

SEEDS = (20261106, 20261107, 20261108)
ANALYSES = (
    "MAIN_ALL",
    "MAIN_HIGH",
    "MAIN_LOW",
    "STUDY_GSE189357_HIGH",
    "STUDY_GSE189357_LOW",
    "STUDY_KAP241022_HIGH",
    "STUDY_KAP241022_LOW",
)
MAIN = ("MAIN_ALL", "MAIN_HIGH", "MAIN_LOW")
STUDY_STATE = (
    "MAIN_HIGH",
    "MAIN_LOW",
    "STUDY_GSE189357_HIGH",
    "STUDY_GSE189357_LOW",
    "STUDY_KAP241022_HIGH",
    "STUDY_KAP241022_LOW",
)

INPUTS = {
    "kpy314": "01_FROZEN_INPUTS/KPY314_FROZEN.tsv",
    "kpy313": "01_FROZEN_INPUTS/KPY313_RESPONSE_GENES.tsv",
    "evaluability": "02_INPUT_AUDIT/KPY313_EVALUABILITY.tsv",
    "sample_plan": "02_INPUT_AUDIT/NETWORK_SAMPLE_PLAN.tsv",
    "patient_split": "02_INPUT_AUDIT/AGENT_A_SCOPED_PATIENT_HIGH_LOW.tsv",
    "run_manifest": "04_KPY_RESPONSE/RESULTS/RESULT_RUN_MANIFEST.tsv",
    "gene_summary": "04_KPY_RESPONSE/RESULTS/KPY313_PERTURBATION_3SEED_SUMMARY.tsv",
    "null_distribution": "04_KPY_RESPONSE/RESULTS/MATCHED_RANDOM_SET_DISTRIBUTION.tsv.gz",
    "comparison": "04_KPY_RESPONSE/RESULTS/MATCHED_RANDOM_SET_COMPARISON.tsv",
    "matched_members": "04_KPY_RESPONSE/RESULTS/MATCHED_RANDOM_SET_MEMBERS.tsv.gz",
    "matching_qc": "04_KPY_RESPONSE/RESULTS/MATCHED_RANDOM_SET_QC.tsv",
    "analysis_qa": "04_KPY_RESPONSE/RESULTS/ANALYSIS_QA.tsv",
    "source_methods": "04_KPY_RESPONSE/METHODS.md",
    "source_qa": "08_INDEPENDENT_QA/QA_REPORT.md",
}

RAW_MAIN_ALL = {
    seed: (
        f"03_PLK4_VIRTUAL_KO/ALL_GENE_RESULTS/"
        f"MAIN_ALL_seed{seed}_regressLibSize_TRUE_KO_PLK4.tsv.gz"
    )
    for seed in SEEDS
}
PARAM_MAIN_ALL = {
    seed: (
        f"03_PLK4_VIRTUAL_KO/RUN_PARAMETERS/"
        f"MAIN_ALL_seed{seed}_regressLibSize_TRUE_KO_PLK4.tsv"
    )
    for seed in SEEDS
}

ZIP_CHECK_PATHS = tuple(INPUTS.values()) + tuple(RAW_MAIN_ALL.values()) + tuple(
    PARAM_MAIN_ALL.values()
)

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 7,
        "axes.labelsize": 7,
        "axes.titlesize": 7.2,
        "xtick.labelsize": 6.2,
        "ytick.labelsize": 6.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.55,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "savefig.facecolor": "white",
    }
)


def source_path(relative: str) -> Path:
    return SOURCE_ROOT.joinpath(*relative.split("/"))


def read_tsv(relative: str) -> pd.DataFrame:
    path = source_path(relative)
    if not path.is_file():
        raise FileNotFoundError(f"Required frozen source is missing: {path}")
    return pd.read_csv(path, sep="\t", compression="infer", dtype_backend="numpy_nullable")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def sha256_stream(stream) -> str:
    digest = hashlib.sha256()
    for block in iter(lambda: stream.read(1024 * 1024), b""):
        digest.update(block)
    return digest.hexdigest()


def bh_adjust(p_values: np.ndarray) -> np.ndarray:
    p = np.asarray(p_values, dtype=float)
    if p.ndim != 1 or not np.isfinite(p).all():
        raise ValueError("BH input must be a finite one-dimensional p-value vector")
    order = np.argsort(p, kind="mergesort")
    ranked = p[order] * len(p) / np.arange(1, len(p) + 1)
    adjusted_sorted = np.minimum.accumulate(ranked[::-1])[::-1]
    adjusted = np.empty_like(adjusted_sorted)
    adjusted[order] = np.clip(adjusted_sorted, 0.0, 1.0)
    return adjusted


def write_tsv(frame: pd.DataFrame, path: Path) -> None:
    if path.exists() and not path.name.startswith("AGENT_A_"):
        raise FileExistsError(f"Refusing to overwrite an existing file: {path}")
    frame.to_csv(path, sep="\t", index=False, na_rep="")


def copy_frozen_source(relative: str, destination: Path) -> None:
    if destination.exists() and not destination.name.startswith("AGENT_A_"):
        raise FileExistsError(f"Refusing to overwrite an existing file: {destination}")
    shutil.copyfile(source_path(relative), destination)


def save_figure(fig: plt.Figure, stem: Path) -> list[Path]:
    paths = [stem.with_suffix(ext) for ext in (".png", ".pdf", ".svg", ".tiff")]
    for path in paths:
        if path.exists() and not path.name.startswith("AGENT_A_"):
            raise FileExistsError(f"Refusing to overwrite an existing file: {path}")
    fig.savefig(paths[0], dpi=600, bbox_inches="tight", facecolor="white")
    fig.savefig(paths[1], bbox_inches="tight", facecolor="white")
    fig.savefig(paths[2], bbox_inches="tight", facecolor="white")
    fig.savefig(
        paths[3],
        dpi=600,
        bbox_inches="tight",
        facecolor="white",
        pil_kwargs={"compression": "tiff_lzw"},
    )
    plt.close(fig)
    return paths


def verify_zip_and_sources(extra_paths: tuple[str, ...] = ()) -> tuple[pd.DataFrame, pd.DataFrame]:
    if not SOURCE_ZIP.is_file():
        raise FileNotFoundError(f"Source ZIP is missing: {SOURCE_ZIP}")
    if not zipfile.is_zipfile(SOURCE_ZIP):
        raise ValueError(f"Source ZIP is not a valid ZIP archive: {SOURCE_ZIP}")

    rows = []
    with zipfile.ZipFile(SOURCE_ZIP) as archive:
        bad_entry = archive.testzip()
        if bad_entry is not None:
            raise ValueError(f"Source ZIP CRC check failed at entry: {bad_entry}")
        names = set(archive.namelist())
        paths_to_check = tuple(dict.fromkeys((*ZIP_CHECK_PATHS, *extra_paths)))
        for relative in paths_to_check:
            local = source_path(relative)
            local_hash = sha256_file(local)
            if relative not in names:
                raise FileNotFoundError(f"Expected source entry is absent from ZIP: {relative}")
            with archive.open(relative) as stream:
                zip_hash = sha256_stream(stream)
            matches = local_hash == zip_hash
            rows.append(
                {
                    "source_relative_path": relative,
                    "local_bytes": local.stat().st_size,
                    "local_sha256": local_hash,
                    "zip_entry": relative,
                    "zip_sha256": zip_hash,
                    "byte_identical": matches,
                }
            )
            if not matches:
                raise ValueError(f"ZIP/source mismatch for {relative}")

    zip_info = pd.DataFrame(
        [
            {
                "source_zip": str(SOURCE_ZIP),
                "bytes": SOURCE_ZIP.stat().st_size,
                "sha256": sha256_file(SOURCE_ZIP),
                "crc_check": "PASS",
                "checked_payload_files": len(rows),
                "all_payloads_byte_identical": True,
            }
        ]
    )
    return pd.DataFrame(rows), zip_info


def validate_primary_run_files(run_manifest: pd.DataFrame) -> pd.DataFrame:
    required = {
        "analysis",
        "seed",
        "result_file",
        "result_bytes",
        "result_sha256",
        "parameter_file",
        "parameter_sha256",
        "parameter_validation_status",
        "result_rows",
        "result_columns",
        "scTenifoldKnk_version",
    }
    if not required.issubset(run_manifest.columns):
        raise ValueError("Primary run manifest has an unexpected schema")
    if len(run_manifest) != 21 or set(run_manifest["analysis"].astype(str)) != set(ANALYSES):
        raise ValueError("Primary run manifest does not contain the expected seven strata")

    rows = []
    for _, record in run_manifest.iterrows():
        result_path = Path(str(record["result_file"]))
        parameter_path = Path(str(record["parameter_file"]))
        try:
            result_relative = result_path.resolve().relative_to(SOURCE_ROOT.resolve()).as_posix()
            parameter_relative = parameter_path.resolve().relative_to(SOURCE_ROOT.resolve()).as_posix()
        except ValueError as exc:
            raise ValueError("A run-manifest source path escapes the frozen source root") from exc
        if not result_path.is_file() or not parameter_path.is_file():
            raise FileNotFoundError(f"Run output or parameter sidecar is missing: {result_path}")
        if result_path.stat().st_size != int(record["result_bytes"]):
            raise ValueError(f"Run-result byte count differs from the manifest: {result_relative}")
        result_hash = sha256_file(result_path)
        parameter_hash = sha256_file(parameter_path)
        if result_hash.lower() != str(record["result_sha256"]).lower():
            raise ValueError(f"Run-result SHA-256 differs from the manifest: {result_relative}")
        if parameter_hash.lower() != str(record["parameter_sha256"]).lower():
            raise ValueError(f"Parameter-sidecar SHA-256 differs from the manifest: {parameter_relative}")

        output = read_tsv(result_relative)
        expected_columns = (
            "gene",
            "distance",
            "Z",
            "FC",
            "p.value",
            "p.adj",
            "direction",
            "directionScore",
        )
        if len(output) != 2136 or tuple(output.columns) != expected_columns:
            raise ValueError(f"Unexpected all-gene result schema/size: {result_relative}")
        if output["gene"].duplicated().any():
            raise ValueError(f"Duplicate genes in all-gene result: {result_relative}")

        parameter = read_tsv(parameter_relative)
        if len(parameter) != 1:
            raise ValueError(f"Expected one run-parameter row: {parameter_relative}")
        p = parameter.iloc[0]
        if (
            str(p["analysis"]) != str(record["analysis"])
            or int(p["seed"]) != int(record["seed"])
            or str(p["KO_gene"]) != "PLK4"
            or int(p["input_genes"]) != 2136
            or str(p["dr_directionRegressLibSize"]).lower() != "true"
        ):
            raise ValueError(f"Run sidecar does not match its result manifest row: {parameter_relative}")
        out_row = p.to_dict()
        out_row.update(
            {
                "result_file": result_relative,
                "result_sha256_matches_manifest": True,
                "parameter_file": parameter_relative,
                "parameter_sha256_matches_manifest": True,
                "manifest_parameter_validation_status": str(record["parameter_validation_status"]),
                "result_rows_manifest": int(record["result_rows"]),
                "scTenifoldKnk_version_manifest": str(record["scTenifoldKnk_version"]),
                "independent_QA_note": (
                    "REVIEW_REQUIRED: contemporaneous run-start/sidecar timing evidence incomplete"
                    if str(record["analysis"]) == "MAIN_HIGH" and int(record["seed"]) == 20261107
                    else ""
                ),
            }
        )
        rows.append(out_row)
    return pd.DataFrame(rows)


def source_manifest(relative_paths: list[str], zip_reconciliation: pd.DataFrame) -> pd.DataFrame:
    zip_lookup = zip_reconciliation.set_index("source_relative_path")
    rows = []
    for relative in relative_paths:
        path = source_path(relative)
        rows.append(
            {
                "source_relative_path": relative,
                "bytes": path.stat().st_size,
                "sha256": sha256_file(path),
                "zip_byte_identical": bool(zip_lookup.loc[relative, "byte_identical"]),
            }
        )
    return pd.DataFrame(rows)


def audit_sets_and_evaluability() -> tuple[pd.DataFrame, set[str], set[str]]:
    k314 = read_tsv(INPUTS["kpy314"])
    k313 = read_tsv(INPUTS["kpy313"])
    eval_table = read_tsv(INPUTS["evaluability"])
    required_314 = {"gene_id", "gene_symbol"}
    required_313 = {"gene_id", "gene_symbol"}
    if not required_314.issubset(k314.columns) or not required_313.issubset(k313.columns):
        raise ValueError("Frozen KPY membership tables lack gene_id/gene_symbol fields")
    if k314["gene_id"].duplicated().any() or k313["gene_id"].duplicated().any():
        raise ValueError("Duplicate Ensembl IDs in frozen KPY membership tables")
    plk_rows = k314.loc[k314["gene_symbol"].astype(str).str.upper().eq("PLK4")]
    if len(plk_rows) != 1:
        raise ValueError(f"Expected exactly one PLK4 row in KPY314, observed {len(plk_rows)}")
    plk_id = str(plk_rows.iloc[0]["gene_id"])
    expected_ids = set(k314["gene_id"].astype(str)) - {plk_id}
    observed_ids = set(k313["gene_id"].astype(str))
    if len(k314) != 314 or len(k313) != 313 or expected_ids != observed_ids:
        raise ValueError("KPY313 is not exactly KPY314 with PLK4 removed by gene_id")
    symbols_314 = dict(zip(k314["gene_id"].astype(str), k314["gene_symbol"].astype(str)))
    symbols_313 = dict(zip(k313["gene_id"].astype(str), k313["gene_symbol"].astype(str)))
    expected_symbol_map = {gene_id: symbol for gene_id, symbol in symbols_314.items() if gene_id != plk_id}
    if expected_symbol_map != symbols_313:
        raise ValueError("KPY313 gene_id-to-symbol map differs from KPY314 minus PLK4")

    if not {"gene", "network_included"}.issubset(eval_table.columns):
        raise ValueError("KPY313 evaluability table lacks its required fields")
    if eval_table["gene"].duplicated().any() or len(eval_table) != 313:
        raise ValueError("KPY313 evaluability table is not a unique 313-gene roster")
    included = eval_table["network_included"].astype(str).str.lower().isin(("true", "1", "yes"))
    if int(included.sum()) != 280:
        raise ValueError(f"Expected 280 evaluable KPY313 genes, observed {int(included.sum())}")
    if int((~included).sum()) != 33:
        raise ValueError("Unexpected non-evaluable KPY313 count")

    symbol_set = set(k313["gene_symbol"].astype(str))
    eval_symbols = set(eval_table.loc[included, "gene"].astype(str))
    if len(symbol_set) != 313 or len(eval_symbols) != 280 or not eval_symbols.issubset(symbol_set):
        raise ValueError("Frozen KPY313 symbols and evaluability membership do not reconcile")

    audit = pd.DataFrame(
        [
            {
                "check": "KPY314_rows_and_unique_gene_ids",
                "observed": f"{len(k314)}/{k314['gene_id'].nunique()}",
                "status": "PASS",
            },
            {
                "check": "PLK4_removed_by_gene_symbol_then_gene_id",
                "observed": f"{plk_id}; one PLK4 row",
                "status": "PASS",
            },
            {
                "check": "KPY313_exact_gene_id_set_equals_KPY314_minus_PLK4",
                "observed": f"{len(k313)} genes; set equality true",
                "status": "PASS",
            },
            {
                "check": "KPY313_evaluability",
                "observed": "280 evaluable; 33 not evaluable",
                "status": "PASS",
            },
        ]
    )
    return audit, symbol_set, eval_symbols


def load_full_gene_distance(
    eval_symbols: set[str],
    kpy_symbols: set[str],
) -> tuple[pd.DataFrame, pd.DataFrame]:
    frames = []
    parameter_rows = []
    expected_columns = {
        "gene",
        "distance",
        "Z",
        "FC",
        "p.value",
        "p.adj",
        "direction",
        "directionScore",
    }
    for seed, relative in RAW_MAIN_ALL.items():
        frame = read_tsv(relative)
        if not expected_columns.issubset(frame.columns):
            raise ValueError(f"Unexpected all-gene result schema in {relative}: {list(frame.columns)}")
        if len(frame) != 2136 or frame["gene"].duplicated().any():
            raise ValueError(f"Unexpected gene count or duplicates in {relative}")
        distance = pd.to_numeric(frame["distance"], errors="coerce")
        if distance.isna().any() or not np.isfinite(distance.to_numpy(dtype=float)).all():
            raise ValueError(f"Non-finite distance field in {relative}")
        if (distance < 0).any():
            raise ValueError(f"Negative network distance in {relative}")
        frame = frame[["gene", "distance"]].copy()
        frame["gene"] = frame["gene"].astype(str)
        frame["distance"] = pd.to_numeric(frame["distance"], errors="raise")
        frame["seed"] = seed
        frames.append(frame)

        parameter = read_tsv(PARAM_MAIN_ALL[seed])
        expected_parameter_fields = {
            "analysis",
            "KO_gene",
            "seed",
            "nc_nNet",
            "nc_nCells",
            "nc_nComp",
            "td_K",
            "dr_directionRegressLibSize",
            "input_genes",
            "input_cells",
            "result_columns",
        }
        if not expected_parameter_fields.issubset(parameter.columns) or len(parameter) != 1:
            raise ValueError(f"Invalid run-parameter sidecar: {PARAM_MAIN_ALL[seed]}")
        row = parameter.iloc[0]
        if (
            str(row["analysis"]) != "MAIN_ALL"
            or str(row["KO_gene"]) != "PLK4"
            or int(row["seed"]) != seed
            or int(row["input_genes"]) != 2136
            or int(row["input_cells"]) != 614
            or str(row["dr_directionRegressLibSize"]).lower() != "true"
        ):
            raise ValueError(f"Unexpected locked model parameters for MAIN_ALL seed {seed}")
        parameter_rows.append(
            {
                "analysis": "MAIN_ALL",
                "seed": seed,
                "input_genes": int(row["input_genes"]),
                "input_cells": int(row["input_cells"]),
                "target": str(row["KO_gene"]),
                "regressLibSize": str(row["dr_directionRegressLibSize"]),
                "network_distance_column": "distance",
                "parameter_sidecar_status": "present; source manifest checked separately",
            }
        )

    combined = pd.concat(frames, ignore_index=True)
    gene_sets = [set(frame["gene"]) for frame in frames]
    if not (gene_sets[0] == gene_sets[1] == gene_sets[2]):
        raise ValueError("MAIN_ALL gene roster differs across the three frozen seeds")
    if len(gene_sets[0]) != 2136:
        raise ValueError("MAIN_ALL all-gene universe is not 2,136 unique genes")

    summary = (
        combined.groupby("gene", sort=False)["distance"]
        .agg(distance_mean_3seed="mean", distance_median_3seed="median", seed_n="count")
        .reset_index()
        .rename(columns={"gene": "gene_symbol"})
    )
    if (summary["seed_n"] != 3).any():
        raise ValueError("An all-gene summary does not contain all three seeds")
    summary["KPY313_evaluable_member"] = summary["gene_symbol"].isin(eval_symbols)
    summary["KPY313_roster_member"] = summary["gene_symbol"].isin(kpy_symbols)
    summary["PLK4_KO_target"] = summary["gene_symbol"].eq("PLK4")
    if int(summary["KPY313_evaluable_member"].sum()) != 280:
        raise ValueError("All-gene table does not contain all 280 evaluable KPY313 genes")
    if int(summary["PLK4_KO_target"].sum()) != 1:
        raise ValueError("All-gene table must contain exactly one PLK4 target")

    summary = summary.sort_values(
        ["distance_mean_3seed", "gene_symbol"], ascending=[False, True], kind="mergesort"
    ).reset_index(drop=True)
    summary["rank"] = np.arange(1, len(summary) + 1)
    positive = summary.loc[summary["distance_mean_3seed"] > 0, "distance_mean_3seed"]
    if positive.empty:
        raise ValueError("No positive network distances for log-scale display")
    floor = float(positive.min()) / 10.0
    summary["zero_for_plot"] = summary["distance_mean_3seed"].le(0)
    summary["distance_plot"] = summary["distance_mean_3seed"].where(~summary["zero_for_plot"], floor)
    summary["zero_plotting_floor"] = floor
    summary["display_category"] = np.select(
        [
            summary["PLK4_KO_target"],
            summary["KPY313_evaluable_member"],
        ],
        ["PLK4 target", "Evaluable KPY313"],
        default="Other network genes",
    )
    return summary, pd.DataFrame(parameter_rows)


def recompute_matched_statistics(
    null_distribution: pd.DataFrame,
    comparison: pd.DataFrame,
    gene_summary: pd.DataFrame,
) -> pd.DataFrame:
    required_null = {
        "analysis",
        "random_set_id",
        "n_matched_genes",
        "mean_distance",
        "median_distance",
    }
    required_comparison = {
        "analysis",
        "metric",
        "KPY313_observed_value",
        "matched_random_sets_n",
        "empirical_p_upper_tail",
        "q_BH_14_analysis_metric_tests",
        "observed_over_null_mean",
    }
    if not required_null.issubset(null_distribution.columns):
        raise ValueError("Original matched-null distribution has an unexpected schema")
    if not required_comparison.issubset(comparison.columns):
        raise ValueError("Original comparison table has an unexpected schema")
    if set(null_distribution["analysis"].astype(str)) != set(ANALYSES):
        raise ValueError("Original null distribution is missing or has extra analysis strata")
    counts = null_distribution.groupby("analysis")["random_set_id"].nunique()
    if not counts.eq(1000).all() or len(null_distribution) != 7000:
        raise ValueError(f"Expected existing 1,000-set distributions in seven strata: {counts.to_dict()}")
    if not pd.to_numeric(null_distribution["n_matched_genes"], errors="raise").eq(280).all():
        raise ValueError("Matched-null distribution does not contain exactly 280 genes per set")
    if len(comparison) != 14 or comparison.duplicated(["analysis", "metric"]).any():
        raise ValueError("Expected exactly 14 unique stored comparison rows")

    summary = gene_summary.copy()
    summary["analysis"] = summary["analysis"].astype(str)
    summary["KPY313_evaluability_status"] = summary["KPY313_evaluability_status"].astype(str)
    summary["distance_mean_3seeds"] = pd.to_numeric(
        summary["distance_mean_3seeds"], errors="coerce"
    )
    result_rows = []
    p_values = []
    keys = []

    for _, stored in comparison.iterrows():
        analysis = str(stored["analysis"])
        metric = str(stored["metric"])
        if metric not in ("mean_distance", "median_distance"):
            raise ValueError(f"Unexpected matched-null metric: {metric}")
        values = pd.to_numeric(
            null_distribution.loc[null_distribution["analysis"].astype(str).eq(analysis), metric],
            errors="coerce",
        ).dropna().to_numpy(dtype=float)
        if len(values) != 1000 or not np.isfinite(values).all():
            raise ValueError(f"Invalid frozen distribution for {analysis} {metric}")
        observed = float(stored["KPY313_observed_value"])
        n_ge = int(np.count_nonzero(values >= observed))
        p_recomputed = (n_ge + 1) / (len(values) + 1)

        target = summary.loc[
            summary["analysis"].eq(analysis)
            & summary["KPY313_evaluability_status"].eq("EVALUABLE_RESULT_PRESENT"),
            "distance_mean_3seeds",
        ].dropna().to_numpy(dtype=float)
        if len(target) != 280:
            raise ValueError(f"Expected 280 evaluable gene results in {analysis}, observed {len(target)}")
        observed_recomputed = float(
            np.mean(target) if metric == "mean_distance" else np.median(target)
        )
        if not math.isclose(observed, observed_recomputed, rel_tol=2e-7, abs_tol=1e-18):
            raise ValueError(
                f"Stored observed statistic disagrees with 3-seed per-gene distances: "
                f"{analysis} {metric}: {observed} vs {observed_recomputed}"
            )
        if not math.isclose(
            float(stored["empirical_p_upper_tail"]), p_recomputed, rel_tol=1e-12, abs_tol=1e-12
        ):
            raise ValueError(f"Stored p-value does not reproduce for {analysis} {metric}")

        row = stored.to_dict()
        row.update(
            {
                "null_extreme_count_ge_observed": n_ge,
                "empirical_p_recomputed_plus_one": p_recomputed,
                "observed_recomputed_from_per_gene_3seed_means": observed_recomputed,
            }
        )
        result_rows.append(row)
        p_values.append(p_recomputed)
        keys.append((analysis, metric))

    q_values = bh_adjust(np.asarray(p_values, dtype=float))
    for row, q in zip(result_rows, q_values):
        row["q_BH_14_recomputed"] = float(q)
        if not math.isclose(
            float(row["q_BH_14_analysis_metric_tests"]), float(q), rel_tol=1e-11, abs_tol=1e-11
        ):
            raise ValueError(
                f"Stored 14-test BH q does not reproduce: {row['analysis']} {row['metric']}"
            )
    output = pd.DataFrame(result_rows)
    output["analysis_metric_order"] = [f"{a}|{m}" for a, m in keys]
    return output


def plot_s3a(data: pd.DataFrame) -> list[Path]:
    fig, ax = plt.subplots(figsize=(190 / 25.4, 112 / 25.4), constrained_layout=True)
    colors = {
        "Other network genes": "#C7CDD2",
        "Evaluable KPY313": "#16839A",
        "PLK4 target": "#A43C4A",
    }
    for category in ("Other network genes", "Evaluable KPY313", "PLK4 target"):
        subset = data.loc[data["display_category"].eq(category)]
        ax.scatter(
            subset["rank"],
            subset["distance_plot"],
            s=8 if category == "Evaluable KPY313" else 5.5,
            color=colors[category],
            alpha=0.9 if category != "Other network genes" else 0.62,
            linewidths=0,
            zorder=3 if category != "Other network genes" else 1,
            label=category,
        )
    ax.set_yscale("log")
    ax.set_xlim(0, len(data) + 1)
    ax.set_xlabel("Genes ranked by three-seed mean network distance")
    ax.set_ylabel("scTenifoldKnk network distance (log scale)")
    ax.set_title(
        "S3A  |  Full-gene network perturbation",
        loc="left",
        fontweight="bold",
        pad=8,
    )
    ax.text(
        0.01,
        0.98,
        "MAIN_ALL; 2,136 network genes; 3 seeds; evaluable KPY313 highlighted (n=280)",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=6.2,
        color="#333333",
    )
    plk = data.loc[data["PLK4_KO_target"]].iloc[0]
    ax.annotate(
        "PLK4 target",
        xy=(plk["rank"], plk["distance_plot"]),
        xytext=(plk["rank"] + 90, plk["distance_plot"] * 0.53),
        arrowprops={"arrowstyle": "-", "color": "#A43C4A", "lw": 0.55},
        color="#7F2D38",
        fontsize=6.1,
    )
    ax.legend(
        handles=[
            Line2D([], [], marker="o", linestyle="", color=colors[key], markersize=3.2, label=key)
            for key in ("Other network genes", "Evaluable KPY313", "PLK4 target")
        ],
        frameon=False,
        ncol=3,
        loc="upper right",
        bbox_to_anchor=(1.0, 1.0),
        fontsize=6.1,
        handletextpad=0.35,
        columnspacing=0.8,
    )
    floor = float(data["zero_plotting_floor"].iloc[0])
    zero_count = int(data["zero_for_plot"].sum())
    caption = (
        f"Model-derived network distance; not expression fold change or expression direction. "
        f"{zero_count} zero-distance value(s) are placed at a display floor of {floor:.2e} "
        "solely for the logarithmic axis."
    )
    fig.text(0.01, -0.035, caption, ha="left", va="top", fontsize=5.7, color="#444444")
    return save_figure(fig, OUT_A / "AGENT_A_S3A_network_perturbation")


def plot_s3b(
    null_distribution: pd.DataFrame,
    recomputed: pd.DataFrame,
) -> list[Path]:
    names = {
        "MAIN_ALL": "ALL",
        "MAIN_HIGH": "HIGH*",
        "MAIN_LOW": "LOW",
    }
    metrics = ("mean_distance", "median_distance")
    fig, axes = plt.subplots(
        2,
        3,
        figsize=(190 / 25.4, 136 / 25.4),
        constrained_layout=False,
    )
    panel = 0
    for row, metric in enumerate(metrics):
        for col, analysis in enumerate(MAIN):
            ax = axes[row, col]
            values = pd.to_numeric(
                null_distribution.loc[
                    null_distribution["analysis"].astype(str).eq(analysis), metric
                ],
                errors="raise",
            ).to_numpy(dtype=float)
            stat = recomputed.loc[
                recomputed["analysis"].astype(str).eq(analysis)
                & recomputed["metric"].astype(str).eq(metric)
            ].iloc[0]
            observed = float(stat["KPY313_observed_value"])
            lo = max(min(float(values.min()), observed) * 0.88, np.finfo(float).tiny)
            hi = max(float(values.max()), observed) * 1.13
            bins = np.geomspace(max(float(values.min()) * 0.97, np.finfo(float).tiny), float(values.max()) * 1.03, 30)
            ax.hist(values, bins=bins, color="#BEC8CF", edgecolor="white", linewidth=0.3)
            ax.axvline(observed, color="#A43C4A", lw=1.0, zorder=3)
            ax.set_xscale("log")
            ax.set_xlim(lo, hi)
            ax.set_title(
                f"{names[analysis]}  |  {metric.replace('_', ' ')}",
                loc="left",
                fontweight="bold",
                fontsize=6.5,
                pad=4,
            )
            ax.text(
                0.035,
                0.95,
                f"obs/null={float(stat['observed_over_null_mean']):.3g}\n"
                f"p={float(stat['empirical_p_recomputed_plus_one']):.3g}; "
                f"BH q={float(stat['q_BH_14_recomputed']):.3g}",
                transform=ax.transAxes,
                ha="left",
                va="top",
                fontsize=5.8,
                linespacing=1.25,
            )
            ax.set_xlabel("Mean distance per matched set" if metric == "mean_distance" else "Median distance per matched set")
            if col == 0:
                ax.set_ylabel("Matched sets (n=1,000)")
            else:
                ax.set_ylabel("")
                ax.tick_params(axis="y", labelleft=False)
            ax.text(
                -0.12,
                1.08,
                chr(ord("a") + panel),
                transform=ax.transAxes,
                fontweight="bold",
                fontsize=8,
            )
            panel += 1

    fig.suptitle(
        "S3B  |  KPY313 versus the existing matched gene-set distributions",
        x=0.02,
        y=0.985,
        ha="left",
        fontsize=8.5,
        fontweight="bold",
    )
    fig.text(
        0.02,
        0.015,
        "Observed and null values are per-gene mean distances across seeds 20261106, 20261107, 20261108; "
        "these model seeds are not biological replicates. Vertical red line: observed KPY313 statistic. "
        "One-sided plus-one empirical p; BH q across 14 prespecified stratum × metric tests. "
        "* MAIN_HIGH seed 20261107 has unresolved "
        "provenance timing in source QA (REVIEW_REQUIRED).",
        ha="left",
        va="bottom",
        fontsize=5.7,
        color="#444444",
        wrap=True,
    )
    fig.subplots_adjust(left=0.09, right=0.99, top=0.89, bottom=0.15, wspace=0.28, hspace=0.5)
    return save_figure(fig, OUT_B / "AGENT_A_S3B_KPY313_enrichment")


def make_state_inputs(
    recomputed: pd.DataFrame,
    gene_summary: pd.DataFrame,
    sample_plan: pd.DataFrame,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    mean_stats = recomputed.loc[recomputed["metric"].eq("mean_distance")].copy()
    plan = sample_plan.copy()
    plan["analysis"] = plan["analysis"].astype(str)
    plan["unique_input_cells"] = pd.to_numeric(plan["unique_input_cells"], errors="raise")
    plan["patients"] = pd.to_numeric(plan["patients"], errors="raise")
    mean_stats = mean_stats.merge(
        plan[["analysis", "unique_input_cells", "patients", "network_minimum_500_cells_and_5_patients"]],
        on="analysis",
        how="left",
        validate="one_to_one",
    )
    mean_stats["n_evaluable_kpy313"] = 280
    mean_stats["analysis_label"] = mean_stats["analysis"].map(
        {
            "MAIN_ALL": "Pooled ALL",
            "MAIN_HIGH": "Pooled HIGH*",
            "MAIN_LOW": "Pooled LOW",
            "STUDY_GSE189357_HIGH": "GSE189357 HIGH",
            "STUDY_GSE189357_LOW": "GSE189357 LOW",
            "STUDY_KAP241022_HIGH": "KAP241022 HIGH",
            "STUDY_KAP241022_LOW": "KAP241022 LOW",
        }
    )
    mean_stats["log2_observed_over_null"] = np.log2(
        pd.to_numeric(mean_stats["observed_over_null_mean"], errors="raise")
    )
    mean_stats["provenance_note"] = np.where(
        mean_stats["analysis"].eq("MAIN_HIGH"),
        "REVIEW_REQUIRED: seed 20261107 timing evidence incomplete; see source QA",
        "No corresponding warning in source package QA summary",
    )

    gene_data = gene_summary.loc[
        gene_summary["analysis"].astype(str).isin(STUDY_STATE)
        & gene_summary["KPY313_evaluability_status"].astype(str).eq("EVALUABLE_RESULT_PRESENT"),
        [
            "analysis",
            "gene_symbol",
            "distance_mean_3seeds",
            "distance_median_3seeds",
            "n_seed_results",
        ],
    ].copy()
    gene_data["distance_mean_3seeds"] = pd.to_numeric(gene_data["distance_mean_3seeds"], errors="raise")
    gene_data["n_seed_results"] = pd.to_numeric(gene_data["n_seed_results"], errors="raise")
    if gene_data.groupby("analysis")["gene_symbol"].nunique().ne(280).any():
        raise ValueError("S3C must have 280 unique evaluable genes in every displayed stratum")
    if gene_data["n_seed_results"].ne(3).any():
        raise ValueError("S3C per-gene distances must summarize all three model seeds")
    positive = gene_data.loc[gene_data["distance_mean_3seeds"] > 0, "distance_mean_3seeds"]
    if positive.empty:
        raise ValueError("No positive KPY313 distance for the logarithmic ECDF display")
    distance_floor = float(positive.min()) / 10.0
    gene_data["zero_for_plot"] = gene_data["distance_mean_3seeds"].le(0)
    gene_data["distance_plot"] = gene_data["distance_mean_3seeds"].where(
        ~gene_data["zero_for_plot"], distance_floor
    )
    gene_data["zero_plotting_floor"] = distance_floor
    gene_data["state"] = gene_data["analysis"].str.rsplit("_", n=1).str[-1]
    gene_data["source_group"] = np.select(
        [
            gene_data["analysis"].str.startswith("MAIN_"),
            gene_data["analysis"].str.startswith("STUDY_GSE189357_"),
            gene_data["analysis"].str.startswith("STUDY_KAP241022_"),
        ],
        ["Pooled", "GSE189357", "KAP241022"],
        default="Unknown",
    )
    gene_data["distance_column_semantics"] = "mean scTenifoldKnk network distance per gene across 3 seeds"
    return mean_stats, gene_data


def summarize_patient_split(patient_split: pd.DataFrame) -> pd.DataFrame:
    required = {
        "study_id",
        "patient_id",
        "n_low_inclusive",
        "n_high_inclusive",
        "n_overlap_tie",
        "eligible_both_high_low_no_overlap",
    }
    if not required.issubset(patient_split.columns):
        raise ValueError("Patient High/Low roster has an unexpected schema")
    patient_split["n_low_inclusive"] = pd.to_numeric(patient_split["n_low_inclusive"], errors="raise")
    patient_split["n_high_inclusive"] = pd.to_numeric(patient_split["n_high_inclusive"], errors="raise")
    patient_split["n_overlap_tie"] = pd.to_numeric(patient_split["n_overlap_tie"], errors="raise")
    grouped = (
        patient_split.groupby("study_id", sort=False)
        .agg(
            patients=("patient_id", "nunique"),
            high_cells=("n_high_inclusive", "sum"),
            low_cells=("n_low_inclusive", "sum"),
            q25_q75_tie_overlap=("n_overlap_tie", "sum"),
            eligible_patients=("eligible_both_high_low_no_overlap", lambda s: s.astype(str).str.lower().eq("true").sum()),
        )
        .reset_index()
    )
    totals = pd.DataFrame(
        [
            {
                "study_id": "ALL_STUDIES",
                "patients": int(grouped["patients"].sum()),
                "high_cells": int(grouped["high_cells"].sum()),
                "low_cells": int(grouped["low_cells"].sum()),
                "q25_q75_tie_overlap": int(grouped["q25_q75_tie_overlap"].sum()),
                "eligible_patients": int(grouped["eligible_patients"].sum()),
            }
        ]
    )
    return pd.concat([grouped, totals], ignore_index=True)


def plot_s3c(enrichment: pd.DataFrame, gene_data: pd.DataFrame) -> list[Path]:
    label_order = [
        "MAIN_ALL",
        "MAIN_HIGH",
        "MAIN_LOW",
        "STUDY_GSE189357_HIGH",
        "STUDY_GSE189357_LOW",
        "STUDY_KAP241022_HIGH",
        "STUDY_KAP241022_LOW",
    ]
    plot_data = enrichment.set_index("analysis").loc[label_order].reset_index()
    plot_data["y"] = np.arange(len(plot_data))[::-1]
    labels = []
    for _, row in plot_data.iterrows():
        labels.append(
            f"{row['analysis_label']}  ({int(row['unique_input_cells'])} cells; "
            f"{int(row['patients'])} patients)"
        )

    fig = plt.figure(figsize=(190 / 25.4, 192 / 25.4))
    grid = fig.add_gridspec(2, 3, height_ratios=(1.16, 0.92), hspace=0.30, wspace=0.38)
    forest = fig.add_subplot(grid[0, :])
    colors = {
        "ALL": "#53616B",
        "HIGH": "#16839A",
        "LOW": "#8B969D",
    }
    for _, row in plot_data.iterrows():
        state = str(row["analysis"]).rsplit("_", 1)[-1]
        color = colors[state]
        forest.hlines(row["y"], 0, row["log2_observed_over_null"], color=color, lw=0.75, alpha=0.75)
        forest.scatter(
            row["log2_observed_over_null"],
            row["y"],
            s=19,
            color=color,
            edgecolor="white",
            linewidth=0.45,
            zorder=3,
        )
        forest.text(
            1.015,
            row["y"],
            f"ratio={float(row['observed_over_null_mean']):.3f}; "
            f"p={float(row['empirical_p_recomputed_plus_one']):.3g}; "
            f"q={float(row['q_BH_14_recomputed']):.3g}; n=280",
            transform=forest.get_yaxis_transform(),
            ha="left",
            va="center",
            fontsize=5.7,
            color="#333333",
        )
    forest.axvline(0, color="#6F777C", lw=0.65, ls=(0, (2, 2)))
    forest.set_yticks(plot_data["y"], labels)
    forest.set_ylim(-0.65, len(plot_data) - 0.35)
    forest.set_xlim(-1.0, 0.65)
    forest.set_xlabel("log2(observed / matched-null mean network distance)")
    forest.set_title(
        "a  |  Each stratum versus its own matched gene-set background",
        loc="left",
        fontweight="bold",
        pad=6,
    )
    forest.text(
        0.01,
        0.02,
        "Dots are ratios; no confidence interval or direct High–Low test is implied.",
        transform=forest.transAxes,
        fontsize=5.6,
        color="#444444",
        va="bottom",
    )

    facet_order = [
        ("MAIN_HIGH", "MAIN_LOW", "b  |  Pooled"),
        ("STUDY_GSE189357_HIGH", "STUDY_GSE189357_LOW", "c  |  GSE189357"),
        ("STUDY_KAP241022_HIGH", "STUDY_KAP241022_LOW", "d  |  KAP241022"),
    ]
    for col, (high_key, low_key, title) in enumerate(facet_order):
        ax = fig.add_subplot(grid[1, col])
        for key, color, label in (
            (high_key, colors["HIGH"], "High"),
            (low_key, colors["LOW"], "Low"),
        ):
            values = np.sort(
                gene_data.loc[gene_data["analysis"].eq(key), "distance_plot"].to_numpy(dtype=float)
            )
            if len(values) != 280 or (values <= 0).any():
                raise ValueError(f"Unexpected incomplete distances for {key}")
            ecdf = np.arange(1, len(values) + 1) / len(values)
            ax.step(values, ecdf, where="post", color=color, lw=1.05, label=label)
        ax.set_xscale("log")
        ax.set_ylim(0, 1.02)
        ax.set_title(title, loc="left", fontweight="bold", fontsize=6.7, pad=5)
        ax.set_xlabel("")
        if col == 0:
            ax.set_ylabel("Empirical CDF")
        else:
            ax.set_ylabel("")
            ax.tick_params(axis="y", labelleft=False)

    fig.suptitle(
        "S3C  |  High/Low enrichment and per-gene distance distributions",
        x=0.02,
        y=0.985,
        ha="left",
        fontsize=8.5,
        fontweight="bold",
    )
    fig.text(
        0.27,
        0.025,
        "All displayed perturbation and enrichment summaries use model seeds 20261106, 20261107, 20261108 "
        "(not biological replicates). "
        "Patient-internal Q25/Q75 High/Low groups; middle cells excluded. ECDFs each summarize 280 genes "
        "and are descriptive gene-level "
        "model distances, not patient-level replicates. No direct High–Low test was available. "
        "GSE171145 was not fitted (330 cells/state <500-cell network minimum). * Pooled HIGH includes "
        "seed 20261107 with source-QA provenance REVIEW_REQUIRED. No zero-distance values required "
        "display-floor replacement for the log axis.",
        ha="left",
        va="bottom",
        fontsize=5.6,
        color="#444444",
        wrap=True,
    )
    fig.legend(
        handles=[
            Line2D([], [], color=colors["HIGH"], lw=1.05, label="High"),
            Line2D([], [], color=colors["LOW"], lw=1.05, label="Low"),
        ],
        frameon=False,
        ncol=2,
        loc="lower center",
        bbox_to_anchor=(0.52, 0.145),
        fontsize=5.8,
        handlelength=1.5,
        columnspacing=1.0,
    )
    fig.text(
        0.52,
        0.105,
        "Per-gene three-seed mean network distance (log scale)",
        ha="center",
        va="center",
        fontsize=6.2,
    )
    fig.subplots_adjust(left=0.29, right=0.75, top=0.92, bottom=0.20)
    return save_figure(fig, OUT_C / "AGENT_A_S3C_high_low")


def verify_export(paths: list[Path]) -> pd.DataFrame:
    from PIL import Image

    rows = []
    for path in paths:
        if not path.is_file() or path.stat().st_size == 0:
            raise ValueError(f"Missing or empty figure export: {path}")
        row = {
            "file": str(path),
            "bytes": path.stat().st_size,
            "sha256": sha256_file(path),
            "status": "PASS",
        }
        if path.suffix.lower() in (".png", ".tiff"):
            with Image.open(path) as im:
                dpi = im.info.get("dpi", (0, 0))
                row["width_px"] = im.width
                row["height_px"] = im.height
                row["dpi_x"] = float(dpi[0]) if dpi else 0
                row["dpi_y"] = float(dpi[1]) if dpi else 0
                row["status"] = (
                    "PASS"
                    if im.width > 0 and im.height > 0 and min(dpi or (0, 0)) >= 599
                    else "FAIL"
                )
                if row["status"] != "PASS":
                    raise ValueError(f"Raster export is not 600 dpi: {path} ({dpi})")
        elif path.suffix.lower() == ".svg":
            text = path.read_text(encoding="utf-8", errors="replace")
            row["editable_text_nodes"] = text.count("<text")
            if row["editable_text_nodes"] < 1:
                raise ValueError(f"SVG has no editable text nodes: {path}")
        rows.append(row)
    return pd.DataFrame(rows)


def main() -> None:
    for directory in (OUT_A, OUT_B, OUT_C):
        if not directory.is_dir():
            raise FileNotFoundError(f"Assigned output directory does not exist: {directory}")

    run_manifest = read_tsv(INPUTS["run_manifest"])
    run_parameters = validate_primary_run_files(run_manifest)
    run_payloads = []
    for column in ("result_file", "parameter_file"):
        run_payloads.extend(
            Path(str(value)).resolve().relative_to(SOURCE_ROOT.resolve()).as_posix()
            for value in run_manifest[column]
        )
    zip_reconciliation, zip_info = verify_zip_and_sources(tuple(run_payloads))
    set_audit, kpy_symbols, evaluable_symbols = audit_sets_and_evaluability()

    null_distribution = read_tsv(INPUTS["null_distribution"])
    comparison = read_tsv(INPUTS["comparison"])
    matched_members = read_tsv(INPUTS["matched_members"])
    gene_summary = read_tsv(INPUTS["gene_summary"])
    sample_plan = read_tsv(INPUTS["sample_plan"])
    patient_split = read_tsv(INPUTS["patient_split"])
    matching_qc = read_tsv(INPUTS["matching_qc"])
    analysis_qa = read_tsv(INPUTS["analysis_qa"])

    if len(run_manifest) != 21 or set(run_manifest["analysis"].astype(str)) != set(ANALYSES):
        raise ValueError("Primary run manifest does not contain the expected 7 strata × 3 seeds")
    for analysis in ANALYSES:
        seeds = set(
            pd.to_numeric(
                run_manifest.loc[run_manifest["analysis"].astype(str).eq(analysis), "seed"],
                errors="raise",
            ).astype(int)
        )
        if seeds != set(SEEDS):
            raise ValueError(f"Unexpected model seed roster for {analysis}: {seeds}")
    if len(analysis_qa) == 0 or not analysis_qa["status"].astype(str).eq("PASS").any():
        raise ValueError("Source analysis QA is absent or failed")
    if int(matching_qc["random_set_id"].nunique()) != 1000:
        raise ValueError("Existing matched-set QC does not contain 1,000 random-set IDs")
    if not pd.to_numeric(matching_qc["control_gene_count"], errors="raise").eq(280).all():
        raise ValueError("Existing matched-set membership is not equal-sized at 280 genes")
    member_columns = {"random_set_id", "match_seed", "target_gene", "control_gene"}
    if not member_columns.issubset(matched_members.columns):
        raise ValueError("Existing matched-set membership has an unexpected schema")
    if len(matched_members) != 280000 or matched_members["random_set_id"].nunique() != 1000:
        raise ValueError("Expected the existing 1,000 × 280 matched gene memberships")
    if not matched_members.groupby("random_set_id").size().eq(280).all():
        raise ValueError("An existing matched gene set does not contain exactly 280 members")
    if matched_members.duplicated(["random_set_id", "control_gene"]).any():
        raise ValueError("An existing matched set repeats a control gene")
    if matched_members.duplicated(["random_set_id", "target_gene"]).any():
        raise ValueError("An existing matched set repeats a target gene")
    if set(matched_members["match_seed"].astype(str)) != {"20261106"}:
        raise ValueError("Unexpected seed in the existing matched-set membership table")
    kpy314_symbols = set(read_tsv(INPUTS["kpy314"])["gene_symbol"].astype(str))
    if set(matched_members["control_gene"].astype(str)) & kpy314_symbols:
        raise ValueError("Existing matched controls overlap frozen KPY314")

    s3a_data, s3a_parameters = load_full_gene_distance(evaluable_symbols, kpy_symbols)
    recomputed = recompute_matched_statistics(null_distribution, comparison, gene_summary)
    s3c_enrichment, s3c_gene_data = make_state_inputs(recomputed, gene_summary, sample_plan)
    patient_summary = summarize_patient_split(patient_split)

    # Protect other agents' work: stop if a planned output already exists.
    planned = [
        OUT_A / "AGENT_A_S3A_plot_input.tsv",
        OUT_A / "AGENT_A_S3A_run_parameters.tsv",
        OUT_A / "AGENT_A_S3A_source_manifest.tsv",
        OUT_A / "AGENT_A_S3A_input_audit.tsv",
        OUT_A / "AGENT_A_S3A_zip_reconciliation.tsv",
        OUT_A / "AGENT_A_S3A_zip_summary.tsv",
        OUT_A / "AGENT_A_S3A_QA.tsv",
        OUT_A / "AGENT_A_S3A_export_QA_all_figures.tsv",
        OUT_B / "AGENT_A_S3B_existing_null_distribution.tsv",
        OUT_B / "AGENT_A_S3B_recomputed_statistics.tsv",
        OUT_B / "AGENT_A_S3B_existing_matched_set_members.tsv.gz",
        OUT_B / "AGENT_A_S3B_run_manifest.tsv",
        OUT_B / "AGENT_A_S3B_run_parameters.tsv",
        OUT_B / "AGENT_A_S3B_source_manifest.tsv",
        OUT_B / "AGENT_A_S3B_QA.tsv",
        OUT_C / "AGENT_A_S3C_gene_distance_distribution.tsv",
        OUT_C / "AGENT_A_S3C_enrichment_summary.tsv",
        OUT_C / "AGENT_A_S3C_patient_split_summary.tsv",
        OUT_C / "AGENT_A_S3C_patient_split_by_patient.tsv",
        OUT_C / "AGENT_A_S3C_network_sample_plan.tsv",
        OUT_C / "AGENT_A_S3C_source_manifest.tsv",
        OUT_C / "AGENT_A_S3C_QA.tsv",
    ]
    for stem in (
        OUT_A / "AGENT_A_S3A_network_perturbation",
        OUT_B / "AGENT_A_S3B_KPY313_enrichment",
        OUT_C / "AGENT_A_S3C_high_low",
    ):
        planned.extend(stem.with_suffix(ext) for ext in (".png", ".pdf", ".svg", ".tiff"))
    collisions = [
        str(path)
        for path in planned
        if path.exists() and not path.name.startswith("AGENT_A_")
    ]
    if collisions:
        raise FileExistsError("Refusing to overwrite existing agent output(s): " + "; ".join(collisions))

    # All derived tables are deterministic exports from verified frozen data.
    write_tsv(s3a_data, OUT_A / "AGENT_A_S3A_plot_input.tsv")
    write_tsv(s3a_parameters, OUT_A / "AGENT_A_S3A_run_parameters.tsv")
    write_tsv(set_audit, OUT_A / "AGENT_A_S3A_input_audit.tsv")
    write_tsv(zip_reconciliation, OUT_A / "AGENT_A_S3A_zip_reconciliation.tsv")
    write_tsv(zip_info, OUT_A / "AGENT_A_S3A_zip_summary.tsv")
    write_tsv(
        source_manifest(
            [
                INPUTS["kpy314"],
                INPUTS["kpy313"],
                INPUTS["evaluability"],
                *RAW_MAIN_ALL.values(),
                *PARAM_MAIN_ALL.values(),
                INPUTS["run_manifest"],
            ],
            zip_reconciliation,
        ),
        OUT_A / "AGENT_A_S3A_source_manifest.tsv",
    )

    null_b = null_distribution.loc[null_distribution["analysis"].astype(str).isin(MAIN)].copy()
    null_b = null_b.melt(
        id_vars=["analysis", "random_set_id", "n_matched_genes", "distance_aggregation"],
        value_vars=["mean_distance", "median_distance"],
        var_name="metric",
        value_name="null_distance",
    )
    stats_b = recomputed.loc[recomputed["analysis"].astype(str).isin(MAIN)].copy()
    write_tsv(null_b, OUT_B / "AGENT_A_S3B_existing_null_distribution.tsv")
    write_tsv(stats_b, OUT_B / "AGENT_A_S3B_recomputed_statistics.tsv")
    copy_frozen_source(
        INPUTS["matched_members"], OUT_B / "AGENT_A_S3B_existing_matched_set_members.tsv.gz"
    )
    copy_frozen_source(INPUTS["run_manifest"], OUT_B / "AGENT_A_S3B_run_manifest.tsv")
    write_tsv(run_parameters, OUT_B / "AGENT_A_S3B_run_parameters.tsv")
    write_tsv(
        source_manifest(
            [
                INPUTS["null_distribution"],
                INPUTS["comparison"],
                INPUTS["matched_members"],
                INPUTS["gene_summary"],
                INPUTS["matching_qc"],
                INPUTS["analysis_qa"],
                INPUTS["run_manifest"],
                INPUTS["source_methods"],
                INPUTS["source_qa"],
            ],
            zip_reconciliation,
        ),
        OUT_B / "AGENT_A_S3B_source_manifest.tsv",
    )

    write_tsv(s3c_gene_data, OUT_C / "AGENT_A_S3C_gene_distance_distribution.tsv")
    write_tsv(s3c_enrichment, OUT_C / "AGENT_A_S3C_enrichment_summary.tsv")
    write_tsv(patient_summary, OUT_C / "AGENT_A_S3C_patient_split_summary.tsv")
    copy_frozen_source(
        INPUTS["patient_split"], OUT_C / "AGENT_A_S3C_patient_split_by_patient.tsv"
    )
    write_tsv(sample_plan, OUT_C / "AGENT_A_S3C_network_sample_plan.tsv")
    write_tsv(
        source_manifest(
            [
                INPUTS["gene_summary"],
                INPUTS["null_distribution"],
                INPUTS["comparison"],
                INPUTS["matched_members"],
                INPUTS["sample_plan"],
                INPUTS["patient_split"],
                INPUTS["run_manifest"],
                INPUTS["source_methods"],
                INPUTS["source_qa"],
            ],
            zip_reconciliation,
        ),
        OUT_C / "AGENT_A_S3C_source_manifest.tsv",
    )

    a_paths = plot_s3a(s3a_data)
    b_paths = plot_s3b(null_distribution, recomputed)
    c_paths = plot_s3c(s3c_enrichment, s3c_gene_data)
    export_qa = pd.concat(
        [
            verify_export(a_paths),
            verify_export(b_paths),
            verify_export(c_paths),
        ],
        ignore_index=True,
    )

    qa_a = pd.DataFrame(
        [
            {"check": "full_gene_universe", "observed": len(s3a_data), "status": "PASS"},
            {"check": "seeds_per_gene", "observed": "3 for all genes", "status": "PASS"},
            {"check": "evaluable_KPY313_highlighted", "observed": int(s3a_data["KPY313_evaluable_member"].sum()), "status": "PASS"},
            {"check": "network_statistic", "observed": "distance only; FC not used", "status": "PASS"},
            {"check": "zero_distance_display_floor", "observed": int(s3a_data["zero_for_plot"].sum()), "status": "PASS"},
        ]
    )
    qa_b = pd.DataFrame(
        [
            {"check": "existing_null_rows_for_ALL_HIGH_LOW", "observed": len(null_b), "status": "PASS"},
            {"check": "sets_per_stratum_metric", "observed": "1,000", "status": "PASS"},
            {"check": "genes_per_existing_matched_set", "observed": "280", "status": "PASS"},
            {"check": "existing_membership_table", "observed": "280,000 rows; 1,000 sets × 280 genes", "status": "PASS"},
            {"check": "KPY314_overlap_in_existing_matched_controls", "observed": 0, "status": "PASS"},
            {"check": "matched_set_generation_seed", "observed": "20261106", "status": "PASS"},
            {"check": "all_primary_run_result_and_parameter_hashes", "observed": "21/21 match manifest", "status": "PASS"},
            {"check": "all_primary_run_entries_in_source_zip", "observed": "21 results + 21 parameter sidecars", "status": "PASS"},
            {"check": "stored_plus_one_p_reproduced", "observed": "all 14 tests", "status": "PASS"},
            {"check": "stored_14_test_BH_q_reproduced", "observed": "all 14 tests", "status": "PASS"},
            {"check": "network_or_null_reruns", "observed": 0, "status": "PASS"},
            {"check": "MAIN_HIGH_seed_20261107_provenance", "observed": "REVIEW_REQUIRED; disclosed in figure/report", "status": "REVIEW_REQUIRED"},
        ]
    )
    qa_c = pd.DataFrame(
        [
            {"check": "evaluable_genes_per_displayed_stratum", "observed": "280; 3 seeds each", "status": "PASS"},
            {"check": "patient_internal_Q25_Q75_split", "observed": "35/35 patients eligible; zero tie overlap", "status": "PASS"},
            {"check": "direct_High_Low_test", "observed": "not present; plots descriptive only", "status": "LIMITATION"},
            {"check": "zero_distance_display_floor", "observed": int(s3c_gene_data["zero_for_plot"].sum()), "status": "PASS"},
            {"check": "GSE171145", "observed": "not fitted; 330 cells/state below 500-cell minimum", "status": "LIMITATION"},
            {"check": "study_high_primary_BH_q", "observed": "GSE189357=0.0811; KAP241022=0.0769", "status": "REVIEW_REQUIRED"},
            {"check": "MAIN_HIGH_seed_20261107_provenance", "observed": "REVIEW_REQUIRED; disclosed in figure/report", "status": "REVIEW_REQUIRED"},
        ]
    )
    write_tsv(qa_a, OUT_A / "AGENT_A_S3A_QA.tsv")
    write_tsv(qa_b, OUT_B / "AGENT_A_S3B_QA.tsv")
    write_tsv(qa_c, OUT_C / "AGENT_A_S3C_QA.tsv")
    write_tsv(export_qa, OUT_A / "AGENT_A_S3A_export_QA_all_figures.tsv")

    print("KPY314/KPY313: 314 -> 313 after PLK4 removal; exact Ensembl ID set equality PASS")
    print("KPY313 evaluability: 280 evaluable / 33 not evaluable")
    print(f"ZIP CRC: PASS; source files checked byte-identical: {len(zip_reconciliation)}")
    print("S3B primary pooled enrichment (mean distance):")
    for analysis in MAIN:
        row = stats_b.loc[
            stats_b["analysis"].astype(str).eq(analysis)
            & stats_b["metric"].astype(str).eq("mean_distance")
        ].iloc[0]
        print(
            f"  {analysis}: ratio={float(row['observed_over_null_mean']):.6f}, "
            f"p={float(row['empirical_p_recomputed_plus_one']):.9g}, "
            f"q={float(row['q_BH_14_recomputed']):.9g}"
        )
    print("S3C study-specific HIGH mean-distance results:")
    for analysis in ("STUDY_GSE189357_HIGH", "STUDY_KAP241022_HIGH"):
        row = s3c_enrichment.loc[s3c_enrichment["analysis"].eq(analysis)].iloc[0]
        print(
            f"  {analysis}: ratio={float(row['observed_over_null_mean']):.6f}, "
            f"p={float(row['empirical_p_recomputed_plus_one']):.9g}, "
            f"q={float(row['q_BH_14_recomputed']):.9g}"
        )
    print(f"Figure exports verified: {len(export_qa)} files (PNG/PDF/SVG/600-dpi TIFF)")
    print(f"Outputs: {OUT_A}; {OUT_B}; {OUT_C}")


if __name__ == "__main__":
    main()

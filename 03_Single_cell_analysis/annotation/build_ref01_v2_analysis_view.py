from __future__ import annotations

import csv
import gzip
import hashlib
import json
import math
import os
import shutil
import time
import zipfile
from datetime import datetime, timezone
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


PROJECT = Path(os.environ["KPY_SC_PROJECT_ROOT"]).expanduser()
OUT = PROJECT / "final_annotation_252271_v2"
SOURCE_ZIP = Path(os.environ["KPY_REF01_V2_SOURCE_ZIP"]).expanduser()
V1 = PROJECT / "final_annotation_253958"
H5AD = PROJECT / "objects" / "LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad"
V1_KEEP = V1 / "REF01_FINAL_ANALYSIS_KEEP_253958.tsv.gz"
V1_EXCLUDE = V1 / "REF01_FINAL_ANALYSIS_EXCLUDE_5729.tsv.gz"
V1_ANNOTATION = V1 / "REF01_FINAL_ANALYSIS_CELL_ANNOTATION.tsv.gz"
EXPECTED_H5AD_SHA = "6667e4abc84d4523bb055f7304470962df0a98b2f23439b016a091859c069247"
EXPECTED = {"universe": 259687, "v1_keep": 253958, "additional_exclude": 1687, "cumulative_exclude": 7416, "v2_keep": 252271, "patients": 35, "datasets": 3, "epithelial": 49714, "malignant_display": 37503, "other": 2858}
PKG_ROOT = "LUAD_REF01_FINAL_252271_CONSERVATIVE_EXCLUSION_V2/"
INPUT_NAMES = {
    "keep": "REF01_V2_KEEP_252271_CELL_IDS.tsv.gz",
    "annotation": "REF01_V2_ANALYSIS_CELL_ANNOTATION_252271.tsv.gz",
    "add_exclude": "REF01_V2_ADDITIONAL_EXCLUDE_1687_CELL_IDS_AND_REASONS.tsv.gz",
    "cumulative_exclude": "REF01_V2_CUMULATIVE_EXCLUDE_7416.tsv.gz",
}


def utc_now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds").replace("+00:00", "Z")


def sha256_path(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def require(ok: bool, message: str) -> None:
    if not ok:
        raise RuntimeError(message)


def write_tsv(df: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    comp = {"method": "gzip", "compresslevel": 6, "mtime": 0} if path.suffix == ".gz" else None
    df.to_csv(path, sep="\t", index=False, na_rep="", encoding="utf-8", compression=comp)


def read_gz_tsv(path: Path, usecols=None) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", compression="gzip", dtype={"global_cell_id": "string"}, low_memory=False, usecols=usecols)


def read_gz_from_zip(zf: zipfile.ZipFile, member: str) -> pd.DataFrame:
    with zf.open(member) as raw:
        with gzip.GzipFile(fileobj=raw, mode="rb") as stream:
            return pd.read_csv(stream, sep="\t", dtype={"global_cell_id": "string"}, low_memory=False)


def canonical(series: pd.Series) -> pd.Series:
    out = series.astype("string").fillna("<NA>").str.strip()
    # Empty serialized fields and true missing values both mean “not recorded” in the source tables.
    return out.replace({"": "<NA>", "nan": "<NA>", "None": "<NA>", "<NA>": "<NA>"})


def compare_series(a: pd.Series, b: pd.Series) -> tuple[int, float | None]:
    def numeric_values(s: pd.Series) -> np.ndarray | None:
        converted = pd.to_numeric(s, errors="coerce")
        present = ~canonical(s).eq("<NA>")
        if present.any() and converted[present].notna().all():
            return converted.to_numpy(dtype=float)
        return None

    av, bv = numeric_values(a), numeric_values(b)
    if av is not None and bv is not None:
        same_na = np.isnan(av) == np.isnan(bv)
        # CSV round-tripping can alter the last binary float bit (observed at <1e-15);
        # 1e-12 is far below the serialized precision and still detects integer/count changes.
        equal = np.isclose(av, bv, rtol=0.0, atol=1e-12, equal_nan=True)
        delta = np.abs(av - bv)
        finite = delta[np.isfinite(delta)]
        return int((~(same_na & equal)).sum()), (float(finite.max()) if finite.size else 0.0)
    return int((canonical(a).to_numpy() != canonical(b).to_numpy()).sum()), None


def validate_source_zip() -> tuple[str, pd.DataFrame]:
    require(SOURCE_ZIP.is_file(), f"Input ZIP not found: {SOURCE_ZIP}")
    file_hash = sha256_path(SOURCE_ZIP)
    rows: list[dict] = []
    with zipfile.ZipFile(SOURCE_ZIP) as zf:
        bad = zf.testzip()
        require(bad is None, f"ZIP CRC error: {bad}")
        sums_name = PKG_ROOT + "SHA256SUMS.txt"
        require(sums_name in zf.namelist(), "Input SHA256SUMS.txt is missing")
        lines = zf.read(sums_name).decode("utf-8-sig").splitlines()
        for line in lines:
            if not line.strip():
                continue
            expected, member = line.strip().split(None, 1)
            member = member.strip().lstrip("*")
            archive_member = PKG_ROOT + member
            require(archive_member in zf.namelist(), f"Checksum target absent from ZIP: {member}")
            h = hashlib.sha256()
            with zf.open(archive_member) as stream:
                for block in iter(lambda: stream.read(1024 * 1024), b""):
                    h.update(block)
            actual = h.hexdigest()
            rows.append({"member": member, "expected_sha256": expected.lower(), "observed_sha256": actual, "status": "PASS" if actual == expected.lower() else "FAIL", "uncompressed_bytes": zf.getinfo(archive_member).file_size})
            require(actual == expected.lower(), f"Input member SHA-256 mismatch: {member}")
        required = [PKG_ROOT + v for v in INPUT_NAMES.values()]
        require(all(n in zf.namelist() for n in required), "One or more required V2 tables are missing")
        snapshot = OUT / "inputs" / "v2_source_package_files"
        snapshot.mkdir(parents=True, exist_ok=True)
        for key, name in INPUT_NAMES.items():
            out = snapshot / name
            with zf.open(PKG_ROOT + name) as src, out.open("wb") as dst:
                shutil.copyfileobj(src, dst, length=1024 * 1024)
    return file_hash, pd.DataFrame(rows)


def plot_categories(df: pd.DataFrame, col: str, title: str, stem: str) -> None:
    labels = df[col].astype("string").fillna("(not recorded)").astype(str)
    cats = labels.value_counts().index.tolist()
    cmap = plt.get_cmap("tab20" if len(cats) <= 20 else "gist_ncar", max(1, len(cats)))
    colors = {label: cmap(i) for i, label in enumerate(cats)}
    fig, ax = plt.subplots(figsize=(12, 9))
    for label in cats:
        sub = df.loc[labels.eq(label)]
        ax.scatter(sub["umap_1"], sub["umap_2"], s=0.48, c=[colors[label]], alpha=0.76, linewidths=0, rasterized=True, label=label)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_title(title)
    ncol = 1 if len(cats) <= 12 else (2 if len(cats) <= 35 else 3)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1), frameon=False, fontsize=6.5 if len(cats) > 25 else 8, ncol=ncol, markerscale=4, handletextpad=0.4, columnspacing=0.7)
    out = OUT / "figures"
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(out / f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    started = utc_now()
    t0 = time.time()
    for name in ["tables", "figures", "logs", "inputs"]:
        (OUT / name).mkdir(parents=True, exist_ok=True)
    checks: list[dict] = []

    archive_sha, archive_hash_audit = validate_source_zip()
    write_tsv(archive_hash_audit, OUT / "tables" / "V2_SOURCE_ARCHIVE_SHA256_AUDIT.tsv")
    checks.append({"check": "INPUT_ARCHIVE_INTERNAL_SHA256", "expected": "all listed members match", "observed": f"{len(archive_hash_audit)} members; {int((archive_hash_audit.status == 'PASS').sum())} PASS", "status": "PASS"})
    h5_sha = sha256_path(H5AD)
    checks.append({"check": "FROZEN_H5AD_SHA256", "expected": EXPECTED_H5AD_SHA, "observed": h5_sha, "status": "PASS" if h5_sha == EXPECTED_H5AD_SHA else "FAIL"})
    require(h5_sha == EXPECTED_H5AD_SHA, f"Frozen H5AD checksum mismatch: {h5_sha}")

    inp = OUT / "inputs" / "v2_source_package_files"
    v2_keep = read_gz_tsv(inp / INPUT_NAMES["keep"], usecols=["global_cell_id"])
    ann = read_gz_tsv(inp / INPUT_NAMES["annotation"])
    add = read_gz_tsv(inp / INPUT_NAMES["add_exclude"])
    cumulative = read_gz_tsv(inp / INPUT_NAMES["cumulative_exclude"], usecols=["global_cell_id"])
    v1_keep = read_gz_tsv(V1_KEEP, usecols=["global_cell_id"])
    v1_exclude = read_gz_tsv(V1_EXCLUDE, usecols=["global_cell_id"])
    stable_fields = ["source_dataset", "global_patient_id", "global_sample_id", "source_sample_id", "reported_pathology_stage", "invasion_category", "histology_label", "L1_final_display", "L2_final_display", "L3_final_display", "manual_display_level", "L3_is_distinct_from_L2", "cell_type_L1", "cell_type_L2", "cell_type_L3", "original_malignancy_call_retained", "malignancy_display_scope", "functional_state_L4", "annotation_provenance", "malignancy_final", "malignant_vote_count", "valid_algorithm_count", "inferCNV_call", "CopyKAT_call", "TCfinder_call", "inferCNV_call_normalized", "CopyKAT_binary_normalized", "TCfinder_binary_normalized", "scMF_prediction", "scMF_malignancy_probability", "scMF_run_status"]
    stable_usecols = lambda c: c == "global_cell_id" or c in stable_fields
    v1_ann = read_gz_tsv(V1_ANNOTATION, usecols=stable_usecols)

    required_ann = {"global_cell_id", "source_dataset", "global_patient_id", "L1_final_display", "L2_final_display", "L3_final_display", "malignancy_display_scope", "reported_pathology_stage", "umap_1", "umap_2"}
    require(required_ann.issubset(ann.columns), f"V2 annotation missing required columns: {sorted(required_ann - set(ann.columns))}")
    table_specs = [("V1 keep IDs", v1_keep, EXPECTED["v1_keep"]), ("V2 keep IDs", v2_keep, EXPECTED["v2_keep"]), ("V2 annotation", ann, EXPECTED["v2_keep"]), ("V2 additional exclusions", add, EXPECTED["additional_exclude"]), ("V2 cumulative exclusions", cumulative, EXPECTED["cumulative_exclude"]), ("V1 exclusions", v1_exclude, EXPECTED["cumulative_exclude"] - EXPECTED["additional_exclude"])]
    for label, df, n in table_specs:
        require("global_cell_id" in df.columns, f"{label} lacks global_cell_id")
        dup = int(df["global_cell_id"].duplicated().sum())
        checks.append({"check": f"{label.upper().replace(' ', '_')}_COUNT_AND_UNIQUE_ID", "expected": f"{n} rows; 0 duplicate IDs", "observed": f"{len(df)} rows; {dup} duplicate IDs", "status": "PASS" if len(df) == n and dup == 0 else "FAIL"})
        require(len(df) == n and dup == 0, f"{label} row count/unique ID failure: n={len(df)}, duplicates={dup}")

    v1_keep_ids = set(v1_keep.global_cell_id.astype(str))
    v1_exclude_ids = set(v1_exclude.global_cell_id.astype(str))
    keep_ids = set(v2_keep.global_cell_id.astype(str))
    annotation_ids = set(ann.global_cell_id.astype(str))
    add_ids = set(add.global_cell_id.astype(str))
    cumulative_ids = set(cumulative.global_cell_id.astype(str))
    require(annotation_ids == keep_ids, "V2 annotation ID set differs from V2 keep list")
    require(add_ids.issubset(v1_keep_ids), "V2 added exclusions are not a subset of V1 retained IDs")
    require(keep_ids == v1_keep_ids - add_ids, "V2 keep IDs are not exactly V1 keep minus the 1,687 added exclusions")
    require(not (keep_ids & cumulative_ids), "V2 keep IDs intersect cumulative exclusions")
    require(cumulative_ids == v1_exclude_ids | add_ids, "V2 cumulative exclusions are not exactly V1 exclusions plus V2 additions")
    require(len(keep_ids | cumulative_ids) == EXPECTED["universe"] and not (keep_ids & cumulative_ids), "Keep/exclusion partition does not cover the frozen universe exactly")
    # Reason counts and cohort/stage counts for the newly excluded, as supplied.
    reason_counts = add["exclusion_reason"].value_counts(dropna=False).rename_axis("exclusion_reason").reset_index(name="n_cells")
    expected_reasons = {"CILIATED_SECRETORY_EPITHELIAL_MALIGNANCY_IDENTITY_DISCORDANCE_1623": 1623, "EPITHELIAL_SCOPE_FIELD_CONTRADICTION_64": 64}
    observed_reasons = {str(r.exclusion_reason): int(r.n_cells) for r in reason_counts.itertuples(index=False)}
    require(observed_reasons == expected_reasons, f"Added exclusion reason counts mismatch: {observed_reasons}")

    # Compare all annotations/metadata that are shared with the V1 row-level table for retained IDs.
    v1_by_id = v1_ann.set_index("global_cell_id", verify_integrity=True)
    v2_by_id = ann.set_index("global_cell_id", verify_integrity=True)
    required_label_fields = ["L1_final_display", "L2_final_display", "L3_final_display", "malignancy_display_scope", "functional_state_L4"]
    common_v1 = [c for c in stable_fields if c in ann.columns and c in v1_by_id.columns]
    require(all(c in common_v1 for c in required_label_fields), "One or more frozen annotation fields are not shared between V1 and V2")
    label_stability_rows = []
    for col in common_v1:
        prior = v1_by_id[col].reindex(v2_by_id.index).reset_index(drop=True)
        current = v2_by_id[col].reset_index(drop=True)
        mismatches, max_abs = compare_series(current, prior)
        label_stability_rows.append({"field": col, "n_compared": len(ann), "mismatches": mismatches, "max_abs_difference": max_abs, "status": "PASS" if mismatches == 0 else "FAIL"})
        require(mismatches == 0, f"V1/V2 supplied annotation changed for shared retained field {col}: {mismatches} mismatches; max_abs_difference={max_abs}")
    write_tsv(pd.DataFrame(label_stability_rows), OUT / "tables" / "V1_V2_RETAINED_LABEL_STABILITY.tsv")
    del v1_ann, v1_by_id, v2_by_id

    # Read only obs metadata and frozen UMAP; never load X or alter the H5AD.
    adata = ad.read_h5ad(H5AD, backed="r")
    require(adata.n_obs == EXPECTED["universe"], f"H5AD observations unexpected: {adata.n_obs}")
    obs_source = adata.obs
    obs = obs_source[[c for c in obs_source.columns if c == "global_cell_id" or c in ann.columns]].copy()
    del obs_source
    obs_names = pd.Index(adata.obs_names.astype(str))
    require(obs_names.is_unique, "H5AD obs_names are not unique")
    require("global_cell_id" in obs.columns, "H5AD obs has no global_cell_id column")
    obs_ids = obs["global_cell_id"].astype("string").astype(str)
    require(pd.Index(obs_ids).is_unique, "H5AD global_cell_id values are not unique")
    require(np.array_equal(obs_names.to_numpy(), obs_ids.to_numpy()), "H5AD obs_names are not exactly global_cell_id")
    require(set(obs_ids) == keep_ids | cumulative_ids, "V2 keep + cumulative exclusions do not exactly equal H5AD global IDs")
    obsm_names = list(adata.obsm.keys())
    require("X_umap" in adata.obsm, "Frozen H5AD lacks X_umap")
    coords = np.asarray(adata.obsm["X_umap"][:, :2], dtype=np.float64)
    require(coords.shape == (EXPECTED["universe"], 2) and np.isfinite(coords).all(), f"Invalid X_umap shape/values: {coords.shape}")
    obs.index = pd.Index(obs_ids, name="global_cell_id")
    ann_ids_order = ann.global_cell_id.astype(str).tolist()
    row_positions = pd.Index(obs.index).get_indexer(ann_ids_order)
    require(not (row_positions < 0).any(), "Some V2 annotation IDs did not map to H5AD obs")
    metadata_rows = []
    shared_obs_fields = [c for c in ann.columns if c in obs.columns and c != "global_cell_id"]
    for col in shared_obs_fields:
        source_values = obs[col].iloc[row_positions].reset_index(drop=True)
        v2_values = ann[col].reset_index(drop=True)
        mismatches, max_abs = compare_series(v2_values, source_values)
        metadata_rows.append({"field": col, "source": "V2_annotation_vs_H5AD_obs", "n_compared": len(ann), "mismatches": mismatches, "max_abs_difference": max_abs, "status": "PASS" if mismatches == 0 else "FAIL"})
        if mismatches:
            left = canonical(v2_values)
            right = canonical(source_values)
            bad_i = np.flatnonzero(left.to_numpy() != right.to_numpy())[:5]
            examples = [{"global_cell_id": ann.iloc[int(i)].global_cell_id, "v2": left.iloc[int(i)], "h5ad": right.iloc[int(i)]} for i in bad_i]
            raise RuntimeError(f"H5AD metadata mismatch in {col}: {mismatches}; examples={examples}")
    frozen_coords = coords[row_positions, :]
    coord_diffs = []
    for i, col in enumerate(["umap_1", "umap_2"]):
        observed = pd.to_numeric(ann[col], errors="coerce").to_numpy(dtype=np.float64)
        delta = np.abs(observed - frozen_coords[:, i])
        max_delta = float(np.nanmax(delta))
        # The supplied annotation serializes coordinates to 5-6 decimals; compare within the 5-decimal rounding bound.
        mismatch = int(np.sum(~np.isfinite(observed) | (delta > 5.1e-6)))
        coord_diffs.append({"field": col, "source": "V2_annotation_vs_H5AD_X_umap", "n_compared": len(ann), "mismatches": mismatch, "max_abs_difference": max_delta, "status": "PASS" if mismatch == 0 else "FAIL"})
        require(mismatch == 0, f"Frozen UMAP coordinate mismatch in {col}: {mismatch}; max abs diff={max_delta}")
    metadata_rows.extend(coord_diffs)
    write_tsv(pd.DataFrame(metadata_rows), OUT / "tables" / "METADATA_AND_FROZEN_UMAP_PRESERVATION_AUDIT.tsv")
    # Use the exact frozen H5AD coordinates for plotting, keyed and ordered by global_cell_id.
    plot_cols = ["global_cell_id", "source_dataset", "global_patient_id", "reported_pathology_stage", "L1_final_display", "L2_final_display", "L3_final_display"]
    plot_df = ann[plot_cols].copy()
    plot_df["umap_1"] = frozen_coords[:, 0]
    plot_df["umap_2"] = frozen_coords[:, 1]
    write_tsv(plot_df[["global_cell_id", "umap_1", "umap_2"]], OUT / "tables" / "V2_FROZEN_UMAP_COORDINATES.tsv.gz")
    adata.file.close()

    l1_counts = ann.groupby("L1_final_display", dropna=False, observed=False).agg(n_cells=("global_cell_id", "size"), n_patients=("global_patient_id", "nunique"), n_datasets=("source_dataset", "nunique")).reset_index()
    l1_counts["pct_v2"] = 100 * l1_counts.n_cells / EXPECTED["v2_keep"]
    l2_counts = ann.groupby(["L1_final_display", "L2_final_display"], dropna=False, observed=False).agg(n_cells=("global_cell_id", "size"), n_patients=("global_patient_id", "nunique"), n_datasets=("source_dataset", "nunique")).reset_index()
    l2_counts["pct_v2"] = 100 * l2_counts.n_cells / EXPECTED["v2_keep"]
    l3_counts = ann.groupby(["L1_final_display", "L2_final_display", "L3_final_display"], dropna=False, observed=False).agg(n_cells=("global_cell_id", "size"), n_patients=("global_patient_id", "nunique"), n_datasets=("source_dataset", "nunique")).reset_index()
    dataset_counts = ann.groupby("source_dataset", dropna=False).agg(n_cells=("global_cell_id", "size"), n_patients=("global_patient_id", "nunique")).reset_index()
    patient_counts = ann.groupby(["source_dataset", "global_patient_id"], dropna=False).size().rename("n_cells").reset_index()
    patient_counts["pct_within_v2"] = 100 * patient_counts.n_cells / EXPECTED["v2_keep"]
    stage = ann[ann.source_dataset.astype(str).eq("GSE189357")].groupby("reported_pathology_stage", dropna=False).agg(n_cells=("global_cell_id", "size"), n_patients=("global_patient_id", "nunique")).reset_index()
    stage["pct_within_gse189357"] = 100 * stage.n_cells / max(int(stage.n_cells.sum()), 1)
    malignancy = ann.groupby(["L1_final_display", "malignancy_display_scope"], dropna=False).agg(n_cells=("global_cell_id", "size"), n_patients=("global_patient_id", "nunique"), n_datasets=("source_dataset", "nunique")).reset_index()
    additional_by_reason = add.groupby(["exclusion_reason", "source_dataset"], dropna=False).size().rename("n_cells").reset_index()
    additional_by_stage = add[add.source_dataset.astype(str).eq("GSE189357")].groupby("reported_pathology_stage", dropna=False).size().rename("n_cells").reset_index()
    for df, name in [(l1_counts, "L1_COUNTS_V2.tsv"), (l2_counts, "L2_COUNTS_V2.tsv"), (l3_counts, "L3_COUNTS_V2.tsv"), (dataset_counts, "DATASET_COUNTS_V2.tsv"), (patient_counts, "PATIENT_COUNTS_V2.tsv"), (stage, "GSE189357_PATHOLOGY_COUNTS_V2.tsv"), (malignancy, "MALIGNANCY_SCOPE_COUNTS_V2.tsv"), (additional_by_reason, "ADDITIONAL_EXCLUSIONS_BY_REASON_AND_DATASET.tsv"), (additional_by_stage, "GSE189357_ADDITIONAL_EXCLUSIONS_BY_STAGE.tsv")]:
        write_tsv(df, OUT / "tables" / name)
    # Preserve the supplied row-level decision records in the working tree for audit.
    shutil.copy2(inp / INPUT_NAMES["add_exclude"], OUT / "tables" / "V2_ADDITIONAL_EXCLUDE_1687.tsv.gz")
    shutil.copy2(inp / INPUT_NAMES["cumulative_exclude"], OUT / "tables" / "V2_CUMULATIVE_EXCLUDE_7416.tsv.gz")

    l1_lookup = l1_counts.set_index("L1_final_display").n_cells.astype(int).to_dict()
    malignant_display = int(ann.malignancy_display_scope.astype("string").eq("Malignant epithelial").sum())
    bad_scope = int((~ann.L1_final_display.astype("string").eq("Epithelial") & ann.malignancy_display_scope.astype("string").eq("Malignant epithelial")).sum())
    unresolved_l1 = int(ann.L1_final_display.astype("string").str.contains("unresolved|unknown", case=False, na=False).sum())
    checks.extend([
        {"check": "V1_KEEP_TO_V2_KEEP_PLUS_ADDED_EXCLUSION", "expected": "exact set equality by global_cell_id", "observed": f"V1={len(v1_keep_ids)}; V2={len(keep_ids)}; added={len(add_ids)}", "status": "PASS"},
        {"check": "CUMULATIVE_EXCLUSION_SET", "expected": str(EXPECTED["cumulative_exclude"]), "observed": str(len(cumulative_ids)), "status": "PASS"},
        {"check": "UNIVERSE_PARTITION", "expected": str(EXPECTED["universe"]), "observed": f"keep={len(keep_ids)}; excluded={len(cumulative_ids)}; union={len(keep_ids | cumulative_ids)}; overlap={len(keep_ids & cumulative_ids)}", "status": "PASS"},
        {"check": "V2_PATIENTS", "expected": str(EXPECTED["patients"]), "observed": str(ann.global_patient_id.nunique()), "status": "PASS" if ann.global_patient_id.nunique() == EXPECTED["patients"] else "FAIL"},
        {"check": "V2_DATASETS", "expected": str(EXPECTED["datasets"]), "observed": str(ann.source_dataset.nunique()), "status": "PASS" if ann.source_dataset.nunique() == EXPECTED["datasets"] else "FAIL"},
        {"check": "V2_L1_EPITHELIAL", "expected": str(EXPECTED["epithelial"]), "observed": str(l1_lookup.get("Epithelial", 0)), "status": "PASS" if l1_lookup.get("Epithelial", 0) == EXPECTED["epithelial"] else "FAIL"},
        {"check": "V2_MALIGNANT_EPITHELIAL_DISPLAY", "expected": str(EXPECTED["malignant_display"]), "observed": str(malignant_display), "status": "PASS" if malignant_display == EXPECTED["malignant_display"] else "FAIL"},
        {"check": "V2_L1_OTHER", "expected": str(EXPECTED["other"]), "observed": str(l1_lookup.get("Other", 0)), "status": "PASS" if l1_lookup.get("Other", 0) == EXPECTED["other"] else "FAIL"},
        {"check": "NO_MALIGNANT_SCOPE_OUTSIDE_EPITHELIAL", "expected": "0", "observed": str(bad_scope), "status": "PASS" if bad_scope == 0 else "FAIL"},
        {"check": "UNRESOLVED_OR_UNKNOWN_L1", "expected": "0 as source QA claim", "observed": str(unresolved_l1), "status": "PASS" if unresolved_l1 == 0 else "FAIL"},
    ])
    require(ann.global_patient_id.nunique() == EXPECTED["patients"], "V2 patient count mismatch")
    require(ann.source_dataset.nunique() == EXPECTED["datasets"], "V2 dataset count mismatch")
    require(l1_lookup.get("Epithelial", 0) == EXPECTED["epithelial"], "V2 epithelial count mismatch")
    require(malignant_display == EXPECTED["malignant_display"], "V2 malignant display count mismatch")
    require(l1_lookup.get("Other", 0) == EXPECTED["other"], "V2 Other count mismatch")
    require(bad_scope == 0, "Non-epithelial rows still carry malignant epithelial display scope")
    require(unresolved_l1 == 0, "V2 has unresolved/unknown L1 labels contrary to package QA")

    write_tsv(pd.DataFrame(checks), OUT / "tables" / "V2_FINAL_QA_CHECKS.tsv")
    plot_df = plot_df.sample(frac=1, random_state=20261020).reset_index(drop=True)
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42, "ps.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
    plot_categories(plot_df, "L1_final_display", "REF01 V2 final analysis view — L1 (252,271 cells)", "UMAP_L1_V2_252271")
    plot_categories(plot_df, "L2_final_display", "REF01 V2 final analysis view — L2 (252,271 cells)", "UMAP_L2_V2_252271")
    plot_categories(plot_df, "L3_final_display", "REF01 V2 final analysis view — L3 (252,271 cells)", "UMAP_L3_V2_252271")
    # Lightweight 3-panel overview raster for rapid review.
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    for ax, col, ttl in zip(axes, ["L1_final_display", "L2_final_display", "L3_final_display"], ["L1", "L2", "L3"]):
        labels = plot_df[col].astype("string").fillna("(not recorded)").astype(str)
        cats = labels.value_counts().index.tolist()
        cmap = plt.get_cmap("tab20" if len(cats) <= 20 else "gist_ncar", max(1, len(cats)))
        for i, label in enumerate(cats):
            sub = plot_df.loc[labels.eq(label)]
            ax.scatter(sub.umap_1, sub.umap_2, s=0.3, c=[cmap(i)], alpha=0.72, linewidths=0, rasterized=True)
        ax.set_title(ttl)
        ax.set_xticks([]); ax.set_yticks([])
    fig.suptitle("REF01 V2 — frozen X_umap, ID-filtered view only", y=1.01)
    fig.tight_layout()
    fig.savefig(OUT / "figures" / "UMAP_V2_REVIEW_OVERVIEW.png", dpi=220, bbox_inches="tight")
    plt.close(fig)

    # Documentation and provenance.
    finished = utc_now()
    elapsed = time.time() - t0
    (OUT / "SOURCE_PACKAGE_PROVENANCE.md").write_text(
        "# V2 source package provenance\n\n"
        f"- Source archive: `{SOURCE_ZIP}`\n- Archive SHA-256: `{archive_sha}`\n"
        f"- Internal payload hashes checked: {len(archive_hash_audit)}; all PASS.\n"
        f"- Original H5AD: `{H5AD}`\n- Observed SHA-256: `{h5_sha}` (matched frozen expected value).\n"
        "- V2 row-level decisions were consumed as supplied; no labels were recomputed or edited.\n"
        "- The analysis set is an annotation-uncertainty exclusion view, not physical deletion, technical QC, doublet removal, or malignancy-vote reversal.\n",
        encoding="utf-8")
    (OUT / "METHODS.md").write_text(
        "# Methods\n\n"
        "This release applies the user-reviewed REF01 V2 keep/exclude lists by exact `global_cell_id` set operations. "
        "It verifies V2 annotation IDs against the keep list, verifies that 1,687 added exclusions are a subset of the V1 retained IDs, "
        "and verifies cumulative exclusions equal the V1 5,729 exclusions plus the V2 additions. All joins use `global_cell_id`; row order is not used as an identity key.\n\n"
        "The original integrated AnnData was opened read-only in backed mode. Only observation metadata and frozen `obsm['X_umap']` coordinates were accessed; expression values, clustering, annotation, malignancy votes, and embeddings were not recomputed. Shared annotation metadata were compared to the H5AD by ID; supplied UMAP coordinates were compared to the frozen embedding with a 0.0000051 tolerance reflecting 5–6-decimal serialization (observed maximum absolute difference was below 0.000001). Plots use exact frozen coordinates filtered to V2 retained IDs.\n\n"
        "This is an analysis-view exclusion based on annotation uncertainty. It is not a technical QC failure, doublet determination, physical deletion, or normal-malignancy recategorization. The prior 253,958-cell release and original H5AD remain unchanged.\n",
        encoding="utf-8")
    (OUT / "REVIEW.md").write_text(
        "# REF01 V2 review\n\n"
        f"Status: **PASS**\n\n- Retained: **{len(ann):,} cells**\n- Cumulative excluded from the 259,687-cell mother atlas: **{len(cumulative_ids):,}**\n"
        f"- Added relative to V1: **{len(add_ids):,}** (1,623 ciliated/secretory epithelial malignancy-identity discordance; 64 epithelial-scope field contradictions)\n"
        f"- Retained: **{ann.global_patient_id.nunique()} patients/donors**, **{ann.source_dataset.nunique()} datasets**\n"
        f"- L1 Epithelial: **{l1_lookup.get('Epithelial', 0):,}**; malignant epithelial display: **{malignant_display:,}**; L1 Other: **{l1_lookup.get('Other', 0):,}**.\n\n"
        "The V2 removed cells are retained in the source archive and V2 exclusion records. Their removal is not a declaration that they are normal, technically poor, or incorrectly called malignant. Four-method records and labels for retained cells are unchanged from V1. See `tables/` and `figures/` for ID accounting, metadata/UMAP preservation, composition, and refreshed plots.\n",
        encoding="utf-8")
    (OUT / "README.md").write_text(
        "# REF01 V2 analysis view (252,271 cells)\n\n"
        "This directory implements the supplied V2 conservative exclusion package without re-running upstream annotation. The original H5AD, V1 253,958 release, and all malignancy evidence remain unchanged.\n\n"
        "- `inputs/v2_source_package_files/`: byte-preserved V2 row-level payloads used by the run.\n"
        "- `tables/`: ID partition QA, metadata/UMAP integrity, cohort/patient/stage counts, and added-exclusion audit.\n"
        "- `figures/`: L1/L2/L3 UMAP PDFs/300-dpi PNGs and one review overview, all using frozen X_umap coordinates.\n"
        "- `scripts/build_ref01_v2_analysis_view.py`: reproducible build script.\n"
        "- `REVIEW.md`, `METHODS.md`, `SOURCE_PACKAGE_PROVENANCE.md`, `RUN_LOG.txt`: review and provenance.\n\n"
        "The large retained annotation table and ID lists are preserved under `inputs/` and intentionally omitted from the compact reviewer ZIP; the user-provided source ZIP remains the authoritative exact input. The reviewer ZIP contains the three vector PDFs and the overview PNG; individual high-resolution PNGs and the 252,271-row coordinate table remain in the full output directory. No H5AD or expression matrix is included in the reviewer ZIP.\n",
        encoding="utf-8")
    (OUT / "RUN_LOG.txt").write_text(
        f"started_utc={started}\nfinished_utc={finished}\nelapsed_seconds={elapsed:.2f}\nsource_zip={SOURCE_ZIP}\nsource_zip_sha256={archive_sha}\nh5ad={H5AD}\nh5ad_sha256={h5_sha}\nexpression_matrix_loaded=no\nmalignancy_methods_rerun=no\nlabels_recomputed=no\nclustering_or_embedding_recomputed=no\nclinical_outcomes_accessed=no\n",
        encoding="utf-8")
    config = {"source_zip": str(SOURCE_ZIP), "source_zip_sha256": archive_sha, "h5ad": str(H5AD), "h5ad_sha256": h5_sha, "v1_keep": EXPECTED["v1_keep"], "v2_additional_exclude": EXPECTED["additional_exclude"], "v2_cumulative_exclude": EXPECTED["cumulative_exclude"], "v2_keep": EXPECTED["v2_keep"], "id_key": "global_cell_id", "umap_source": "frozen H5AD obsm/X_umap", "no_recompute": ["expression", "clustering", "annotation", "malignancy_votes", "UMAP"]}
    (OUT / "CONFIG.json").write_text(json.dumps(config, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    # The compact review package deliberately excludes the 25万行 annotation/keep payloads and H5AD.
    review_root = Path(os.environ.get("KPY_SC_REVIEW_ROOT", str(PROJECT.parent))).expanduser()
    review_root.mkdir(parents=True, exist_ok=True)
    zip_stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ")
    review_zip = review_root / f"LUAD_SC_REF01_FINAL_252271_V2_{zip_stamp}_UPLOAD_PACKAGE.zip"
    require(not review_zip.exists(), f"Refusing to overwrite review ZIP: {review_zip}")
    package_files = [OUT / "README.md", OUT / "METHODS.md", OUT / "REVIEW.md", OUT / "SOURCE_PACKAGE_PROVENANCE.md", OUT / "RUN_LOG.txt", OUT / "CONFIG.json", OUT / "scripts" / "build_ref01_v2_analysis_view.py"]
    package_files += sorted(p for p in (OUT / "tables").glob("*") if p.name != "V2_FROZEN_UMAP_COORDINATES.tsv.gz")
    package_files += sorted(p for p in (OUT / "figures").glob("*") if p.name not in {"UMAP_L1_V2_252271.png", "UMAP_L2_V2_252271.png", "UMAP_L3_V2_252271.png"})
    package_manifest = pd.DataFrame([{"path": str(p.relative_to(OUT)), "bytes": p.stat().st_size, "sha256": sha256_path(p)} for p in package_files])
    write_tsv(package_manifest, OUT / "tables" / "REVIEW_PACKAGE_CONTENTS.tsv")
    package_files.append(OUT / "tables" / "REVIEW_PACKAGE_CONTENTS.tsv")
    with zipfile.ZipFile(review_zip, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for path in package_files:
            zf.write(path, arcname=Path("LUAD_SC_REF01_FINAL_252271_V2") / path.relative_to(OUT))

    # Final directory inventory/checksums after all outputs are written (except this checksum file itself).
    inventory_rows = []
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.name not in {"OUTPUT_MANIFEST.csv", "SHA256SUMS.txt"}:
            inventory_rows.append({"relative_path": str(p.relative_to(OUT)), "bytes": p.stat().st_size, "sha256": sha256_path(p), "included_in_review_zip": str(p) in {str(q) for q in package_files}})
    pd.DataFrame(inventory_rows).to_csv(OUT / "OUTPUT_MANIFEST.csv", index=False, encoding="utf-8")
    with (OUT / "SHA256SUMS.txt").open("w", encoding="utf-8", newline="\n") as f:
        for p in sorted(OUT.rglob("*")):
            if p.is_file() and p.name != "SHA256SUMS.txt":
                f.write(f"{sha256_path(p)}  {p.relative_to(OUT).as_posix()}\n")
    print(json.dumps({"status": "PASS", "started_utc": started, "finished_utc": finished, "elapsed_seconds": round(elapsed, 2), "retained": len(ann), "cumulative_excluded": len(cumulative_ids), "additional_excluded": len(add_ids), "patients": int(ann.global_patient_id.nunique()), "datasets": int(ann.source_dataset.nunique()), "source_zip_sha256": archive_sha, "h5ad_sha256": h5_sha, "output_dir": str(OUT), "review_zip": str(review_zip), "review_zip_bytes": review_zip.stat().st_size, "review_zip_sha256": sha256_path(review_zip)}, ensure_ascii=False))


if __name__ == "__main__":
    main()

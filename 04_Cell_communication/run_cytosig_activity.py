from __future__ import annotations

import hashlib
import json
import os
import sys
import warnings
from pathlib import Path

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.cluster.hierarchy import dendrogram, leaves_list, linkage
from scipy.stats import rankdata, wilcoxon

ROOT = Path(r"external_data/KPY_FIG3G_CYTOSIG_R1_20261026T153353Z")
H5AD = Path(r"external_data/KPY_FGHI_IO_20261023T181424Z/integration/objects/LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad")
ROSTER_PATH = ROOT / "01_inputs" / "FROZEN_HIGH_LOW_CELL_ROSTER.tsv.gz"
CYTOSIG_ROOT = ROOT / "07_runtime" / "CytoSig_source"
CYTOSIG_OUTLIB = ROOT / "07_runtime" / "official_python"
SIGNATURE_SOURCE = CYTOSIG_ROOT / "CytoSig" / "signature.centroid"
RESULTS = ROOT / "02_results"
FIGURES = ROOT / "03_figure"
INPUTS = ROOT / "01_inputs"
REVIEW = ROOT / "05_review"
LOG = ROOT / "06_logs" / "cytosig_analysis.log"

for folder in [RESULTS, FIGURES, INPUTS, REVIEW, LOG.parent]:
    folder.mkdir(parents=True, exist_ok=True)
for path in [H5AD, ROSTER_PATH, SIGNATURE_SOURCE, CYTOSIG_OUTLIB / "ridge_significance.cp311-win_amd64.pyd"]:
    if not path.is_file():
        raise FileNotFoundError(path)

# Task-process-only DLL resolution for the locally compiled official CytoSig extension.
DLL_DIRS = [
    r"external_data/ANACONDA", r"external_data/ANACONDA/Library/bin",
    r"external_data/ANACONDA/pkgs/gsl-2.6-hdfb1a43_2/Library/bin",
    r"external_data/ANACONDA/pkgs/libcblas-3.11.0-11_h2a3cdd5_mkl/Library/bin",
    r"external_data/ANACONDA/pkgs/mkl-2026.1.0-hac47afa_235/Library/bin",
]
DLL_HANDLES = [os.add_dll_directory(p) for p in DLL_DIRS if Path(p).is_dir()]
os.environ["PATH"] = os.pathsep.join([p for p in DLL_DIRS + [os.environ.get("PATH", "")] if p])
sys.path.insert(0, str(CYTOSIG_OUTLIB))
sys.path.insert(0, str(CYTOSIG_ROOT))
import CytoSig  # noqa: E402


def log(message: str) -> None:
    line = f"[{pd.Timestamp.now(tz='UTC').isoformat()}] {message}"
    print(line, flush=True)
    with LOG.open("a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def quantile_normalize_columns(matrix: np.ndarray) -> np.ndarray:
    """Quantile-normalize profile columns using mean order statistics."""
    if matrix.ndim != 2 or not np.isfinite(matrix).all():
        raise ValueError("Quantile-normalization input must be a finite 2D matrix.")
    target = np.sort(matrix, axis=0).mean(axis=1)
    out = np.empty_like(matrix, dtype=np.float64)
    rank_axis = np.arange(1, matrix.shape[0] + 1, dtype=np.float64)
    for j in range(matrix.shape[1]):
        ranks = rankdata(matrix[:, j], method="average")
        out[:, j] = np.interp(ranks, rank_axis, target)
    return out


def bh_adjust(p_values: np.ndarray) -> np.ndarray:
    p = np.asarray(p_values, dtype=float)
    n = len(p)
    order = np.argsort(p)
    adjusted_sorted = p[order] * n / np.arange(1, n + 1)
    adjusted_sorted = np.minimum.accumulate(adjusted_sorted[::-1])[::-1]
    adjusted = np.empty_like(adjusted_sorted)
    adjusted[order] = np.clip(adjusted_sorted, 0.0, 1.0)
    return adjusted


log("Starting CytoSig patient-by-group inference from frozen full-cohort cell roster.")
roster = pd.read_csv(ROSTER_PATH, sep="\t", compression="gzip", low_memory=False)
required = {"cell_id", "patient_id_frozen", "sender_group"}
if not required.issubset(roster.columns):
    raise ValueError(f"Frozen roster missing required fields: {sorted(required - set(roster.columns))}")
roster = roster.loc[roster.sender_group.isin(["KPY_HIGH", "KPY_LOW"])].copy()
if roster.cell_id.duplicated().any():
    raise ValueError("Frozen high/low roster contains duplicate cell IDs.")
if roster.patient_id_frozen.isna().any():
    raise ValueError("Patient ID missing from frozen roster.")

adata = ad.read_h5ad(H5AD, backed="r")
if "counts" not in adata.layers:
    raise ValueError("Frozen H5AD has no counts layer.")
if "canonical_gene_symbol" in adata.var.columns:
    genes = pd.Index(adata.var["canonical_gene_symbol"].astype(str).str.strip(), name="gene_symbol")
else:
    genes = pd.Index(adata.var_names.astype(str), name="gene_symbol")
if genes.has_duplicates or genes.isna().any() or (genes.str.len() == 0).any():
    raise ValueError("Gene symbols are not one-to-one and complete in the frozen H5AD.")

obs_names = pd.Index(adata.obs_names.astype(str))
row_ids = obs_names.get_indexer(roster.cell_id.astype(str))
if np.any(row_ids < 0):
    raise ValueError(f"{int(np.sum(row_ids < 0))} frozen cells are absent from the H5AD.")
roster["h5ad_row"] = row_ids
sort_order = np.argsort(row_ids, kind="mergesort")
roster = roster.iloc[sort_order].reset_index(drop=True)
row_ids = row_ids[sort_order]
if not np.all(np.diff(row_ids) > 0):
    raise ValueError("H5AD row mapping is not unique after sorting.")

counts_view = adata.layers["counts"][row_ids, :]
counts = counts_view.tocsr() if sp.issparse(counts_view) else sp.csr_matrix(counts_view)
if counts.shape != (len(roster), adata.n_vars):
    raise ValueError(f"Counts slice shape mismatch: {counts.shape}")
if not np.isfinite(counts.data).all() or np.any(counts.data < 0):
    raise ValueError("Counts layer contains negative or non-finite entries.")
counts_integer_like = bool(np.allclose(counts.data, np.rint(counts.data), atol=1e-6))
log(f"Loaded {counts.shape[0]} frozen cells x {counts.shape[1]} genes from counts layer; integer_like={counts_integer_like}.")

profile_rows = []
pseudobulk_arrays = []
group_positions = roster.groupby(["patient_id_frozen", "sender_group"], sort=True).indices
for (patient_id, group), positions in group_positions.items():
    positions = np.asarray(positions, dtype=int)
    summed = np.asarray(counts[positions, :].sum(axis=0)).ravel().astype(np.float64)
    library_size = float(summed.sum())
    if not np.isfinite(library_size) or library_size <= 0:
        raise ValueError(f"Non-positive pseudobulk library size: {patient_id} {group}")
    profile_id = f"{patient_id}|{group}"
    pseudobulk_arrays.append(summed)
    dataset = str(patient_id).split("::", 1)[0] if "::" in str(patient_id) else "UNKNOWN"
    sample_col = "sample_id_frozen" if "sample_id_frozen" in roster.columns else None
    profile_rows.append({
        "profile_id": profile_id,
        "patient_id": str(patient_id),
        "dataset": dataset,
        "upkpy_group": str(group),
        "n_cells": int(len(positions)),
        "n_source_samples": int(roster.iloc[positions][sample_col].nunique(dropna=True)) if sample_col else pd.NA,
        "pseudobulk_library_size": library_size,
        "detected_genes": int(np.count_nonzero(summed)),
    })

profile_meta = pd.DataFrame(profile_rows).sort_values(["patient_id", "upkpy_group"]).reset_index(drop=True)
profile_id_order = profile_meta.profile_id.tolist()
bulk_counts = np.vstack(pseudobulk_arrays)
if bulk_counts.shape[0] != len(profile_meta):
    raise RuntimeError("Pseudobulk count arrays and metadata are not aligned.")
# profile_meta sorting may alter order: reconstruct the matrix by its own profile order.
profile_ids_unsorted = [row["profile_id"] for row in profile_rows]
row_lookup = {profile_id: i for i, profile_id in enumerate(profile_ids_unsorted)}
bulk_counts = bulk_counts[[row_lookup[p] for p in profile_id_order], :]
if len(profile_meta) != 70:
    raise ValueError(f"Expected 70 patient-group profiles (35 paired patients), found {len(profile_meta)}.")

group_n = roster.groupby(["patient_id_frozen", "sender_group"]).size().unstack(fill_value=0)
if not {"KPY_HIGH", "KPY_LOW"}.issubset(group_n.columns):
    raise ValueError("At least one frozen group is absent from the patient-level roster.")
if not ((group_n["KPY_HIGH"] > 0) & (group_n["KPY_LOW"] > 0)).all():
    raise ValueError("Frozen roster contains unpaired patients.")
if group_n.shape[0] != 35:
    raise ValueError(f"Expected 35 paired patients; found {group_n.shape[0]}.")

library_sizes = bulk_counts.sum(axis=1, keepdims=True)
cpm = bulk_counts / library_sizes * 1_000_000.0
log2_cpm10 = np.log2(cpm / 10.0 + 1.0)
log2_cpm10_qn = quantile_normalize_columns(log2_cpm10.T).T
if not np.isfinite(log2_cpm10_qn).all():
    raise ValueError("Normalized CytoSig input contains non-finite values.")

profile_meta.to_csv(RESULTS / "PATIENT_GROUP_CYTOSIG_INPUT_QC.tsv", sep="\t", index=False)
group_n.rename_axis("patient_id").reset_index().to_csv(INPUTS / "PATIENT_GROUP_CELL_COUNTS.tsv", sep="\t", index=False)
roster.drop(columns=["h5ad_row"], errors="ignore").to_csv(INPUTS / "FROZEN_HIGH_LOW_CELL_ROSTER.tsv.gz", sep="\t", index=False, compression="gzip")
bulk_counts_frame = pd.DataFrame(bulk_counts.T, index=genes, columns=profile_id_order)
bulk_counts_frame.index.name = "gene_symbol"
bulk_counts_frame.to_csv(RESULTS / "CYTOSIG_PATIENT_GROUP_PSEUDOBULK_COUNTS.tsv.gz", sep="\t", compression="gzip")
input_frame = pd.DataFrame(log2_cpm10_qn.T, index=genes, columns=profile_id_order)
input_frame.index.name = "gene_symbol"
input_frame.to_csv(RESULTS / "CYTOSIG_INPUT_LOG2_CPM10_QUANTILE_NORM.tsv.gz", sep="\t", compression="gzip")

signature = pd.read_csv(SIGNATURE_SOURCE, sep="\t", index_col=0)
signature.index = signature.index.astype(str).str.strip()
signature.columns = signature.columns.astype(str).str.strip()
if signature.index.has_duplicates or signature.columns.has_duplicates:
    raise ValueError("CytoSig signature has duplicate genes or cytokine names.")
if signature.shape[1] != 43:
    raise ValueError(f"Expected original 43-signature high-confidence CytoSig resource; found {signature.shape[1]}.")
if "expand" in SIGNATURE_SOURCE.name.lower():
    raise ValueError("Expanded CytoSig signature is prohibited for this analysis.")
common_genes = signature.index.intersection(input_frame.index, sort=False)
if len(common_genes) < 10:
    raise ValueError(f"Too few common genes for CytoSig inference: {len(common_genes)}")
signature = signature.loc[common_genes]
input_frame = input_frame.loc[common_genes, profile_id_order]
if not np.isfinite(signature.to_numpy(dtype=float)).all():
    raise ValueError("CytoSig signature contains non-finite values.")

signature_copy = INPUTS / "CYTOSIG_HIGH_CONFIDENCE_43_SIGNATURE.centroid"
if not signature_copy.exists():
    import shutil
    shutil.copy2(SIGNATURE_SOURCE, signature_copy)

log(f"Running official CytoSig: {signature.shape[0]} common genes, {signature.shape[1]} cytokines, {input_frame.shape[1]} patient-group profiles, alpha=10000, nrand=1000.")
beta, std_err, z_score, profile_p = CytoSig.ridge_significance_test(
    signature,
    input_frame,
    alpha=10_000,
    alternative="two-sided",
    nrand=1000,
    cnt_thres=10,
    flag_normalize=True,
    flag_const=False,
    verbose=True,
)
if not all(isinstance(x, pd.DataFrame) for x in [beta, std_err, z_score, profile_p]):
    raise TypeError("Official CytoSig returned an unexpected output type.")
if beta.shape != (43, 70) or not beta.index.equals(pd.Index(signature.columns)):
    raise ValueError(f"Unexpected CytoSig activity matrix shape or cytokine order: {beta.shape}")
if beta.columns.tolist() != profile_id_order:
    raise ValueError("CytoSig output profile columns do not match the frozen profile order.")
for name, frame in [("beta", beta), ("std_err", std_err), ("z_score", z_score), ("profile_p", profile_p)]:
    frame.index.name = "cytokine"
    frame.to_csv(RESULTS / f"CYTOSIG_{name.upper()}_PATIENT_GROUP_MATRIX.tsv", sep="\t")

meta_by_id = profile_meta.set_index("profile_id")
beta_z = beta.sub(beta.mean(axis=1), axis=0).div(beta.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
long_rows = []
for cytokine in beta.index:
    for profile_id in profile_id_order:
        meta = meta_by_id.loc[profile_id]
        long_rows.append({
            "cytokine": cytokine,
            "profile_id": profile_id,
            "patient_id": meta["patient_id"],
            "dataset": meta["dataset"],
            "upkpy_group": meta["upkpy_group"],
            "n_cells": int(meta["n_cells"]),
            "activity_beta": float(beta.loc[cytokine, profile_id]),
            "activity_z_across_profiles": float(beta_z.loc[cytokine, profile_id]) if pd.notna(beta_z.loc[cytokine, profile_id]) else np.nan,
            "cytosig_profile_se": float(std_err.loc[cytokine, profile_id]),
            "cytosig_profile_zscore": float(z_score.loc[cytokine, profile_id]),
            "cytosig_profile_permutation_p": float(profile_p.loc[cytokine, profile_id]),
        })
pd.DataFrame(long_rows).to_csv(RESULTS / "CYTOSIG_PATIENT_GROUP_ACTIVITY_LONG.tsv.gz", sep="\t", index=False, compression="gzip")

pair_rows = []
for cytokine in beta.index:
    high_values, low_values = [], []
    for patient_id in sorted(group_n.index.astype(str)):
        high_id = f"{patient_id}|KPY_HIGH"
        low_id = f"{patient_id}|KPY_LOW"
        high_values.append(float(beta.loc[cytokine, high_id]))
        low_values.append(float(beta.loc[cytokine, low_id]))
    high = np.asarray(high_values, dtype=float)
    low = np.asarray(low_values, dtype=float)
    delta = high - low
    if not np.isfinite(delta).all():
        raise ValueError(f"Non-finite paired activity difference for {cytokine}.")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        test = wilcoxon(high, low, zero_method="wilcox", alternative="two-sided", method="approx")
    pair_rows.append({
        "cytokine": cytokine,
        "n_paired_patients": int(len(delta)),
        "high_activity_mean": float(np.mean(high)),
        "low_activity_mean": float(np.mean(low)),
        "high_activity_median": float(np.median(high)),
        "low_activity_median": float(np.median(low)),
        "delta_high_minus_low_mean": float(np.mean(delta)),
        "delta_high_minus_low_median": float(np.median(delta)),
        "wilcoxon_statistic": float(test.statistic),
        "paired_wilcoxon_p": float(test.pvalue),
    })
comparison = pd.DataFrame(pair_rows)
comparison["paired_wilcoxon_fdr_bh"] = bh_adjust(comparison.paired_wilcoxon_p.to_numpy())
comparison["significance"] = np.select(
    [comparison.paired_wilcoxon_fdr_bh < 0.001, comparison.paired_wilcoxon_fdr_bh < 0.01, comparison.paired_wilcoxon_fdr_bh < 0.05],
    ["***", "**", "*"], default="",
)
comparison.to_csv(RESULTS / "CYTOSIG_PAIRED_HIGH_LOW_COMPARISON.tsv", sep="\t", index=False)

# Cluster cytokines on their observed 70-profile standardized activity patterns;
# display patient-level group means of the same standardized activity values.
profile_z = beta_z.replace([np.inf, -np.inf], np.nan).fillna(0.0)
row_linkage = linkage(profile_z.to_numpy(), method="average", metric="euclidean", optimal_ordering=True)
order = leaves_list(row_linkage)
cytokines_ordered = beta.index[order]
group_labels = meta_by_id.loc[profile_id_order, "upkpy_group"].to_numpy()
display = pd.DataFrame(index=beta.index, columns=["KPY_LOW", "KPY_HIGH"], dtype=float)
for group in ["KPY_LOW", "KPY_HIGH"]:
    selected_cols = [profile_id_order[i] for i, label in enumerate(group_labels) if label == group]
    display[group] = profile_z[selected_cols].mean(axis=1)
display = display.loc[cytokines_ordered]
sig_by_cytokine = comparison.set_index("cytokine")["significance"].to_dict()
labels = [f"{c} {sig_by_cytokine.get(c, '')}".rstrip() for c in cytokines_ordered]

fig = plt.figure(figsize=(9.4, 13.6), constrained_layout=False)
gs = fig.add_gridspec(1, 4, width_ratios=[1.15, 5.0, 1.35, 0.24], left=0.055, right=0.97, top=0.95, bottom=0.105, wspace=0.10)
ax_d = fig.add_subplot(gs[0, 0])
ax_h = fig.add_subplot(gs[0, 1])
ax_l = fig.add_subplot(gs[0, 2], sharey=ax_h)
ax_c = fig.add_subplot(gs[0, 3])
dendrogram(row_linkage, orientation="left", no_labels=True, color_threshold=0, above_threshold_color="#667085", ax=ax_d)
ax_d.invert_yaxis()
ax_d.axis("off")
arr = display.to_numpy(dtype=float)
im = ax_h.imshow(arr, aspect="auto", interpolation="nearest", cmap="RdBu_r", vmin=-2, vmax=2)
ax_h.set_xticks([0, 1], labels=["Low-upKpy", "High-upKpy"], fontsize=11)
ax_h.set_yticks(np.arange(len(labels)))
ax_h.set_yticklabels([])
ax_h.tick_params(axis="y", length=0, labelleft=False)
ax_h.tick_params(axis="x", length=0, pad=8)
ax_h.set_title("Cytokine response activity in malignant epithelial cells", fontsize=13, weight="bold", pad=14)
ax_h.set_xlabel("Frozen patient-level upKpy group", fontsize=10, labelpad=8)
for y in range(arr.shape[0] + 1):
    ax_h.axhline(y - 0.5, color="white", linewidth=0.45)
for x in range(3):
    ax_h.axvline(x - 0.5, color="white", linewidth=0.8)
ax_l.set_ylim(ax_h.get_ylim())
ax_l.set_axis_off()
for y, label in enumerate(labels):
    ax_l.text(0.02, y, label, ha="left", va="center", fontsize=8.5,
              transform=ax_l.get_yaxis_transform(), clip_on=False)
cb = fig.colorbar(im, cax=ax_c)
cb.set_label("CytoSig activity (z across patient-group profiles)", fontsize=9, labelpad=9)
cb.ax.tick_params(labelsize=8)
fig.text(0.07, 0.045, "Asterisks denote paired patient-level Wilcoxon tests after BH correction across 43 cytokines; * FDR < 0.05, ** < 0.01, *** < 0.001.", fontsize=8, color="#344054")
fig.text(0.07, 0.022, "CytoSig infers cytokine-response activity from expression; it does not measure cytokine secretion.", fontsize=8, color="#344054")
for ext in ["png", "pdf", "svg"]:
    path = FIGURES / f"CytoSig_response_activity_heatmap.{ext}"
    if ext == "png":
        fig.savefig(path, dpi=600, facecolor="white")
    else:
        fig.savefig(path, facecolor="white")
plt.close(fig)

# Preserve the exact high-confidence 43-cytokine resource and run configuration.
config = {
    "method": "official CytoSig ridge_significance_test",
    "cytosig_signature": str(SIGNATURE_SOURCE),
    "signature_name": SIGNATURE_SOURCE.name,
    "signature_columns": int(signature.shape[1]),
    "signature_genes": int(pd.read_csv(SIGNATURE_SOURCE, sep="\t", index_col=0).shape[0]),
    "common_signature_input_genes": int(len(common_genes)),
    "alpha": 10000,
    "permutations": 1000,
    "alternative": "two-sided",
    "official_internal_rng_seed": 0,
    "flag_normalize": True,
    "flag_const": False,
    "input_matrix": "patient x frozen High/Low pseudobulk raw counts -> CPM -> log2(CPM/10 + 1) -> quantile normalization across 70 profiles",
    "CytoSig_per_profile_pvalues_are_not_group_contrast_pvalues": True,
    "group_contrast": "paired two-sided Wilcoxon signed-rank across 35 patients; BH across 43 cytokines",
    "normal_epithelial_reference_included": False,
    "n_frozen_cells": int(len(roster)),
    "n_high_cells": int(roster.sender_group.eq("KPY_HIGH").sum()),
    "n_low_cells": int(roster.sender_group.eq("KPY_LOW").sum()),
    "n_paired_patients": int(group_n.shape[0]),
    "n_patient_group_profiles": int(len(profile_meta)),
    "count_layer_integer_like": counts_integer_like,
    "H5AD": str(H5AD),
    "frozen_roster_sha256": sha256(ROSTER_PATH),
    "signature_sha256": sha256(SIGNATURE_SOURCE),
    "cytosig_source_commit": "b321adae9b4d1a0499f628854a9682d01491fd87",
    "ridge_significance_source_commit": "5ba19d081ecf704ef992308b95740b23aebe7da3",
    "python": sys.version,
    "cytosig_module": str(Path(CytoSig.__file__).resolve()),
}
(REVIEW / "CYTOSIG_RUN_CONFIG.json").write_text(json.dumps(config, indent=2, ensure_ascii=False), encoding="utf-8")
adata.file.close()
log("CytoSig completed: 43 cytokines x 70 patient-group profiles; paired comparison table and CytoSig heatmap written (not assigned a final Figure 3 panel).")
print(json.dumps({
    "n_cells": len(roster),
    "n_high": int(roster.sender_group.eq("KPY_HIGH").sum()),
    "n_low": int(roster.sender_group.eq("KPY_LOW").sum()),
    "n_patients": int(group_n.shape[0]),
    "n_profiles": int(len(profile_meta)),
    "n_signature_genes": int(signature.shape[0]),
    "n_cytokines": int(signature.shape[1]),
    "top_paired_effects": comparison.sort_values("paired_wilcoxon_fdr_bh").head(8).to_dict(orient="records"),
}, indent=2, ensure_ascii=False))

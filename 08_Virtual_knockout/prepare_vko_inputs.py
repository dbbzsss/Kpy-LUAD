from __future__ import annotations

from pathlib import Path
import gzip
import hashlib
import json

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmwrite

BASE = Path(r"external_data/KPY_PLK4_VKO_TASK_ALIAS")
H5AD = Path(r"external_data/KPY_FGHI_IO_20261023T181424Z/integration/objects/LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad")
ROSTER = BASE / "02_INPUT_AUDIT" / "CELL_ROSTER.tsv.gz"
KPY314_PATH = BASE / "01_FROZEN_INPUTS" / "KPY314_FROZEN.tsv"
KPY313_PATH = BASE / "01_FROZEN_INPUTS" / "KPY313_RESPONSE_GENES.tsv"
PATH_MEMBERS = BASE / "01_FROZEN_INPUTS" / "PATHWAY_GENE_SET_MEMBERS.tsv"
OUT_AUDIT = BASE / "02_INPUT_AUDIT"
OUT_INPUTS = BASE / "01_FROZEN_INPUTS"
MATRIX_DIR = BASE / "03_PLK4_VIRTUAL_KO" / "INPUT_MATRICES"
for d in (OUT_AUDIT, OUT_INPUTS, MATRIX_DIR):
    d.mkdir(parents=True, exist_ok=True)

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()

def save_tsv(df: pd.DataFrame, path: Path) -> None:
    df.to_csv(path, sep="\t", index=False, na_rep="", encoding="utf-8")

roster = pd.read_csv(ROSTER, sep="\t", compression="gzip", dtype={"global_cell_id": "string"})
print("FROZEN_UPKPY_GROUP_SOURCE_VALUES", roster["upKpy_group"].value_counts(dropna=False).to_dict())
roster = roster.loc[roster["upKpy_group"].astype(str).str.upper().isin(["HIGH_Q75", "LOW_Q25", "MIDDLE"])].copy()
roster["group"] = roster["upKpy_group"].astype(str).str.upper().map({"HIGH_Q75": "HIGH", "LOW_Q25": "LOW", "MIDDLE": "MIDDLE"})
roster["patient_id"] = roster["patient_id"].astype(str)
roster["study_id"] = roster["study_id"].astype(str)
roster["h5ad_row"] = pd.to_numeric(roster["h5ad_row"], errors="raise").astype(int)
if roster["global_cell_id"].duplicated().any():
    raise ValueError("Duplicate cell IDs in frozen malignant roster")
if roster["patient_id"].isna().any() or roster["study_id"].isna().any():
    raise ValueError("Missing patient/study IDs in frozen malignant roster")

kpy314 = pd.read_csv(KPY314_PATH, sep="\t", dtype=str)
kpy313 = pd.read_csv(KPY313_PATH, sep="\t", dtype=str)
if "gene_symbol" not in kpy314 or "gene_symbol" not in kpy313:
    raise ValueError("Frozen KPY tables missing gene_symbol")
g314 = kpy314["gene_symbol"].str.strip().str.upper()
g313 = kpy313["gene_symbol"].str.strip().str.upper()
if len(g314) != 314 or g314.nunique() != 314:
    raise ValueError(f"Frozen KPY314 expected 314 unique genes, observed rows={len(g314)}, unique={g314.nunique()}")
if len(g313) != 313 or g313.nunique() != 313:
    raise ValueError(f"Frozen KPY313 expected 313 unique genes, observed rows={len(g313)}, unique={g313.nunique()}")
if "PLK4" not in set(g314) or "PLK4" in set(g313):
    raise ValueError("PLK4 membership mismatch between frozen 314 and response 313")

path_df = pd.read_csv(PATH_MEMBERS, sep="\t", dtype=str)
pathway_symbols = {}
for label, g in path_df.groupby("requested_label", sort=False):
    pathway_symbols[str(label)] = set(g["gene_symbol"].dropna().str.strip().str.upper())
regulators = {"HAT1", "EP300", "SIRT3"}

adata = ad.read_h5ad(H5AD, backed="r")
obs_ids = pd.Index(adata.obs_names.astype(str))
row_by_id = pd.Series(np.arange(adata.n_obs, dtype=np.int64), index=obs_ids)
map_rows = roster["global_cell_id"].map(row_by_id)
if map_rows.isna().any():
    raise ValueError(f"{int(map_rows.isna().sum())} frozen roster cells missing from H5AD")
roster["h5ad_row_reconciled"] = map_rows.astype(np.int64).to_numpy()
if not np.array_equal(roster["h5ad_row"].to_numpy(), roster["h5ad_row_reconciled"].to_numpy()):
    raise ValueError("Agent A h5ad_row mapping differs from obs_names mapping")

var = adata.var.copy()
symbol_col = "canonical_gene_symbol" if "canonical_gene_symbol" in var.columns else "gene_symbol"
symbols = var[symbol_col].astype("string").str.strip().str.upper()
if symbols.isna().any() or symbols.duplicated().any():
    raise ValueError(f"Non-unique/missing canonical gene symbols in {symbol_col}")
symbol_to_col = pd.Series(np.arange(adata.n_vars, dtype=np.int64), index=symbols.to_numpy())

hvg_col = "highly_variable"
if hvg_col not in var:
    raise ValueError("No frozen highly_variable flag in H5AD var")
hvg = var[hvg_col].fillna(False).astype(bool)
rank = pd.to_numeric(var.get("dispersions_norm", pd.Series(np.nan, index=var.index)), errors="coerce")
hv = pd.DataFrame({"gene": symbols[hvg].to_numpy(), "rank_value": rank[hvg].to_numpy()})
hv = hv.replace([np.inf, -np.inf], np.nan).dropna(subset=["gene"])
hv = hv.sort_values(["rank_value", "gene"], ascending=[False, True], na_position="last").drop_duplicates("gene")
top_hvg = hv.head(2000)["gene"].tolist()

candidate_sources: dict[str, set[str]] = {}
def add_source(genes, source):
    for g in genes:
        g = str(g).strip().upper()
        if g and g not in {"NAN", "NA", "N/A"}:
            candidate_sources.setdefault(g, set()).add(source)
add_source(top_hvg, "TOP2000_FROZEN_HVG")
add_source(g314, "FROZEN_KPY314")
add_source(g313, "FROZEN_KPY313_RESPONSE")
add_source(["PLK4"], "VIRTUAL_KO_TARGET")
add_source(regulators, "KPY_REGULATOR")
for label, genes in pathway_symbols.items():
    add_source(genes, f"PATHWAY:{label}")

candidate_genes = [g for g in candidate_sources if g in symbol_to_col.index]
all_malignant_rows = np.sort(roster["h5ad_row_reconciled"].to_numpy(dtype=np.int64))
candidate_cols = symbol_to_col.loc[candidate_genes].to_numpy(dtype=np.int64)
n_cells = len(all_malignant_rows)
g_n = len(candidate_genes)
detected = np.zeros(g_n, dtype=np.int64)
sum_log = np.zeros(g_n, dtype=np.float64)
sum_log2 = np.zeros(g_n, dtype=np.float64)
sum_cpm = np.zeros(g_n, dtype=np.float64)
sum_counts = np.zeros(g_n, dtype=np.float64)
lib_size_summary = []
counts_ds = adata.layers["counts"]
for start in range(0, n_cells, 512):
    rr = all_malignant_rows[start:start + 512]
    full = counts_ds[rr, :]
    if not sparse.issparse(full):
        full = sparse.csr_matrix(full)
    lib = np.asarray(full.sum(axis=1)).reshape(-1).astype(np.float64)
    sub = full[:, candidate_cols].tocsr()
    detected += np.asarray((sub > 0).sum(axis=0)).reshape(-1).astype(np.int64)
    sum_counts += np.asarray(sub.sum(axis=0)).reshape(-1).astype(np.float64)
    scale = np.divide(1e4, lib, out=np.zeros_like(lib), where=lib > 0)
    cpm = sparse.diags(scale, format="csr") @ sub.astype(np.float64)
    logcpm = cpm.copy()
    logcpm.data = np.log1p(logcpm.data)
    sum_log += np.asarray(logcpm.sum(axis=0)).reshape(-1)
    sum_log2 += np.asarray(logcpm.multiply(logcpm).sum(axis=0)).reshape(-1)
    sum_cpm += np.asarray(cpm.sum(axis=0)).reshape(-1)
    lib_size_summary.extend(lib.tolist())

stats = pd.DataFrame({
    "gene": candidate_genes,
    "detected_cells": detected,
    "detection_fraction": detected / n_cells,
    "mean_raw_count": sum_counts / n_cells,
    "mean_CPM10K": sum_cpm / n_cells,
    "mean_log1p_CPM10K": sum_log / n_cells,
    "variance_log1p_CPM10K": np.maximum((sum_log2 - (sum_log ** 2 / n_cells)) / max(n_cells - 1, 1), 0),
})
stats["candidate_source"] = [";".join(sorted(candidate_sources[g])) for g in stats["gene"]]
stats["present_in_var"] = True
stats["passes_detection_1pct"] = stats["detection_fraction"] >= 0.01
stats["network_included"] = stats["passes_detection_1pct"]
stats["exclusion_reason"] = np.where(stats["network_included"], "", "DETECTION_LT_1_PERCENT_IN_FROZEN_SCORED_MALIGNANT")
network_genes = stats.loc[stats["network_included"], "gene"].tolist()
if "PLK4" not in network_genes:
    raise ValueError("PLK4 failed the frozen 1% detection threshold; do not run KO")

# Store all frozen KPY response genes, including those not evaluable in the network.
kpy_eval = pd.DataFrame({"gene": g313})
kpy_eval = kpy_eval.merge(stats[["gene", "detected_cells", "detection_fraction", "network_included", "exclusion_reason"]], on="gene", how="left", validate="one_to_one")
kpy_eval["present_in_var"] = kpy_eval["detected_cells"].notna()
kpy_eval["network_included"] = kpy_eval["network_included"].fillna(False)
kpy_eval["exclusion_reason"] = kpy_eval["exclusion_reason"].fillna("GENE_SYMBOL_NOT_FOUND_IN_H5AD")
save_tsv(stats, OUT_AUDIT / "NETWORK_GENE_UNIVERSE.tsv")
save_tsv(kpy_eval, OUT_AUDIT / "KPY313_EVALUABILITY.tsv")
save_tsv(roster.drop(columns=["h5ad_row_reconciled"]), OUT_AUDIT / "CELL_ROSTER.tsv")

patient_summary = roster.groupby(["study_id", "patient_id"], as_index=False).agg(
    n_all=("global_cell_id", "size"),
    n_high=("group", lambda x: int((x == "HIGH").sum())),
    n_low=("group", lambda x: int((x == "LOW").sum())),
    n_middle=("group", lambda x: int((x == "MIDDLE").sum())),
)
patient_summary["main_quota"] = np.minimum(20, np.minimum(patient_summary["n_high"], patient_summary["n_low"]))
patient_summary["study_quota"] = np.minimum(100, np.minimum(patient_summary["n_high"], patient_summary["n_low"]))

rng = np.random.default_rng(20261105)
sampled_frames = []
for row in patient_summary.itertuples(index=False):
    grp = roster.loc[(roster.study_id == row.study_id) & (roster.patient_id == row.patient_id)]
    q = int(row.main_quota)
    for state in ("ALL", "HIGH", "LOW"):
        pool = grp if state == "ALL" else grp.loc[grp.group.eq(state)]
        take = pool.sample(n=q, replace=False, random_state=int(rng.integers(0, 2**31 - 1)))
        take = take.copy()
        take["analysis"] = f"MAIN_{state}"
        take["analysis_state"] = state
        take["sampling_quota_per_patient"] = q
        take["sampling_seed"] = 20261105
        sampled_frames.append(take)
    q2 = int(row.study_quota)
    if q2 > 0:
        for state in ("HIGH", "LOW"):
            pool = grp.loc[grp.group.eq(state)]
            take = pool.sample(n=q2, replace=False, random_state=int(rng.integers(0, 2**31 - 1)))
            take = take.copy()
            take["analysis"] = f"STUDY_{row.study_id}_{state}"
            take["analysis_state"] = state
            take["sampling_quota_per_patient"] = q2
            take["sampling_seed"] = 20261105
            sampled_frames.append(take)
selected = pd.concat(sampled_frames, ignore_index=True)
selected["h5ad_row"] = selected["h5ad_row_reconciled"].astype(np.int64)
selected_roster = selected[["analysis", "analysis_state", "global_cell_id", "patient_id", "study_id", "sample_id", "source_patient_or_donor_id_annot", "sample_id_status_annot", "group", "upkpy_aucell", "RNA_library_size", "n_genes_detected", "h5ad_row", "sampling_quota_per_patient", "sampling_seed"]].copy()
save_tsv(selected_roster, OUT_AUDIT / "NETWORK_CELL_ROSTER.tsv.gz")
save_tsv(patient_summary, OUT_AUDIT / "PATIENT_HIGH_LOW_CELL_COUNTS.tsv")

analysis_summary = []
for analysis, d in selected.groupby("analysis", sort=False):
    n = len(d)
    patients = d.patient_id.nunique()
    studies = sorted(d.study_id.unique().tolist())
    eval_ok = n >= 500 and patients >= 5
    analysis_summary.append({"analysis": analysis, "unique_input_cells": n, "patients": patients, "studies": ";".join(studies), "network_minimum_500_cells_and_5_patients": eval_ok})
save_tsv(pd.DataFrame(analysis_summary), OUT_AUDIT / "NETWORK_SAMPLE_PLAN.tsv")

gene_index = symbol_to_col.loc[network_genes].to_numpy(dtype=np.int64)
for analysis, d in selected.groupby("analysis", sort=False):
    if analysis.startswith("STUDY_GSE171145_"):
        continue
    if len(d) < 500 or d.patient_id.nunique() < 5:
        continue
    rows = np.sort(d["h5ad_row_reconciled"].to_numpy(dtype=np.int64))
    # Keep the unique sampled-cell roster and raw counts sparse; never densify.
    mat = counts_ds[rows, :][:, gene_index].tocsr().T.tocsc()
    if mat.shape != (len(network_genes), len(rows)):
        raise ValueError(f"Unexpected matrix shape for {analysis}: {mat.shape}")
    mtx_path = MATRIX_DIR / f"{analysis}_counts.mtx.gz"
    with gzip.open(mtx_path, "wb") as gz:
        mmwrite(gz, mat, field="integer")
    pd.Series(network_genes, name="gene").to_csv(MATRIX_DIR / f"{analysis}_genes.tsv", sep="\t", index=False)
    d_order = d.sort_values("h5ad_row_reconciled")
    d_order[["global_cell_id", "patient_id", "study_id", "sample_id", "group", "upkpy_aucell", "h5ad_row"]].to_csv(MATRIX_DIR / f"{analysis}_cells.tsv", sep="\t", index=False, na_rep="")

adata.file.close()
summary = {
    "frozen_scored_malignant_cells": int(len(roster)),
    "patients": int(roster.patient_id.nunique()),
    "studies": sorted(roster.study_id.unique().tolist()),
    "frozen_KPY314_unique": int(len(g314)),
    "frozen_KPY313_unique": int(len(g313)),
    "PLK4_in_KPY314": True,
    "PLK4_in_KPY313": False,
    "PLK4_detection_fraction": float(stats.loc[stats.gene.eq("PLK4"), "detection_fraction"].iloc[0]),
    "candidate_gene_count_before_detection": int(len(candidate_genes)),
    "common_network_gene_count": int(len(network_genes)),
    "KPY313_evaluable_gene_count": int(kpy_eval.network_included.sum()),
    "input_files": {str(p): sha256(p) for p in [H5AD, ROSTER, KPY314_PATH, KPY313_PATH, PATH_MEMBERS]},
}
(OUT_AUDIT / "NETWORK_PREPARATION_SUMMARY.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
print(json.dumps(summary, indent=2))
print(pd.DataFrame(analysis_summary).to_string(index=False))

from __future__ import annotations

import gzip
import hashlib
import json
import sys
import time
import types
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

OUT = Path(r"external_data/KPY_FIG1C_PYRUVATE_METABOLIC_LANDSCAPE_20261022T010045Z")
SOURCE = Path(r"external_data/生信原始数据/01_转录组/03_空间转录组/M2_ST1A/01_GSE273378")
IN = Path(r"external_data/KPY_FIG1A_SPATIAL_REGION_20261021T114059Z")
REPO = OUT / "06_software" / "scCellFie"
TASK_DIR = REPO / "task_data" / "homo_sapiens"
sys.path.insert(0, str(OUT / "06_software" / "python_deps"))

class Tee:
    def __init__(self, *streams):
        self.streams = streams
    def write(self, value):
        for stream in self.streams:
            stream.write(value)
            stream.flush()
    def flush(self):
        for stream in self.streams:
            stream.flush()

log_path = OUT / "05_logs" / "SCELLFIE_RUN.log"
_log = log_path.open("w", encoding="utf-8")
_original_stdout, _original_stderr = sys.stdout, sys.stderr
sys.stdout = Tee(_original_stdout, _log)
sys.stderr = Tee(_original_stderr, _log)

# Keep the official pipeline but avoid importing unused optional spatial and
# communication modules from the package's eager top-level __init__.
root = types.ModuleType("sccellfie")
root.__path__ = [str(REPO / "sccellfie")]
root.__version__ = "0.6.3"
sys.modules["sccellfie"] = root
for name in ("datasets", "expression", "io", "preprocessing", "stats"):
    module = types.ModuleType(f"sccellfie.{name}")
    module.__path__ = [str(REPO / "sccellfie" / name)]
    sys.modules[f"sccellfie.{name}"] = module

from sccellfie.datasets.database import load_sccellfie_database
from sccellfie.sccellfie_pipeline import run_sccellfie_pipeline

def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()

def pick_col(frame: pd.DataFrame, options: tuple[str, ...], required: bool = True) -> str | None:
    for col in options:
        if col in frame.columns:
            return col
    if required:
        raise KeyError(f"No matching column among {options}; found {list(frame.columns)}")
    return None

def matrix_frame(adata: ad.AnnData) -> pd.DataFrame:
    x = adata.X
    dense = x.toarray() if sparse.issparse(x) else np.asarray(x)
    return pd.DataFrame(dense, index=adata.obs_names.astype(str), columns=adata.var_names.astype(str))

def describe_by_region(frame: pd.DataFrame, region: pd.Series, score_type: str) -> pd.DataFrame:
    rows = []
    for feature in frame.columns:
        for group in ("Stroma", "Interface", "Tumor"):
            vals = frame.loc[region.astype(str).eq(group), feature].astype(float).to_numpy()
            vals = vals[np.isfinite(vals)]
            rows.append({
                "feature": feature, "region": group, "n_spots": int(vals.size),
                "mean": float(np.mean(vals)) if vals.size else np.nan,
                "median": float(np.median(vals)) if vals.size else np.nan,
                "q25": float(np.quantile(vals, .25)) if vals.size else np.nan,
                "q75": float(np.quantile(vals, .75)) if vals.size else np.nan,
                "min": float(np.min(vals)) if vals.size else np.nan,
                "max": float(np.max(vals)) if vals.size else np.nan,
                "score_type": score_type,
            })
    return pd.DataFrame(rows)

start = time.time()
print("START_UTC", pd.Timestamp.now(tz="UTC").isoformat())
print("PYTHON", sys.version)
print("EXECUTABLE", sys.executable)
print("SCELLFIE_SOURCE_VERSION", root.__version__)
print("PIPELINE_SIGNATURE", run_sccellfie_pipeline.__name__)

matrix_path = SOURCE / "expression" / "GSM8427440" / "GSM8427440_LM_SD_1216_12_matrix.mtx.gz"
features_path = SOURCE / "expression" / "GSM8427440" / "GSM8427440_LM_SD_1216_12_features.tsv.gz"
barcodes_path = SOURCE / "expression" / "GSM8427440" / "GSM8427440_LM_SD_1216_12_barcodes.tsv.gz"
roster_path = IN / "02_results" / "tables" / "FIG1A_SPOT_REGION_ROSTER.tsv.gz"
mapping_path = IN / "01_inventory" / "FIG1A_FEATURE_ID_MAPPING_AUDIT.tsv"
for p in (matrix_path, features_path, barcodes_path, roster_path, mapping_path):
    if not p.exists():
        raise FileNotFoundError(p)

roster = pd.read_csv(roster_path, sep="\t", compression="gzip", low_memory=False)
mapping = pd.read_csv(mapping_path, sep="\t", low_memory=False)
features = pd.read_csv(features_path, sep="\t", header=None, dtype=str, compression="gzip")
barcodes = pd.read_csv(barcodes_path, sep="\t", header=None, dtype=str, compression="gzip").iloc[:, 0].astype(str).tolist()
barcode_col = pick_col(roster, ("spot_barcode", "original_barcode", "barcode"))
spotid_col = pick_col(roster, ("spacet_spot_id", "spot_id"))
region_col = pick_col(roster, ("SpaCET_region", "region", "location"))
malig_col = pick_col(roster, ("malignant_fraction", "malignant_cell_fraction"))
if mapping.shape[0] != 17943 or features.shape[0] != 17943 or len(barcodes) != 3604:
    raise RuntimeError(f"Unexpected dimensions: mapping={mapping.shape}, features={features.shape}, barcodes={len(barcodes)}")
if not np.array_equal(features.iloc[:, 0].astype(str).to_numpy(), mapping["feature_id"].astype(str).to_numpy()):
    raise RuntimeError("Raw feature IDs/order do not match the frozen FIG1A mapping.")

print("READ_MATRIX_START", pd.Timestamp.now(tz="UTC").isoformat())
with gzip.open(matrix_path, "rb") as handle:
    counts_gene_spot = mmread(handle).tocsr()
if counts_gene_spot.shape != (17943, 3604):
    raise RuntimeError(f"Raw count matrix dimensions are {counts_gene_spot.shape}, expected (17943, 3604).")
if int(counts_gene_spot.sum()) != 45634292:
    raise RuntimeError(f"Raw UMI sum is {int(counts_gene_spot.sum())}, expected 45634292.")
raw_barcodes = np.asarray(barcodes, dtype=str)
if set(raw_barcodes) == set(roster[spotid_col].astype(str)):
    roster_index = roster.set_index(roster[spotid_col].astype(str)).loc[raw_barcodes].reset_index(drop=True)
    obs_names = raw_barcodes
elif set(raw_barcodes) == set(roster[barcode_col].astype(str)):
    roster_index = roster.set_index(roster[barcode_col].astype(str)).loc[raw_barcodes].reset_index(drop=True)
    obs_names = roster_index[spotid_col].astype(str).to_numpy()
else:
    raise RuntimeError("Raw GEO barcodes match neither frozen original-barcode nor SpaCET spot-ID set.")
if roster_index[region_col].isna().any() or roster_index[malig_col].isna().any():
    raise RuntimeError("Missing frozen region or malignant_fraction after exact barcode join.")
region_counts = roster_index[region_col].astype(str).value_counts().to_dict()
if region_counts != {"Tumor": 2184, "Interface": 651, "Stroma": 769}:
    raise RuntimeError(f"Frozen region counts mismatch: {region_counts}")
if not np.array_equal(np.asarray(counts_gene_spot.sum(axis=0)).ravel().astype(np.int64), roster_index["raw_umi"].astype(np.int64).to_numpy()):
    raise RuntimeError("Per-spot raw UMIs do not match the frozen Figure 1A roster.")

counts_spot_gene = counts_gene_spot.T.tocsr()
var_names = mapping["object_rowname"].astype(str).to_numpy()
if pd.Index(var_names).has_duplicates:
    raise RuntimeError("Frozen Figure 1A feature rownames are not unique.")
var = pd.DataFrame(index=pd.Index(var_names, name="feature_name"))
var["feature_id"] = mapping["feature_id"].astype(str).to_numpy()
var["gene_symbol"] = mapping["gene_symbol"].astype(str).to_numpy()
var["mapping_object_rowname"] = var_names
obs = pd.DataFrame(index=pd.Index(obs_names, name="spot_id"))
obs["patient_id"] = "13034"
obs["sample_id"] = "GSM8427440"
obs["barcode"] = roster_index[barcode_col].astype(str).to_numpy()
obs["SpaCET_region"] = pd.Categorical(roster_index[region_col].astype(str), categories=["Stroma", "Interface", "Tumor"], ordered=True)
obs["malignant_fraction"] = pd.to_numeric(roster_index[malig_col], errors="raise").to_numpy()
obs["n_counts"] = np.asarray(counts_spot_gene.sum(axis=1)).ravel().astype(np.int64)
obs["raw_umi_roster"] = pd.to_numeric(roster_index["raw_umi"], errors="raise").to_numpy(dtype=np.int64)
obs["n_features_detected"] = np.asarray((counts_spot_gene > 0).sum(axis=1)).ravel().astype(np.int64)
for col in ("array_row", "array_col"):
    if col in roster_index:
        obs[col] = pd.to_numeric(roster_index[col], errors="coerce").to_numpy()
coord_x = pick_col(roster_index, ("pxl_col_in_fullres", "hires_pixel_x", "pixel_col", "image_x", "array_col"), required=False)
coord_y = pick_col(roster_index, ("pxl_row_in_fullres", "hires_pixel_y", "pixel_row", "image_y", "array_row"), required=False)
if coord_x and coord_y:
    spatial = np.column_stack([pd.to_numeric(roster_index[coord_x], errors="coerce"), pd.to_numeric(roster_index[coord_y], errors="coerce")]).astype(np.float64)
else:
    spatial = np.column_stack([obs.get("array_col"), obs.get("array_row")]).astype(np.float64)
if not np.isfinite(spatial).all():
    raise RuntimeError("Spatial coordinate array contains missing/non-finite values.")

adata = ad.AnnData(X=counts_spot_gene, obs=obs, var=var)
adata.layers["counts"] = counts_spot_gene.copy()
adata.obsm["spatial"] = spatial
adata.uns["input_provenance"] = {
    "dataset": "GSE273378", "geo_sample": "GSM8427440", "patient": "13034", "slide": "SNV10N16-323-D",
    "raw_counts": True, "region_source": str(roster_path), "region_field": region_col,
    "coordinates_source": str(roster_path), "coordinate_fields_xy": [coord_x, coord_y],
    "sccellfie_source_commit": "9ac56fba32ec8a0e3ab43a6e29ea679cea3f3197",
}
if adata.n_obs != 3604 or adata.n_vars != 17943 or int(adata.layers["counts"].sum()) != 45634292:
    raise RuntimeError("AnnData input failed final count integrity checks.")
raw_input_file = OUT / "04_objects" / "SCELLFIE_RAW_COUNTS_INPUT.h5ad"
adata.write_h5ad(raw_input_file, compression="gzip")
print("INPUT_ANNData", adata.shape, "raw_umi", int(adata.layers["counts"].sum()), "regions", region_counts)
print("RAW_SHA256", matrix_path.name, sha256(matrix_path))
input_hash_rows = []
for p, role in ((matrix_path, "raw_expression_matrix"), (features_path, "raw_feature_table"), (barcodes_path, "raw_barcode_table"), (roster_path, "frozen_region_roster"), (mapping_path, "frozen_feature_mapping")):
    input_hash_rows.append({"file": str(p), "bytes": p.stat().st_size, "sha256": sha256(p), "role": role})
pd.DataFrame(input_hash_rows).to_csv(OUT / "02_tables" / "FIG1C_INPUT_SHA256.tsv", sep="\t", index=False)

db = load_sccellfie_database(organism="human", task_folder=str(TASK_DIR))
if any(db[k] is None for k in ("rxn_info", "task_info", "task_by_rxn", "task_by_gene", "rxn_by_gene", "thresholds")):
    raise RuntimeError("One or more official human scCellFie database tables failed to load.")
print("DB_SHAPES", {k: list(db[k].shape) for k in ("task_info", "task_by_rxn", "task_by_gene", "rxn_info", "rxn_by_gene", "thresholds")})

print("SCELLFIE_PIPELINE_START", pd.Timestamp.now(tz="UTC").isoformat())
results = run_sccellfie_pipeline(
    adata=adata,
    organism="human",
    sccellfie_data_folder=str(TASK_DIR),
    n_counts_col="n_counts",
    process_by_group=False,
    batch_key=None,
    smooth_cells=False,
    compute_ablation_impact=False,
    verbose=True,
)
if "adata" not in results or not hasattr(results["adata"], "metabolic_tasks") or not hasattr(results["adata"], "reactions"):
    raise RuntimeError("scCellFie pipeline did not return both task and reaction activity objects.")
processed = results["adata"]
task_adata = processed.metabolic_tasks
reaction_adata = processed.reactions
if task_adata.n_obs != 3604 or reaction_adata.n_obs != 3604:
    raise RuntimeError("scCellFie task/reaction output spot count does not equal 3,604.")
if not set(task_adata.obs_names.astype(str)) == set(adata.obs_names.astype(str)):
    raise RuntimeError("scCellFie task matrix spot barcodes differ from input.")
if not set(reaction_adata.obs_names.astype(str)) == set(adata.obs_names.astype(str)):
    raise RuntimeError("scCellFie reaction matrix spot barcodes differ from input.")

task_df = matrix_frame(task_adata).reindex(adata.obs_names)
reaction_df = matrix_frame(reaction_adata).reindex(adata.obs_names)
if not np.isfinite(task_df.to_numpy(dtype=float)).all() or not np.isfinite(reaction_df.to_numpy(dtype=float)).all():
    raise RuntimeError("scCellFie produced non-finite scores.")
task_df.to_csv(OUT / "02_tables" / "FIG1C_SCELLFIE_METABOLIC_TASK_MATRIX.tsv.gz", sep="\t", compression="gzip", index_label="spot_id")
reaction_df.to_csv(OUT / "02_tables" / "FIG1C_SCELLFIE_REACTION_ACTIVITY_MATRIX.tsv.gz", sep="\t", compression="gzip", index_label="spot_id")
processed.write_h5ad(OUT / "04_objects" / "SCELLFIE_PROCESSED_RESULTS.h5ad", compression="gzip")
task_adata.write_h5ad(OUT / "04_objects" / "SCELLFIE_METABOLIC_TASKS.h5ad", compression="gzip")
reaction_adata.write_h5ad(OUT / "04_objects" / "SCELLFIE_REACTIONS.h5ad", compression="gzip")

# Complete descriptive region summaries for all computed tasks and reactions.
task_summary = describe_by_region(task_df, obs["SpaCET_region"], "scCellFie_task_activity")
task_summary.to_csv(OUT / "02_tables" / "FIG1C_SCELLFIE_TASK_REGION_SUMMARY.tsv", sep="\t", index=False)
reaction_summary = describe_by_region(reaction_df, obs["SpaCET_region"], "scCellFie_reaction_activity")
reaction_summary.to_csv(OUT / "02_tables" / "FIG1C_SCELLFIE_REACTION_REGION_SUMMARY.tsv", sep="\t", index=False)

# Build a task-provenance table from the official human task/reaction/gene files.
ti = db["task_info"].copy()
task_name_col = "Task" if "Task" in ti.columns else ti.columns[0]
task_by_rxn = db["task_by_rxn"]
task_by_gene = db["task_by_gene"]
rxn_by_gene = db["rxn_by_gene"]
rxn_info = db["rxn_info"].set_index("Reaction", drop=False)
term_re = r"pyruvate|lactate|glycolysis|gluconeogenesis|tricarboxylic|citrate|acetyl[- ]?coa|oxidative phosphorylation|krebs"
candidate_mask = ti.astype(str).apply(lambda s: s.str.contains(term_re, case=False, regex=True)).any(axis=1)
candidates = ti.loc[candidate_mask].copy()
input_symbols = set(adata.var_names.astype(str))
computed_names = set(task_df.columns.astype(str))
preprocessed_task_names = set(str(x) for x in results["task_by_rxn"].index.astype(str)) if "task_by_rxn" in results else computed_names
mapping_rows = []
for _, task_row in candidates.iterrows():
    task = str(task_row[task_name_col])
    task_text = task.lower()
    subsystem_text = str(task_row.get("Subsystem", "")).lower()
    if "pyruvate" in task_text or "pyruvate" in subsystem_text:
        category = "direct_pyruvate_named"
    elif "lactate" in task_text:
        category = "lactate_related"
    elif "glycolysis" in task_text or "gluconeogenesis" in task_text:
        category = "glycolysis_gluconeogenesis_context"
    elif "oxidative phosphorylation" in task_text or "krebs" in task_text or "citrate" in task_text:
        category = "mitochondrial_oxidative_context"
    elif "acetyl-coa" in task_text or "acetyl coa" in task_text:
        category = "other_acetylcoa_context"
    else:
        category = "other_keyword_candidate"
    is_direct = category == "direct_pyruvate_named"
    is_core = category in {"direct_pyruvate_named", "lactate_related", "glycolysis_gluconeogenesis_context", "mitochondrial_oxidative_context"}
    dbgenes = []
    if task in task_by_gene.index:
        row = task_by_gene.loc[task]
        if isinstance(row, pd.DataFrame):
            row = row.iloc[0]
        dbgenes = [str(g) for g, value in row.items() if pd.notna(value) and float(value) != 0]
    inputgenes = sorted(set(dbgenes) & input_symbols)
    rxns = []
    if task in task_by_rxn.index:
        row = task_by_rxn.loc[task]
        if isinstance(row, pd.DataFrame):
            row = row.iloc[0]
        rxns = [str(r) for r, value in row.items() if pd.notna(value) and float(value) != 0]
    rxn_genes = set()
    gpr_strings = []
    for rxn in rxns:
        if rxn in rxn_info.index:
            info = rxn_info.loc[rxn]
            if isinstance(info, pd.DataFrame):
                info = info.iloc[0]
            gpr_strings.append(str(info.get("GPR-symbol", "")))
        if rxn in rxn_by_gene.index:
            rr = rxn_by_gene.loc[rxn]
            if isinstance(rr, pd.DataFrame):
                rr = rr.iloc[0]
            rxn_genes.update(str(g) for g, value in rr.items() if pd.notna(value) and float(value) != 0)
    mapping_rows.append({
        "task": task,
        "system": str(task_row.get("System", "")),
        "subsystem": str(task_row.get("Subsystem", "")),
        "candidate_category": category,
        "direct_pyruvate_named": is_direct,
        "core_pyruvate_related_candidate": is_core,
        "n_database_task_genes": len(dbgenes),
        "n_input_matched_task_genes": len(inputgenes),
        "database_gene_coverage": len(inputgenes) / len(dbgenes) if dbgenes else np.nan,
        "input_matched_genes": ";".join(inputgenes),
        "n_database_reactions": len(rxns),
        "reaction_ids": ";".join(rxns),
        "reaction_associated_gene_symbols": ";".join(sorted(rxn_genes)),
        "reaction_GPR_symbol_rules": " || ".join(gpr_strings),
        "retained_after_input_gene_reaction_filter": task in preprocessed_task_names,
        "computed_in_scCellFie": task in computed_names,
        "score_absent_reason": "COMPUTED" if task in computed_names else ("ZERO_ACTIVITY_ACROSS_ALL_SPOTS_REMOVED" if task in preprocessed_task_names else "NO_VALID_TASK_REACTION_AFTER_INPUT_GENE_FILTER"),
        "task_score_column": task if task in computed_names else "",
        "interpretation_limit": "Expression-supported task activity; not flux, reaction direction, metabolite concentration, or Kpy level.",
    })
mapping_df = pd.DataFrame(mapping_rows)
mapping_df.to_csv(OUT / "02_tables" / "PYRUVATE_METABOLIC_TASK_MAPPING.tsv", sep="\t", index=False)
core_tasks = mapping_df.loc[mapping_df["core_pyruvate_related_candidate"] & mapping_df["computed_in_scCellFie"], "task"].astype(str).tolist()
if core_tasks:
    core_long = task_summary[task_summary["feature"].isin(core_tasks)].copy()
    core_long.to_csv(OUT / "02_tables" / "FIG1C_SCELLFIE_TASK_REGION_SUMMARY_PYRUVATE_RELATED.tsv", sep="\t", index=False)

qa = {
    "status": "PASS",
    "input_spots": adata.n_obs,
    "input_features": adata.n_vars,
    "raw_umi_sum": int(adata.layers["counts"].sum()),
    "region_counts": {str(k): int(v) for k, v in obs["SpaCET_region"].value_counts().items()},
    "task_matrix_shape_spot_x_task": list(task_df.shape),
    "reaction_matrix_shape_spot_x_reaction": list(reaction_df.shape),
    "task_nonfinite": int((~np.isfinite(task_df.to_numpy(dtype=float))).sum()),
    "reaction_nonfinite": int((~np.isfinite(reaction_df.to_numpy(dtype=float))).sum()),
    "task_constant_features": int((task_df.nunique(dropna=False) <= 1).sum()),
    "reaction_constant_features": int((reaction_df.nunique(dropna=False) <= 1).sum()),
    "task_constant_feature_names": [str(x) for x in task_df.columns[task_df.nunique(dropna=False) <= 1]],
    "reaction_constant_feature_names": [str(x) for x in reaction_df.columns[reaction_df.nunique(dropna=False) <= 1]],
    "reaction_all_zero_features": [str(x) for x in reaction_df.columns[(reaction_df == 0).all(axis=0)]],
    "smoothing_enabled": False,
    "batch_key": None,
    "task_candidates": len(mapping_df),
    "computed_candidate_tasks": int(mapping_df["computed_in_scCellFie"].sum()),
    "computed_core_pyruvate_related_tasks": int((mapping_df["computed_in_scCellFie"] & mapping_df["core_pyruvate_related_candidate"]).sum()),
    "human_database_task_n": int(db["task_info"].shape[0]),
    "elapsed_seconds": round(time.time() - start, 3),
}
(OUT / "00_admin" / "SCELLFIE_QA.json").write_text(json.dumps(qa, indent=2, ensure_ascii=False), encoding="utf-8")
print("SCELLFIE_QA", json.dumps(qa, ensure_ascii=False))
print("END_UTC", pd.Timestamp.now(tz="UTC").isoformat())
sys.stdout = _original_stdout
sys.stderr = _original_stderr
_log.close()

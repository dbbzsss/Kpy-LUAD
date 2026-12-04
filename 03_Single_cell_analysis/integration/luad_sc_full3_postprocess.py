from __future__ import annotations

import gc
import json
import os
import time
import warnings
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import seaborn as sns
from scipy import sparse
from sklearn.metrics import silhouette_score
from threadpoolctl import threadpool_limits

TAG = "20261019T024735Z"
OUT = Path(os.environ["KPY_SC_OUTPUT_ROOT"]).expanduser()
OBJECTS = OUT / "objects"
FINAL = OBJECTS / "LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad"
SOURCE_OBJECTS = OBJECTS / "source_annotated_full"
FIG = OUT / "figures"
TAB = OUT / "tables"
DATASETS = ["GSE189357", "GSE171145", "KAP241022"]
PATIENT_METADATA_FIELDS = {
    "GSE189357": ["sample_id", "patient_id", "pathology", "treatment_status", "original_annotation"],
    "GSE171145": ["sample_id", "patient_id", "pathology", "treatment_status", "original_annotation"],
    "KAP241022": ["donor_id", "sex", "sex_ontology_term_id", "luad_histologic_subtype",
                   "development_stage", "development_stage_ontology_term_id", "disease", "disease_ontology_term_id",
                   "tissue", "tissue_type", "tissue_ontology_term_id", "assay", "assay_ontology_term_id",
                   "suspension_type", "self_reported_ethnicity", "self_reported_ethnicity_ontology_term_id",
                   "is_primary_data"],
}
SEED = 20261019

MARKER_PANELS = {
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19"],
    "T": ["CD3D", "CD3E", "TRAC", "TRBC1", "CD8A", "IL7R", "FOXP3"],
    "NK": ["NKG7", "GNLY", "KLRD1", "FCGR3A"],
    "Myeloid": ["LST1", "LYZ", "TYROBP", "FCER1G", "C1QA", "FCN1", "FCER1A", "S100A8"],
    "B": ["MS4A1", "CD79A", "CD74", "CD37"],
    "Plasma": ["JCHAIN", "MZB1", "SDC1", "IGKC"],
    "Fibroblast": ["COL1A1", "COL1A2", "DCN", "LUM"],
    "Endothelial": ["PECAM1", "VWF", "KDR", "EMCN"],
    "Pericyte/SMC": ["RGS5", "PDGFRB", "ACTA2", "MCAM"],
    "Mast": ["TPSAB1", "TPSB2", "KIT", "CPA3"],
    "Other/Unresolved": [],
}
EPITHELIAL_SUBTYPE_MARKERS = {
    "AT1": ["AGER", "CAV1", "PDPN", "AQP5"],
    "AT2": ["SFTPC", "SFTPA1", "SFTPA2", "ABCA3", "NAPSA"],
    "CLUB": ["SCGB1A1", "SCGB3A1", "CYP2F1"],
    "CILIATED": ["FOXJ1", "PIFO", "TPPP3"],
    "BASAL": ["KRT5", "KRT14", "TP63"],
}
PALETTE = "husl"


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {msg}", flush=True)


def vals(series: pd.Series) -> list[str]:
    out = []
    for x in series.tolist():
        if pd.isna(x):
            continue
        s = str(x)
        if s in {"", "nan", "None", "<NA>"}:
            continue
        if s not in out:
            out.append(s)
    return sorted(out)


def json_values(frame: pd.DataFrame, columns: list[str]) -> str:
    obj = {}
    for col in columns:
        vv = vals(frame[col])
        if vv:
            obj[col] = vv
    return json.dumps(obj, ensure_ascii=False, sort_keys=True)


def save_fig(fig, stem: str, manifest: list[dict], description: str, panel: str = "PROJECT_QA") -> None:
    pdf = FIG / f"{stem}.pdf"
    png = FIG / f"{stem}.png"
    fig.savefig(pdf, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(png, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    manifest.append({"figure_id": stem, "template_panel": panel, "description": description,
                     "pdf": str(pdf.relative_to(OUT)), "png": str(png.relative_to(OUT)),
                     "dpi_png": 300, "status": "COMPLETE"})


def draw_categorical_umap(coords: np.ndarray, labels: pd.Series | np.ndarray, title: str, stem: str,
                          manifest: list[dict], panel: str, description: str, figsize=(10, 8)) -> None:
    lab = pd.Series(labels).astype("string").fillna("NOT_AVAILABLE").astype(str).to_numpy()
    categories = sorted(pd.unique(lab))
    palette = sns.color_palette(PALETTE, n_colors=max(len(categories), 1))
    color_map = dict(zip(categories, palette))
    fig, ax = plt.subplots(figsize=figsize)
    for category in categories:
        mask = lab == category
        ax.scatter(coords[mask, 0], coords[mask, 1], s=0.23, alpha=0.72, linewidths=0,
                   c=[color_map[category]], label=category, rasterized=True)
    ax.set_title(title, fontsize=13)
    ax.set_xlabel("UMAP1")
    ax.set_ylabel("UMAP2")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_aspect("equal", adjustable="datalim")
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.legend(title="", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False,
              fontsize=6.5 if len(categories) > 15 else 8, markerscale=5, ncol=1)
    fig.subplots_adjust(right=0.72 if len(categories) > 10 else 0.78)
    save_fig(fig, stem, manifest, description, panel)


def source_specific_umaps(adata: ad.AnnData) -> tuple[dict[str, np.ndarray], pd.DataFrame]:
    results = {}
    coord_parts = []
    coord_path = TAB / "SOURCE_SPECIFIC_UMAP_COORDINATES.tsv.gz"
    if coord_path.exists():
        existing = pd.read_csv(coord_path, sep="\t", compression="gzip", dtype={"global_cell_id": str, "source_dataset": str})
        if len(existing) == adata.n_obs and existing.global_cell_id.is_unique:
            for dataset in DATASETS:
                rows = adata.obs_names[adata.obs.source_dataset.astype(str).to_numpy() == dataset]
                sub = existing.loc[existing.source_dataset.eq(dataset)].set_index("global_cell_id")
                aligned = sub.reindex(rows.astype(str))
                xy = aligned[["source_specific_umap1", "source_specific_umap2"]].to_numpy(dtype=np.float32)
                if np.isfinite(xy).all():
                    results[dataset] = xy
            if len(results) == len(DATASETS):
                log("Reusing completed source-specific UMAP coordinates")
                return results, existing
    hvg_idx = np.flatnonzero(adata.var["highly_variable"].to_numpy(dtype=bool))
    if len(hvg_idx) < 100:
        raise ValueError(f"Too few common integration HVGs for source-specific UMAP: {len(hvg_idx)}")
    for dataset in DATASETS:
        mask = adata.obs.source_dataset.astype(str).to_numpy() == dataset
        rows = np.flatnonzero(mask)
        obs = adata.obs.iloc[rows][["source_dataset", "global_cell_id", "global_patient_id",
                                     "cell_type_level1_unified", "cell_type_level2_unified"]].copy()
        x = adata.X[rows, :][:, hvg_idx]
        if sparse.issparse(x):
            x = x.tocsr().astype(np.float32, copy=False)
        sub = ad.AnnData(X=x, obs=obs, var=adata.var.iloc[hvg_idx].copy())
        log(f"Source-specific PCA/UMAP for {dataset}: n={sub.n_obs}, p={sub.n_vars}")
        with threadpool_limits(limits=4):
            sc.tl.pca(sub, n_comps=30, zero_center=False, svd_solver="arpack", random_state=SEED)
            sc.pp.neighbors(sub, n_neighbors=15, n_pcs=30, use_rep="X_pca", metric="euclidean", random_state=SEED)
            sc.tl.umap(sub, random_state=SEED, min_dist=0.3, spread=1.0)
        xy = np.asarray(sub.obsm["X_umap"], dtype=np.float32)
        results[dataset] = xy
        obs_out = sub.obs.copy()
        obs_out["source_specific_umap1"] = xy[:, 0]
        obs_out["source_specific_umap2"] = xy[:, 1]
        coord_parts.append(obs_out.reset_index(drop=True))
        del sub, x, obs, obs_out
        gc.collect()
    coords = pd.concat(coord_parts, ignore_index=True)
    coords.to_csv(TAB / "SOURCE_SPECIFIC_UMAP_COORDINATES.tsv.gz", sep="\t", index=False, compression="gzip")
    return results, coords


def compute_patient_sample_tables(obs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    original_cols_by_dataset = {
        ds: [f"source__{ds}__{field}" for field in PATIENT_METADATA_FIELDS[ds]
             if f"source__{ds}__{field}" in obs.columns]
        for ds in DATASETS
    }
    patient_rows = []
    patient_long = []
    sample_rows = []
    for patient_id, block in obs.groupby("global_patient_id", observed=True, sort=False):
        ds = str(block.source_dataset.iloc[0])
        original_cols = original_cols_by_dataset[ds]
        source_fields = {c.removeprefix(f"source__{ds}__"): block[c] for c in original_cols}
        clinical_json = json_values(block, original_cols)
        def clinical_values(*names: str) -> str:
            for name in names:
                col = f"source__{ds}__{name}"
                if col in block:
                    vv = vals(block[col])
                    if vv:
                        return "|".join(vv)
            return "NOT_AVAILABLE"
        for col, series in source_fields.items():
            vv = vals(series)
            if vv:
                patient_long.append({"global_patient_id": patient_id, "source_dataset": ds,
                                    "source_field": col, "observed_values_json": json.dumps(vv, ensure_ascii=False)})
        raw_samples = vals(block.source_sample_id)
        raw_samples = [x for x in raw_samples if x not in {"", "NOT_PROVIDED_BY_SOURCE"}]
        sample_status = "SOURCE_SAMPLE_ID_AVAILABLE" if raw_samples else "NOT_PROVIDED_BY_SOURCE"
        patient_rows.append({
            "global_patient_id": patient_id,
            "source_dataset": ds,
            "source_patient_or_donor_id": str(block.source_patient_or_donor_id.iloc[0]),
            "n_cells": int(len(block)),
            "n_source_samples": len(raw_samples) if raw_samples else pd.NA,
            "source_sample_ids": "|".join(raw_samples) if raw_samples else "NOT_PROVIDED_BY_SOURCE",
            "sample_id_status": sample_status,
            "reported_pathology_stage": "|".join(vals(block.reported_pathology_stage)) or "NOT_AVAILABLE",
            "invasion_category": "|".join(vals(block.invasion_category)) or "NOT_AVAILABLE",
            "histology_label": "|".join(vals(block.histology_label)) or "NOT_AVAILABLE",
            "reported_diagnosis": clinical_values("pathology", "disease", "disease_ontology_term_id"),
            "sex": clinical_values("sex", "sex_ontology_term_id"),
            "treatment_status": clinical_values("treatment_status"),
            "development_stage": clinical_values("development_stage", "development_stage_ontology_term_id"),
            "source_metadata_json": clinical_json,
        })
        if raw_samples:
            sample_groups = block[block.source_sample_id.astype(str).isin(raw_samples)].groupby("source_sample_id", observed=True, sort=False)
            for sample_id, sb in sample_groups:
                sample_rows.append({
                    "global_sample_id": str(sb.global_sample_id.iloc[0]),
                    "source_dataset": ds,
                    "source_sample_id": str(sample_id),
                    "source_patient_or_donor_ids": "|".join(vals(sb.source_patient_or_donor_id)),
                    "sample_id_status": "SOURCE_SAMPLE_ID_AVAILABLE",
                    "sample_unit_status": "SOURCE_DEFINED_SAMPLE",
                    "n_cells": int(len(sb)),
                    "reported_pathology_stage": "|".join(vals(sb.reported_pathology_stage)) or "NOT_AVAILABLE",
                    "invasion_category": "|".join(vals(sb.invasion_category)) or "NOT_AVAILABLE",
                    "histology_label": "|".join(vals(sb.histology_label)) or "NOT_AVAILABLE",
                    "reported_diagnosis": clinical_values("pathology", "disease", "disease_ontology_term_id"),
                    "sex": clinical_values("sex", "sex_ontology_term_id"),
                    "treatment_status": clinical_values("treatment_status"),
                    "development_stage": clinical_values("development_stage", "development_stage_ontology_term_id"),
                    "source_metadata_json": json_values(sb, original_cols),
                })
        else:
            # A donor-level row documents absent source sample identifiers; the
            # blank ID is intentional and is not an invented sample key.
            sample_rows.append({
                "global_sample_id": "",
                "source_dataset": ds,
                "source_sample_id": "",
                "source_patient_or_donor_ids": str(block.source_patient_or_donor_id.iloc[0]),
                "sample_id_status": "NOT_PROVIDED_BY_SOURCE",
                "sample_unit_status": "DONOR_ONLY_NO_SAMPLE_ID; NOT A SYNTHETIC SAMPLE",
                "n_cells": int(len(block)),
                "reported_pathology_stage": "NOT_AVAILABLE",
                "invasion_category": "NOT_AVAILABLE",
                "histology_label": "|".join(vals(block.histology_label)) or "NOT_AVAILABLE",
                "reported_diagnosis": clinical_values("pathology", "disease", "disease_ontology_term_id"),
                "sex": clinical_values("sex", "sex_ontology_term_id"),
                "treatment_status": clinical_values("treatment_status"),
                "development_stage": clinical_values("development_stage", "development_stage_ontology_term_id"),
                "source_metadata_json": clinical_json,
            })
    patients = pd.DataFrame(patient_rows).sort_values(["source_dataset", "source_patient_or_donor_id"])
    patient_long = pd.DataFrame(patient_long)
    samples = pd.DataFrame(sample_rows).sort_values(["source_dataset", "source_sample_id", "source_patient_or_donor_ids"])
    return patients, samples, patient_long


def marker_summaries(adata: ad.AnnData) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    genes = adata.var_names.astype(str).tolist()
    gene_ix = {g: i for i, g in enumerate(genes)}
    rows = []
    for ds in DATASETS:
        ds_mask = adata.obs.source_dataset.astype(str).to_numpy() == ds
        for l1, marker_genes in MARKER_PANELS.items():
            mask = ds_mask & (adata.obs.cell_type_level1_unified.astype(str).to_numpy() == l1)
            indices = [gene_ix[g] for g in marker_genes if g in gene_ix]
            if not mask.any() or not indices:
                continue
            xx = adata.X[np.flatnonzero(mask), :][:, indices]
            means = np.asarray(xx.mean(axis=0)).ravel()
            present = np.asarray(xx.getnnz(axis=0)).ravel() / int(mask.sum()) if sparse.issparse(xx) else (xx != 0).mean(axis=0)
            source_labels = vals(adata.obs.loc[mask, "source_cell_type_level1"])
            n_patients = int(adata.obs.loc[mask, "global_patient_id"].nunique())
            for g, mean, pct in zip([g for g in marker_genes if g in gene_ix], means, present):
                rows.append({
                    "source_dataset": ds,
                    "cell_type_level1_unified": l1,
                    "source_label_values": "|".join(source_labels),
                    "marker_gene": g,
                    "n_cells": int(mask.sum()),
                    "n_patients": n_patients,
                    "mean_log1p_expression": float(mean),
                    "fraction_cells_detected": float(pct),
                    "annotation_evidence_status": vals(adata.obs.loc[mask, "annotation_evidence_status"])[0],
                })
    evidence = pd.DataFrame(rows)
    if evidence.empty:
        raise ValueError("No canonical marker genes found in the common protein-coding universe")
    # Per-cell-type marker heatmap summary across the three sources.
    combined = evidence.groupby(["cell_type_level1_unified", "marker_gene"], as_index=False).agg(
        mean_log1p_expression=("mean_log1p_expression", "mean"),
        n_sources=("source_dataset", "nunique"),
    )
    # Standardized annotation confidence remains source-label provenance rather
    # than a classifier output. Marker support is separately represented above.
    source_label_evidence = []
    for (ds, l1, source_label), block in adata.obs.groupby(
        ["source_dataset", "cell_type_level1_unified", "source_cell_type_level1"], observed=True, sort=False
    ):
        mask = ((adata.obs.source_dataset.astype(str) == str(ds)) &
                (adata.obs.cell_type_level1_unified.astype(str) == str(l1)) &
                (adata.obs.source_cell_type_level1.astype(str) == str(source_label))).to_numpy()
        source_label_evidence.append({
            "source_dataset": str(ds),
            "source_cell_type_level1": str(source_label),
            "cell_type_level1_unified": str(l1),
            "n_cells": int(mask.sum()),
            "n_patients": int(adata.obs.loc[mask, "global_patient_id"].nunique()),
            "source_annotation_evidence_status": "|".join(vals(adata.obs.loc[mask, "annotation_evidence_status"])),
            "mapping_status": "SOURCE_LABEL_MAPPED; NOT A NEW MALIGNANCY OR CELL CLASSIFIER",
        })
    return evidence, combined, pd.DataFrame(source_label_evidence)


def cluster_markers(adata: ad.AnnData) -> tuple[pd.DataFrame, pd.DataFrame]:
    cluster = adata.obs["leiden_full3"].astype(str).to_numpy()
    categories = sorted(pd.unique(cluster), key=lambda x: int(x) if x.isdigit() else x)
    code_map = {c: i for i, c in enumerate(categories)}
    codes = np.array([code_map[c] for c in cluster], dtype=np.int32)
    n = len(codes)
    onehot = sparse.csr_matrix((np.ones(n, dtype=np.float32), (codes, np.arange(n))), shape=(len(categories), n))
    means_sparse = onehot @ adata.X
    means = means_sparse.toarray() / np.bincount(codes)[:, None]
    global_mean = np.asarray(adata.X.mean(axis=0)).ravel()
    gene_names = np.asarray(adata.var_names.astype(str))
    output = []
    cluster_rows = []
    for i, cluster_id in enumerate(categories):
        mask = codes == i
        n_cluster = int(mask.sum())
        remainder = max(n - n_cluster, 1)
        other_mean = (global_mean * n - means[i] * n_cluster) / remainder
        lfc = np.log2((means[i] + 0.05) / (other_mean + 0.05))
        order = np.argsort(lfc)[::-1][:15]
        labs = adata.obs.loc[mask, "cell_type_level1_unified"].astype(str).value_counts(normalize=True)
        source_mix = adata.obs.loc[mask, "source_dataset"].astype(str).value_counts(normalize=True)
        cluster_rows.append({
            "leiden_full3": cluster_id,
            "n_cells": n_cluster,
            "n_patients": int(adata.obs.loc[mask, "global_patient_id"].nunique()),
            "majority_cell_type_level1": str(labs.index[0]) if len(labs) else "NOT_AVAILABLE",
            "majority_cell_type_fraction": float(labs.iloc[0]) if len(labs) else np.nan,
            "majority_source": str(source_mix.index[0]) if len(source_mix) else "NOT_AVAILABLE",
            "majority_source_fraction": float(source_mix.iloc[0]) if len(source_mix) else np.nan,
            "source_proportions_json": json.dumps(source_mix.to_dict(), ensure_ascii=False),
            "cell_type_proportions_json": json.dumps(labs.to_dict(), ensure_ascii=False),
            "cluster_label_status": "DESCRIPTIVE_COMPOSITION; DOES NOT REPLACE CELL ANNOTATION",
        })
        for rank, j in enumerate(order, 1):
            output.append({
                "leiden_full3": cluster_id,
                "rank": rank,
                "gene_symbol": gene_names[j],
                "mean_log1p_expression_cluster": float(means[i, j]),
                "mean_log1p_expression_rest": float(other_mean[j]),
                "descriptive_log2_mean_ratio": float(lfc[j]),
                "n_cells_cluster": n_cluster,
                "marker_method": "PSEUDOBULK_MEAN_RANKING_NO_INFERENTIAL_P_VALUE",
            })
    return pd.DataFrame(output), pd.DataFrame(cluster_rows)


def integration_metrics(adata: ad.AnnData) -> tuple[pd.DataFrame, dict]:
    rng = np.random.default_rng(SEED)
    n = adata.n_obs
    sample_idx = np.sort(rng.choice(n, min(4000, n), replace=False))
    source = adata.obs.source_dataset.astype(str).to_numpy()
    labels = adata.obs.cell_type_level1_unified.astype(str).to_numpy()
    summary = {}
    rows = []
    for key, emb in [("before_harmony_X_pca", adata.obsm["X_pca"]), ("after_harmony_X_pca_harmony", adata.obsm["X_pca_harmony"])]:
        ee = np.asarray(emb)[sample_idx]
        for label_name, label_values in [("source_dataset", source[sample_idx]), ("cell_type_level1", labels[sample_idx])]:
            if len(np.unique(label_values)) > 1:
                score = float(silhouette_score(ee, label_values, metric="euclidean"))
            else:
                score = np.nan
            rows.append({"embedding": key, "label_axis": label_name, "silhouette_score": score,
                         "n_cells_sampled": int(len(sample_idx)), "random_seed": SEED,
                         "interpretation": "DESCRIPTIVE_ONLY; not a prespecified pass/fail threshold"})
            summary[f"{key}_{label_name}_silhouette"] = score
    if "connectivities" not in adata.obsp:
        return pd.DataFrame(rows), summary
    conn = adata.obsp["connectivities"].tocsr()
    source_cats = list(pd.unique(source))
    source_codes = pd.Categorical(source, categories=source_cats).codes
    onehot = sparse.csr_matrix((np.ones(n, dtype=np.float32), (np.arange(n), source_codes)), shape=(n, len(source_cats)))
    neighbor_source_weights = conn @ onehot
    neighbor_totals = np.asarray(conn.sum(axis=1)).ravel()
    neighbor_counts = neighbor_source_weights.toarray()
    probabilities = np.divide(neighbor_counts, neighbor_totals[:, None], out=np.zeros_like(neighbor_counts), where=neighbor_totals[:, None] > 0)
    with np.errstate(divide="ignore", invalid="ignore"):
        entropy = -np.sum(np.where(probabilities > 0, probabilities * np.log(probabilities), 0), axis=1)
    entropy_norm = entropy / np.log(max(len(source_cats), 2))
    own = np.array([probabilities[i, source_codes[i]] for i in range(n)])
    for l1 in sorted(pd.unique(labels)):
        mask = labels == l1
        present = int(pd.Series(source[mask]).nunique())
        rows.append({"embedding": "X_pca_harmony_neighbors", "label_axis": f"source_mixing_within_{l1}",
                     "silhouette_score": np.nan, "n_cells_sampled": int(mask.sum()),
                     "median_same_source_neighbor_fraction": float(np.median(own[mask])),
                     "median_normalized_source_entropy": float(np.median(entropy_norm[mask])),
                     "n_sources_present": present,
                     "interpretation": "Mixing descriptive only; not assessable as cross-source mixing when n_sources_present<2"})
    return pd.DataFrame(rows), summary


def main() -> None:
    sc.settings.verbosity = 2
    sc.settings.n_jobs = 4
    FIG.mkdir(exist_ok=True)
    TAB.mkdir(exist_ok=True)
    figure_manifest = []
    log(f"Reading integrated object {FINAL}")
    a = ad.read_h5ad(FINAL)
    if a.n_obs != 259687 or a.obs.global_patient_id.nunique() != 35:
        raise ValueError(f"Unexpected integrated totals: {a.n_obs} cells, {a.obs.global_patient_id.nunique()} patients")
    if not a.obs_names.is_unique:
        raise ValueError("Integrated obs_names are not unique")

    # Preserve original source UMAP coordinates explicitly. The source-specific
    # full derivative files remain untouched by the joint UMAP calculation.
    source_audit_file = TAB / "SOURCE_UMAP_PRESERVATION_AUDIT.tsv"
    if "X_umap_source_original" in a.obsm and source_audit_file.exists():
        source_umap_rows = pd.read_csv(source_audit_file, sep="\t").to_dict(orient="records")
        log("Verified original source UMAP coordinates already preserved in integrated object")
    else:
        original_umap = np.full((a.n_obs, 2), np.nan, dtype=np.float32)
        source_umap_rows = []
        for ds in DATASETS:
            src_path = SOURCE_OBJECTS / f"{ds}_SOURCE_ANNOTATED_FULL.h5ad"
            src = ad.read_h5ad(src_path, backed="r")
            try:
                if "X_umap" not in src.obsm:
                    raise ValueError(f"Original X_umap missing from source derivative {ds}")
                idx = a.obs_names.get_indexer(src.obs_names)
                if (idx < 0).any():
                    raise ValueError(f"Could not map {int((idx < 0).sum())} original UMAP rows for {ds}")
                xy = np.asarray(src.obsm["X_umap"], dtype=np.float32)
                if xy.shape != (src.n_obs, 2):
                    raise ValueError(f"Unexpected original UMAP dimensions for {ds}: {xy.shape}")
                original_umap[idx] = xy
                source_umap_rows.append({"source_dataset": ds, "n_cells": int(src.n_obs),
                                         "n_finite_original_umap": int(np.isfinite(xy).all(axis=1).sum()),
                                         "original_obsm_key": "X_umap", "preserved_in_integrated_key": "X_umap_source_original"})
            finally:
                src.file.close()
        a.obsm["X_umap_source_original"] = original_umap
        tmp = FINAL.with_name("LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0_SOURCE_UMAP_PATCH.h5ad")
        if tmp.exists():
            raise FileExistsError(tmp)
        log("Writing integrated object with source UMAP coordinates preserved")
        a.write_h5ad(tmp, compression="gzip")
        test = ad.read_h5ad(tmp, backed="r")
        try:
            if "X_umap_source_original" not in test.obsm or test.obsm["X_umap_source_original"].shape != (a.n_obs, 2):
                raise ValueError("Source UMAP patch verification failed")
        finally:
            test.file.close()
        os.replace(tmp, FINAL)
        pd.DataFrame(source_umap_rows).to_csv(source_audit_file, sep="\t", index=False)
        log("Original source UMAP coordinate matrix added; source objects also retain their original embeddings")

    obs = a.obs.copy()
    if "global_cell_id" not in obs:
        obs.insert(0, "global_cell_id", a.obs_names.astype(str))
    else:
        obs["global_cell_id"] = a.obs_names.astype(str)
    obs.to_csv(TAB / "MASTER_CELL_METADATA.tsv.gz", sep="\t", index=False, compression="gzip")
    mapping_cols = ["global_cell_id", "source_dataset", "source_patient_or_donor_id", "global_patient_id",
                    "source_sample_id", "global_sample_id", "sample_id_status", "reported_pathology_stage",
                    "invasion_category", "histology_label", "cell_type_level1_unified", "cell_type_level2_unified",
                    "malignancy_status_unified", "malignancy_conflict_flag"]
    obs[mapping_cols].to_csv(TAB / "PATIENT_SAMPLE_CELL_MAPPING.tsv.gz", sep="\t", index=False, compression="gzip")
    patients, samples, patient_long = compute_patient_sample_tables(a.obs)
    patients.to_csv(TAB / "MASTER_PATIENT_CLINICAL_METADATA.tsv", sep="\t", index=False)
    samples.to_csv(TAB / "MASTER_SAMPLE_METADATA.tsv", sep="\t", index=False)
    patient_long.to_csv(TAB / "PATIENT_CLINICAL_SOURCE_FIELDS_LONG.tsv", sep="\t", index=False)

    # Dataset-level cohort flow and clinical/pathology coverage.
    flow = []
    coverage = []
    for ds in DATASETS:
        block = a.obs[a.obs.source_dataset.astype(str).eq(ds)]
        patient_block = patients[patients.source_dataset.eq(ds)]
        flow.append({
            "source_dataset": ds, "n_cells": int(len(block)),
            "n_patients_or_donors": int(block.global_patient_id.nunique()),
            "n_source_sample_ids": int(block.loc[block.source_sample_id.astype(str).ne(""), "source_sample_id"].nunique()),
            "sample_id_coverage": "SOURCE_IDS_AVAILABLE" if block.source_sample_id.astype(str).ne("").any() else "NOT_PROVIDED_BY_SOURCE",
            "n_genes_in_integrated_reference": int(a.n_vars),
            "cell_id_unique": bool(block.global_cell_id.is_unique),
        })
        coverage.append({
            "source_dataset": ds,
            "n_patients_or_donors": int(len(patient_block)),
            "n_with_reported_pathology_stage": int((patient_block.reported_pathology_stage != "NOT_AVAILABLE").sum()),
            "n_with_invasion_category": int((patient_block.invasion_category != "NOT_AVAILABLE").sum()),
            "n_with_histology_label": int((patient_block.histology_label != "NOT_AVAILABLE").sum()),
            "n_with_source_sample_id": int((patient_block.sample_id_status == "SOURCE_SAMPLE_ID_AVAILABLE").sum()),
            "treatment_status_source_field_present": bool(any(f"source__{ds}__treatment_status" == c for c in a.obs.columns)),
            "clinical_metadata_policy": "source fields retained verbatim; absent fields are not inferred",
        })
    pd.DataFrame(flow).to_csv(TAB / "SOURCE_DATASET_COUNTS.tsv", sep="\t", index=False)
    pd.DataFrame(coverage).to_csv(TAB / "CLINICAL_PATHOLOGY_COVERAGE.tsv", sep="\t", index=False)

    # Celltype/source/patient composition, including patient coverage.
    celltype_dataset = a.obs.groupby(["source_dataset", "cell_type_level1_unified"], observed=True).agg(
        n_cells=("global_cell_id", "size"), n_patients=("global_patient_id", "nunique")
    ).reset_index()
    celltype_dataset["fraction_within_dataset"] = celltype_dataset.apply(
        lambda r: r.n_cells / int((a.obs.source_dataset.astype(str) == str(r.source_dataset)).sum()), axis=1
    )
    celltype_dataset.to_csv(TAB / "CELLTYPE_COUNTS_BY_SOURCE.tsv", sep="\t", index=False)
    patient_comp = a.obs.groupby(["source_dataset", "global_patient_id", "cell_type_level1_unified"], observed=True).size().rename("n_cells").reset_index()
    patient_totals = patient_comp.groupby("global_patient_id")["n_cells"].transform("sum")
    patient_comp["fraction_within_patient"] = patient_comp.n_cells / patient_totals
    patient_comp.to_csv(TAB / "CELLTYPE_PATIENT_COVERAGE.tsv", sep="\t", index=False)

    # Frozen malignancy and conflict audit; never infer negatives or revise labels.
    conflict = a.obs[a.obs.malignancy_conflict_flag.astype(bool)].copy()
    conflict_out = pd.DataFrame({
        "global_cell_id": conflict.index.astype(str),
        "source_dataset": conflict.source_dataset.astype(str).to_numpy(),
        "source_patient_or_donor_id": conflict.source_patient_or_donor_id.astype(str).to_numpy(),
        "source_sample_id": conflict.source_sample_id.astype(str).to_numpy(),
        "frozen_malignancy_status": conflict.malignancy_status_unified.astype(str).to_numpy(),
        "source_original_epithelial_status": [str(conflict.iloc[i].get(f"source__{str(ds)}__final_epithelial_status", "NOT_AVAILABLE")) for i, ds in enumerate(conflict.source_dataset.astype(str))],
        "decision": "UNRESOLVED_CONFLICT_PRESERVED; FROZEN_POSITIVE_NOT_OVERRIDDEN",
    })
    conflict_out.to_csv(TAB / "MALIGNANCY_CONFLICT_AUDIT.tsv", sep="\t", index=False)

    log("Computing canonical marker annotation evidence")
    marker_evidence, marker_heat, source_label_evidence = marker_summaries(a)
    marker_evidence.to_csv(TAB / "ANNOTATION_EVIDENCE.tsv", sep="\t", index=False)
    source_label_evidence.to_csv(TAB / "SOURCE_LABEL_CROSSWALK_EVIDENCE.tsv", sep="\t", index=False)
    marker_heat.to_csv(TAB / "CANONICAL_MARKER_HEATMAP_VALUES.tsv", sep="\t", index=False)
    annotation_summary = a.obs.groupby(
        ["source_dataset", "cell_type_level1_unified", "cell_type_level2_unified"], observed=True
    ).agg(n_cells=("global_cell_id", "size"), n_patients=("global_patient_id", "nunique")).reset_index()
    source_l1_map = source_label_evidence.groupby(
        ["source_dataset", "cell_type_level1_unified"], as_index=False
    ).agg(source_labels=("source_cell_type_level1", lambda x: "|".join(sorted(set(map(str, x))))),
          source_annotation_evidence_status=("source_annotation_evidence_status", lambda x: "|".join(sorted(set(map(str, x))))))
    annotation_summary = annotation_summary.merge(source_l1_map, on=["source_dataset", "cell_type_level1_unified"], how="left")
    annotation_summary.to_csv(TAB / "UNIFIED_CELLTYPE_ANNOTATION.tsv", sep="\t", index=False)

    log("Ranking descriptive Leiden cluster markers")
    cluster_marker_table, cluster_summary = cluster_markers(a)
    cluster_marker_table.to_csv(TAB / "SC_CLUSTER_MARKERS.tsv", sep="\t", index=False)
    cluster_summary.to_csv(TAB / "LEIDEN_CLUSTER_ANNOTATION.tsv", sep="\t", index=False)

    log("Computing source mixing and pre/post embedding diagnostics")
    mixing, sil_summary = integration_metrics(a)
    mixing.to_csv(TAB / "INTEGRATION_MIXING_QA.tsv", sep="\t", index=False)
    (TAB / "INTEGRATION_EMBEDDING_DIAGNOSTICS.json").write_text(json.dumps(sil_summary, indent=2, ensure_ascii=False), encoding="utf-8")

    # Independent per-source UMAPs use the same common 3,000 HVGs, but fit a
    # distinct PCA/neighbor graph/UMAP within each cohort. Original UMAPs stay
    # separately preserved in X_umap_source_original and source full objects.
    source_xy, source_coord_table = source_specific_umaps(a)

    # Figures: S2A atlas panels.
    joint_xy = np.asarray(a.obsm["X_umap"], dtype=np.float32)
    obs_plot = a.obs
    draw_categorical_umap(joint_xy, obs_plot.leiden_full3, "Joint Harmony UMAP: Leiden clusters", "S2A_01_joint_umap_leiden", figure_manifest, "S2A", "Joint Harmony-space UMAP colored by Leiden cluster")
    draw_categorical_umap(joint_xy, obs_plot.cell_type_level1_unified, "Joint Harmony UMAP: unified level-1 cell type", "S2A_02_joint_umap_celltype_level1", figure_manifest, "S2A", "Joint UMAP colored by harmonized broad cell type")
    draw_categorical_umap(joint_xy, obs_plot.cell_type_level2_unified, "Joint Harmony UMAP: level-2 cell type", "S2A_03_joint_umap_celltype_level2", figure_manifest, "S2A", "Joint UMAP colored by supported/source-specific level-2 annotation")
    draw_categorical_umap(joint_xy, obs_plot.source_dataset, "Joint Harmony UMAP: source dataset", "S2A_04_joint_umap_source", figure_manifest, "S2A", "Joint UMAP colored by source dataset")
    draw_categorical_umap(joint_xy, obs_plot.global_patient_id, "Joint Harmony UMAP: patient/donor", "S2A_05_joint_umap_patient", figure_manifest, "S2A", "Joint UMAP colored by namespaced patient/donor ID", figsize=(11, 8))

    # Marker heatmap using per-source means, transparent about sources represented.
    heat = marker_heat.pivot(index="cell_type_level1_unified", columns="marker_gene", values="mean_log1p_expression")
    if len(heat.columns):
        fig_w = max(12, len(heat.columns) * 0.30)
        fig, ax = plt.subplots(figsize=(fig_w, 6))
        sns.heatmap(heat, cmap="mako", linewidths=0.1, ax=ax, cbar_kws={"label": "Mean log1p expression"})
        ax.set_title("Canonical marker support by unified level-1 cell type")
        ax.set_xlabel("Protein-coding marker genes")
        ax.set_ylabel("Unified cell type")
        plt.xticks(rotation=90, fontsize=7)
        save_fig(fig, "S2A_06_canonical_marker_heatmap", figure_manifest, "Mean expression of canonical cell-type marker genes, averaged across available sources", "S2A")

    # Independent source-specific UMAPs, colored by the unified broad label.
    for ds in DATASETS:
        m = obs_plot.source_dataset.astype(str).to_numpy() == ds
        draw_categorical_umap(source_xy[ds], obs_plot.loc[m, "cell_type_level1_unified"],
                              f"{ds}: independent source-specific UMAP by unified cell type",
                              f"S2A_07_{ds}_source_umap_celltype", figure_manifest, "S2A",
                              f"New cohort-specific UMAP fitted on common integration HVGs; original source UMAP preserved separately")

    # GSE189357 pathology-stage distribution and cell composition.
    ds = "GSE189357"
    m = obs_plot.source_dataset.astype(str).to_numpy() == ds
    stage = obs_plot.loc[m, "invasion_category"].astype(str)
    stage_coords = joint_xy[m]
    draw_categorical_umap(stage_coords, stage, "GSE189357 joint embedding view by AIS/MIA/IAC", "GSE189357_pathology_stage_joint_umap", figure_manifest, "PROJECT_CLINICAL", "GSE189357 cells shown in joint UMAP coordinates, colored by source-provided AIS/MIA/IAC label")
    stage_comp = obs_plot.loc[m].groupby(["invasion_category", "cell_type_level1_unified"], observed=True).size().rename("n_cells").reset_index()
    denom = stage_comp.groupby("invasion_category")["n_cells"].transform("sum")
    stage_comp["fraction_within_stage"] = stage_comp.n_cells / denom
    stage_comp.to_csv(TAB / "GSE189357_CELLTYPE_BY_PATHOLOGY_STAGE.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(10, 6))
    pivot = stage_comp.pivot(index="invasion_category", columns="cell_type_level1_unified", values="fraction_within_stage").fillna(0)
    pivot = pivot.reindex(["AIS", "MIA", "IAC"])
    pivot.plot(kind="bar", stacked=True, ax=ax, colormap="tab20")
    ax.set_ylabel("Fraction of cells")
    ax.set_xlabel("Source-reported pathology stage")
    ax.set_title("GSE189357 cell-type composition by pathology stage")
    ax.legend(title="Unified level-1 type", bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7, frameon=False)
    fig.subplots_adjust(right=0.78)
    save_fig(fig, "GSE189357_celltype_composition_by_pathology", figure_manifest, "Within-stage cell-type composition; patients are the clinical units", "PROJECT_CLINICAL")

    # KAP histology: preserve the four source labels without mapping to invasion stage.
    ds = "KAP241022"
    m = obs_plot.source_dataset.astype(str).to_numpy() == ds
    hist = obs_plot.loc[m, "histology_label"].astype(str)
    draw_categorical_umap(joint_xy[m], hist, "KAP241022 joint embedding view by source histology", "KAP241022_histology_joint_umap", figure_manifest, "PROJECT_CLINICAL", "KAP241022 source-provided histology labels; not mapped to AIS/MIA/IAC")
    kap_comp = obs_plot.loc[m].groupby(["histology_label", "cell_type_level1_unified"], observed=True).size().rename("n_cells").reset_index()
    denom = kap_comp.groupby("histology_label")["n_cells"].transform("sum")
    kap_comp["fraction_within_histology"] = kap_comp.n_cells / denom
    kap_comp.to_csv(TAB / "KAP241022_CELLTYPE_BY_HISTOLOGY.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(10, 6))
    pivot = kap_comp.pivot(index="histology_label", columns="cell_type_level1_unified", values="fraction_within_histology").fillna(0)
    pivot = pivot.reindex(["A/P", "A/P + Solid", "MP", "Solid"])
    pivot.plot(kind="bar", stacked=True, ax=ax, colormap="tab20")
    ax.set_ylabel("Fraction of cells")
    ax.set_xlabel("Author-provided histology pattern")
    ax.set_title("KAP241022 cell-type composition by source histology")
    ax.legend(title="Unified level-1 type", bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7, frameon=False)
    fig.subplots_adjust(right=0.78)
    save_fig(fig, "KAP241022_celltype_composition_by_histology", figure_manifest, "Within-source-histology cell-type composition; author labels retained verbatim", "PROJECT_CLINICAL")

    # Pre/post source distribution and celltype/source/patient relationship plots.
    rng = np.random.default_rng(SEED)
    n_show = min(20000, a.n_obs)
    sampled = np.sort(rng.choice(a.n_obs, n_show, replace=False))
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    for ax, emb_key, title in [(axes[0], "X_pca", "Before Harmony: joint PCA"), (axes[1], "X_umap", "After Harmony: joint UMAP")]:
        emb = np.asarray(a.obsm[emb_key])[sampled]
        lab = obs_plot.iloc[sampled].source_dataset.astype(str).to_numpy()
        for cat, color in zip(DATASETS, sns.color_palette(PALETTE, n_colors=3)):
            mm = lab == cat
            ax.scatter(emb[mm, 0], emb[mm, 1], s=0.35, alpha=0.65, label=cat, c=[color], linewidths=0, rasterized=True)
        ax.set_title(title)
        ax.set_xlabel("component 1")
        ax.set_ylabel("component 2")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.legend(frameon=False, fontsize=8, markerscale=5)
    save_fig(fig, "integration_source_distribution_before_after", figure_manifest, "Same 20,000-cell sample colored by source before and after Harmony embedding correction", "PROJECT_INTEGRATION")

    pt = patient_comp.pivot(index="global_patient_id", columns="cell_type_level1_unified", values="fraction_within_patient").fillna(0)
    pt = pt.reindex(columns=[x for x in ["Epithelial", "T", "NK", "Myeloid", "B", "Plasma", "Fibroblast", "Endothelial", "Pericyte/SMC", "Mast", "Other/Unresolved"] if x in pt.columns])
    pt.to_csv(TAB / "PATIENT_CELLTYPE_FRACTIONS.tsv", sep="\t")
    fig, ax = plt.subplots(figsize=(10, max(7, 0.24 * len(pt))))
    sns.heatmap(pt, cmap="viridis", vmin=0, vmax=1, ax=ax, cbar_kws={"label": "Fraction within patient"})
    ax.set_title("Cell-type composition by patient/donor")
    ax.set_xlabel("Unified level-1 cell type")
    ax.set_ylabel("Namespaced patient/donor")
    save_fig(fig, "celltype_patient_composition_heatmap", figure_manifest, "Patient-level cell composition; source patient identifiers are namespaced")

    ds_comp = celltype_dataset.pivot(index="source_dataset", columns="cell_type_level1_unified", values="fraction_within_dataset").fillna(0)
    fig, ax = plt.subplots(figsize=(10, 6))
    ds_comp.plot(kind="bar", stacked=True, ax=ax, colormap="tab20")
    ax.set_ylabel("Fraction within source dataset")
    ax.set_xlabel("Source dataset")
    ax.set_title("Unified cell types across datasets")
    ax.legend(title="Unified level-1 type", bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=7, frameon=False)
    fig.subplots_adjust(right=0.78)
    save_fig(fig, "celltype_source_composition_stacked", figure_manifest, "Cell-type/source distribution; source-level denominators are cells")

    # Clinical/pathology coverage matrix: only source fields actually available.
    coverage_cols = ["reported_pathology_stage", "invasion_category", "histology_label", "sample_id_status"]
    cov = pd.DataFrame(index=patients.global_patient_id.astype(str))
    for col in coverage_cols:
        cov[col] = (patients[col].astype(str).ne("NOT_AVAILABLE") &
                    patients[col].astype(str).ne("NOT_PROVIDED_BY_SOURCE")).to_numpy(dtype=bool)
    cov.index.name = "global_patient_id"
    cov.columns = ["Reported pathology", "Invasion category", "Histology label", "Source sample ID"]
    fig, ax = plt.subplots(figsize=(8, 10))
    sns.heatmap(cov.astype(int), cmap=sns.color_palette(["#f2f2f2", "#238b45"], as_cmap=True), cbar=False,
                linewidths=0.4, linecolor="white", ax=ax, vmin=0, vmax=1, annot=False)
    ax.set_title("Clinical/pathology field coverage by patient/donor")
    ax.set_xlabel("Field available in source")
    ax.set_ylabel("Namespaced patient/donor")
    save_fig(fig, "clinical_pathology_coverage_matrix", figure_manifest, "Coverage indicates source data presence, not endpoint completeness")

    # Frozen positive-only malignancy and unclassified status counts.
    mal = a.obs.groupby(["source_dataset", "malignancy_status_unified"], observed=True).size().rename("n_cells").reset_index()
    mal.to_csv(TAB / "MALIGNANCY_STATUS_COUNTS.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(10, 6))
    pmal = mal.pivot(index="source_dataset", columns="malignancy_status_unified", values="n_cells").fillna(0)
    pmal.plot(kind="bar", stacked=True, ax=ax, color=["#7f7f7f", "#c44e52"])
    ax.set_ylabel("Cells")
    ax.set_title("Frozen malignant-positive labels vs unclassified cells")
    ax.set_xlabel("Source dataset")
    ax.legend(title="Status", bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=8, frameon=False)
    fig.subplots_adjust(right=0.75)
    save_fig(fig, "frozen_malignancy_positive_and_unclassified", figure_manifest, "Only frozen positives are positive; all remaining cells remain unclassified", "S2B_REUSE")

    conflict_counts = conflict_out.groupby("source_dataset").size().rename("n_conflict_cells").reindex(DATASETS, fill_value=0).reset_index()
    conflict_counts.to_csv(TAB / "MALIGNANCY_CONFLICT_COUNTS.tsv", sep="\t", index=False)
    fig, ax = plt.subplots(figsize=(9, 5))
    ax.bar(conflict_counts.source_dataset, conflict_counts.n_conflict_cells, color="#dd8452")
    ax.set_ylabel("Cells flagged as unresolved conflict")
    ax.set_title("Frozen malignant-positive labels overlapping source-normal epithelial status")
    ax.set_xlabel("Source dataset")
    for i, v in enumerate(conflict_counts.n_conflict_cells):
        ax.text(i, v, f"{int(v):,}", ha="center", va="bottom", fontsize=9)
    save_fig(fig, "frozen_malignancy_unresolved_conflicts", figure_manifest, "Conflicting frozen/source labels are reported, not reconciled or overwritten", "PROJECT_MALIGNANCY_QA")

    # Reuse existing frozen CNV values; do not refit CNV or infer malignancy.
    cnv_records = []
    for ds in ["GSE189357", "GSE171145"]:
        col = f"source__{ds}__cnv_score"
        if col in a.obs:
            tmp_cnv = a.obs.loc[a.obs.source_dataset.astype(str).eq(ds), ["global_patient_id", "malignancy_status_unified"]].copy()
            tmp_cnv["source_dataset"] = ds
            tmp_cnv["cnv_score_existing_frozen"] = pd.to_numeric(a.obs.loc[tmp_cnv.index, col], errors="coerce")
            cnv_records.append(tmp_cnv.reset_index(names="global_cell_id"))
    cnv_available = bool(cnv_records)
    if cnv_available:
        cnv_df = pd.concat(cnv_records, ignore_index=True)
        cnv_df.to_csv(TAB / "FROZEN_CNV_SCORE_CELL_VALUES.tsv.gz", sep="\t", index=False, compression="gzip")
        fig, ax = plt.subplots(figsize=(10, 6))
        sns.violinplot(data=cnv_df, x="source_dataset", y="cnv_score_existing_frozen", hue="malignancy_status_unified",
                       inner="quartile", cut=0, ax=ax, density_norm="width")
        ax.set_title("Previously stored CNV evidence score (reused; not recomputed)")
        ax.set_xlabel("Source dataset")
        ax.set_ylabel("Existing source cnv_score")
        save_fig(fig, "frozen_cnv_score_reuse", figure_manifest, "Reuses source-object cnv_score only; no CNV model was run", "S2C_REUSE")
    gi_candidates = [c for c in a.obs.columns if "gi_score" in c.lower() or "genomic_instability" in c.lower()]
    (TAB / "FROZEN_ASSET_PANEL_AUDIT.json").write_text(json.dumps({
        "S2B_frozen_positive_only_status_available": True,
        "S2C_existing_cnv_score_available": cnv_available,
        "S2D_existing_GI_score_fields": gi_candidates,
        "S2D_status": "NOT_AVAILABLE_NOT_RECOMPUTED" if not gi_candidates else "EXISTING_FIELD_CANDIDATES_REVIEWED",
        "no_malignancy_or_CNV_models_rerun": True,
    }, indent=2, ensure_ascii=False), encoding="utf-8")

    # Cluster/celltype annotation outputs and actual joint UMAP cluster count.
    (TAB / "SOURCE_UMAP_PRESERVATION_AUDIT.tsv").to_csv if False else None
    pd.DataFrame(figure_manifest).to_csv(TAB / "FIGURE_MANIFEST.tsv", sep="\t", index=False)

    mixing_rows = mixing.copy()
    metrics_rows = mixing_rows[mixing_rows.embedding.isin(["before_harmony_X_pca", "after_harmony_X_pca_harmony"])].copy()
    source_sil_before = sil_summary.get("before_harmony_X_pca_source_dataset_silhouette")
    source_sil_after = sil_summary.get("after_harmony_X_pca_harmony_source_dataset_silhouette")
    cell_sil_before = sil_summary.get("before_harmony_X_pca_cell_type_level1_silhouette")
    cell_sil_after = sil_summary.get("after_harmony_X_pca_harmony_cell_type_level1_silhouette")
    high_label = a.obs.groupby("leiden_full3", observed=True).cell_type_level1_unified.apply(lambda x: x.astype(str).value_counts(normalize=True).iloc[0])
    source_umap_audit = pd.DataFrame(source_umap_rows)
    conflict_n = int(len(conflict_out))
    stage_values = sorted(set(a.obs.loc[a.obs.source_dataset.astype(str).eq("GSE189357"), "invasion_category"].astype(str)))
    kap_hist_values = sorted(set(a.obs.loc[a.obs.source_dataset.astype(str).eq("KAP241022"), "histology_label"].astype(str)))
    source_size = a.obs.source_dataset.astype(str).value_counts().to_dict()
    qa = f"""# Integration QA report

## Result status

`REFERENCE_STATUS = EXPLORATORY_REFERENCE_UNVALIDATED_FOR_CROSS_STUDY_INFERENCE`

This is a joint reference/annotation asset, not a clinical, outcome, Kpy-state, or biological-effect analysis. Harmony changes only low-dimensional embeddings; the integrated expression matrix and `layers/counts` are retained unchanged from the derived inputs.

## Cohort and identity checks

- Cells: **{a.n_obs:,}**; common protein-coding features: **{a.n_vars:,}**; unique namespaced patients/donors: **{a.obs.global_patient_id.nunique():,}**.
- Per-source cell totals: `{json.dumps(source_size, ensure_ascii=False)}`.
- Source sample IDs: GSE189357 and GSE171145 retained; KAP241022 has no sample identifier in the supplied object, so no synthetic sample ID was created. Donor-level records are explicitly marked `NOT_PROVIDED_BY_SOURCE`.
- GSE189357 source pathology labels retained: `{', '.join(stage_values)}`.
- GSE171145 is labeled LUAD, but invasion category remains `NOT_AVAILABLE`; it was not recoded to IAC.
- KAP241022 histology labels retained verbatim: `{', '.join(kap_hist_values)}` and were not mapped to AIS/MIA/IAC.
- Input H5ADs were read-only. Source-specific annotated derivatives retain all original variables, obs fields, and original `X_umap` coordinates.
- Original source `X_umap` coordinates are also preserved in integrated `.obsm['X_umap_source_original']`; the new joint Harmony UMAP remains `.obsm['X_umap']`.

## Integration and expression handling

- Shared gene mapping: exact, nonempty symbols unique within each source; KAP CELLxGENE `feature_name` + `feature_type=protein_coding` anchors biotype; common universe contains {a.n_vars:,} genes. No duplicate symbols were arbitrarily aggregated.
- GSE189357/GSE171145 used existing STEP2A-R2 `normalize_total(target_sum=10000)+log1p` X matrices. KAP integer-valued raw counts were normalized to 10,000 and log1p only in the derived common-feature copy. Raw counts are preserved in `layers/counts` for all sources.
- Batch-aware Scanpy HVG selected {int(a.var.highly_variable.sum()):,} joint features. Scanpy PCA used 30 components; Harmony grouped by source dataset; 15-neighbor graph; joint UMAP; Leiden resolution 0.4.
- Sampled descriptive silhouette, source before/after: **{source_sil_before:.4f} → {source_sil_after:.4f}**; level-1 cell-type silhouette: **{cell_sil_before:.4f} → {cell_sil_after:.4f}** (4,000-cell fixed-seed sample). These are descriptive diagnostics, not pass/fail thresholds.
- The graph-level source mixing by broad cell type is in `tables/INTEGRATION_MIXING_QA.tsv`. For cell types absent from a source, cross-source mixing is not assessable.
- Harmony is retained as an exploratory embedding. Source-specific UMAPs were separately fitted on the same common HVG set; source-specific originals are preserved. Cross-study biological equivalence is not claimed.

## Annotation and malignancy provenance

- Unified level-1 classes are a deterministic crosswalk from STEP2A-R2 labels and KAP author annotations. Source labels, fine labels, confidence/provenance and all source obs fields remain available in `MASTER_CELL_METADATA.tsv.gz` and the source-specific objects.
- Canonical marker evidence and cell/patient coverage are tabulated in `ANNOTATION_EVIDENCE.tsv`; descriptive cluster marker ranking is in `SC_CLUSTER_MARKERS.tsv` and contains no inferential p-values. Cluster labels do not replace cell annotations.
- Frozen positive-only malignancy labels were preserved. All cells not in those positive-only objects remain unclassified; no negative labels were inferred.
- Frozen positive vs source-normal epithelial conflicts: **{conflict_n:,}** (expected to remain unresolved; no status was overridden).
- Existing `cnv_score` was reused for plot/table only. No inferCNV, CopyKAT, TCfinder, or other malignancy model was run. No GI-score field was found in the frozen object metadata; corresponding S2D content is marked unavailable.

## Restrictions respected

No Kpy scoring, 75-gene reanalysis, CellChat, CytoSig, spatial analysis, virtual perturbation, survival/outcome analysis, or new malignancy classification was performed. No external expression matrix was downloaded.
"""
    (OUT / "INTEGRATION_QA_REPORT.md").write_text(qa, encoding="utf-8")

    template_rows = [
        {"template_panel": "S2A-UMAP-LEIDEN", "requirement": "Joint UMAP colored by Leiden", "status": "COMPLETE", "evidence": "S2A_01_joint_umap_leiden.pdf/png"},
        {"template_panel": "S2A-UMAP-L1", "requirement": "Joint UMAP colored by level-1 cell type", "status": "COMPLETE", "evidence": "S2A_02_joint_umap_celltype_level1.pdf/png"},
        {"template_panel": "S2A-UMAP-L2", "requirement": "Joint UMAP colored by supported level-2 labels", "status": "COMPLETE", "evidence": "S2A_03_joint_umap_celltype_level2.pdf/png"},
        {"template_panel": "S2A-SOURCE", "requirement": "Joint UMAP colored by dataset", "status": "COMPLETE", "evidence": "S2A_04_joint_umap_source.pdf/png"},
        {"template_panel": "S2A-PATIENT", "requirement": "Joint UMAP colored by patient/donor", "status": "COMPLETE", "evidence": "S2A_05_joint_umap_patient.pdf/png"},
        {"template_panel": "S2A-MARKERS", "requirement": "Major cell-type marker heatmap", "status": "COMPLETE", "evidence": "S2A_06_canonical_marker_heatmap.pdf/png; ANNOTATION_EVIDENCE.tsv"},
        {"template_panel": "S2A-COHORT-UMAPS", "requirement": "Three cohort-specific cell-type UMAPs", "status": "COMPLETE", "evidence": "Three S2A_07_*_source_umap_celltype.pdf/png"},
        {"template_panel": "S2B-MALIGNANCY", "requirement": "Frozen malignancy label evidence, no refit", "status": "REUSED_EXISTING_FROZEN_POSITIVE_ONLY_LABELS", "evidence": "frozen_malignancy_positive_and_unclassified.pdf/png"},
        {"template_panel": "S2C-CNV", "requirement": "Existing CNV evidence, no refit", "status": "REUSED_EXISTING_CNV_SCORE" if cnv_available else "NOT_AVAILABLE", "evidence": "frozen_cnv_score_reuse.pdf/png" if cnv_available else "No frozen CNV score"},
        {"template_panel": "S2D-GI-SCORE", "requirement": "Existing GI score only; no model rerun", "status": "NOT_AVAILABLE_NOT_RECOMPUTED" if not gi_candidates else "EXISTING_FIELD_REVIEW_REQUIRED", "evidence": "No GI-score field found in frozen input obs" if not gi_candidates else "See FROZEN_ASSET_PANEL_AUDIT.json"},
    ]
    pd.DataFrame(template_rows).to_csv(TAB / "TEMPLATE_FIGURE_COMPLETENESS.tsv", sep="\t", index=False)

    # Re-write figure manifest after all figures, including reused source evidence.
    pd.DataFrame(figure_manifest).to_csv(TAB / "FIGURE_MANIFEST.tsv", sep="\t", index=False)
    log(f"Generated {len(figure_manifest)} formal figures; postprocessing tables and QA complete")
    del a
    gc.collect()


if __name__ == "__main__":
    with warnings.catch_warnings():
        warnings.simplefilter("default")
        main()

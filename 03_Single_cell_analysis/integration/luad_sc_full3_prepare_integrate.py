from __future__ import annotations

import gc
import json
import os
import sys
import time
from pathlib import Path

os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scanpy.external as sce
from scipy import sparse
from threadpoolctl import threadpool_limits

TAG = "20261019T024735Z"
OUT = Path(os.environ["KPY_SC_OUTPUT_ROOT"]).expanduser()
INPUTS = {
    "GSE189357": Path(os.environ["KPY_SC_GSE189357_H5AD"]).expanduser(),
    "GSE171145": Path(os.environ["KPY_SC_GSE171145_H5AD"]).expanduser(),
    "KAP241022": Path(os.environ["KPY_SC_KAP241022_H5AD"]).expanduser(),
}
ID_COLS = {"GSE189357": "patient_id", "GSE171145": "patient_id", "KAP241022": "donor_id"}
SAMPLE_COLS = {"GSE189357": "sample_id", "GSE171145": "sample_id", "KAP241022": None}
R2_COARSE = {
    "EPITHELIAL": "Epithelial", "T_CELL": "T", "NK_CELL": "NK", "MYELOID": "Myeloid",
    "B_CELL": "B", "PLASMA_CELL": "Plasma", "FIBROBLAST": "Fibroblast",
    "ENDOTHELIAL": "Endothelial", "MAST_CELL": "Mast", "SMALL_CLUSTER_UNRESOLVED": "Other/Unresolved",
    "MIXED_OR_UNRESOLVED": "Other/Unresolved",
}
KAP_LEVEL1 = {
    "Epithelial": "Epithelial", "T.CD4": "T", "T.CD8": "T", "Treg": "T", "Tgd": "T",
    "NKT": "T", "NK-like": "NK", "Mac.Infiltrated": "Myeloid", "Mac.PPARG": "Myeloid",
    "Myeloid.Prolif": "Myeloid", "Mon": "Myeloid", "cDC": "Myeloid", "pDC": "Myeloid",
    "Neutrophil": "Myeloid", "B": "B", "Plasma": "Plasma", "Fibroblast": "Fibroblast",
    "Endothelial": "Endothelial", "Pericyte": "Pericyte/SMC", "Mast": "Mast",
    "ILC": "Other/Unresolved", "Lymphoid.Prolif": "Other/Unresolved",
}
L2_R2 = {
    "AT1": "Alveolar type 1 epithelial", "AT2": "Alveolar type 2 epithelial", "CLUB": "Club epithelial",
    "CILIATED": "Ciliated epithelial", "BASAL": "Basal epithelial", "EPITHELIAL_OTHER": "Other epithelial",
}


def log(msg: str) -> None:
    print(f"[{time.strftime('%Y-%m-%dT%H:%M:%S')}] {msg}", flush=True)


def l2_kap(x: str, l1: str) -> str:
    if l1 == "Epithelial":
        return "Epithelial (author subtype unresolved)"
    if x.startswith("T.CD4"):
        return "T cell - CD4 / " + x
    if x.startswith("T.CD8"):
        return "T cell - CD8 / " + x
    if x == "Treg":
        return "Regulatory T cell"
    if x == "Tgd":
        return "Gamma-delta T cell"
    if x == "NKT":
        return "Natural killer T cell"
    if x == "NK":
        return "NK cell"
    if x.startswith("Mac."):
        return "Macrophage / " + x
    if x.startswith("Mon."):
        return "Monocyte / " + x
    if x.startswith("cDC"):
        return "Conventional dendritic cell / " + x
    if x == "pDC":
        return "Plasmacytoid dendritic cell"
    if x == "Neutrophil":
        return "Neutrophil"
    if x == "B.SELL":
        return "B cell / B.SELL (source label retained)"
    if x == "B.CD38":
        return "CD38-positive B cell"
    if x == "B":
        return "B cell"
    if x == "Plasma":
        return "Plasma cell"
    if x == "Plasmablast":
        return "Plasmablast"
    return f"{l1} (source subtype: {x})"


def add_standardized_metadata(a: ad.AnnData, dataset: str) -> ad.AnnData:
    obs = a.obs
    original_cell = obs.index.astype(str)
    patient_col = ID_COLS[dataset]
    patient_id = obs[patient_col].astype(str)
    sample_col = SAMPLE_COLS[dataset]
    if sample_col is None:
        sample_id = pd.Series([""] * len(obs), index=obs.index, dtype="object")
        sample_status = pd.Series(["NOT_PROVIDED_BY_SOURCE"] * len(obs), index=obs.index, dtype="object")
    else:
        sample_id = obs[sample_col].astype("string").fillna("").astype(str)
        sample_status = pd.Series(np.where(sample_id.ne(""), "SOURCE_SAMPLE_ID_AVAILABLE", "SOURCE_SAMPLE_ID_MISSING"), index=obs.index)
    obs["source_dataset"] = dataset
    obs["source_cell_id"] = original_cell
    obs["global_cell_id"] = dataset + "::" + original_cell
    obs["source_patient_or_donor_id"] = patient_id
    obs["global_patient_id"] = dataset + "::" + patient_id
    obs["source_sample_id"] = sample_id.to_numpy()
    obs["global_sample_id"] = np.where(sample_id.ne(""), dataset + "::" + sample_id.astype(str), "")
    obs["sample_id_status"] = sample_status.astype(str).to_numpy()

    if dataset in {"GSE189357", "GSE171145"}:
        coarse = obs["cell_type_coarse_step2a"].astype(str)
        l1 = coarse.map(R2_COARSE).fillna("Other/Unresolved")
        fine = obs["cell_type_fine_step2a"].astype(str)
        l2 = []
        for c, f, one in zip(coarse, fine, l1):
            if one == "Epithelial":
                l2.append(L2_R2.get(f, "Epithelial (subtype unresolved)"))
            elif one == "Other/Unresolved":
                l2.append("Unresolved / " + c)
            else:
                l2.append(one + " (subtype not resolved in source atlas)")
        obs["source_cell_type_level1"] = coarse
        obs["source_cell_type_level2"] = fine
        obs["cell_type_level1_unified"] = l1.astype(str).to_numpy()
        obs["cell_type_level2_unified"] = np.asarray(l2, dtype=object)
        obs["annotation_evidence_status"] = obs["annotation_confidence_step2a"].astype(str).to_numpy()
        if dataset == "GSE189357":
            obs["reported_pathology_stage"] = obs["pathology"].astype(str).to_numpy()
            obs["invasion_category"] = obs["pathology"].astype(str).to_numpy()
            obs["histology_label"] = "NOT_APPLICABLE_FOR_THIS_SOURCE"
        else:
            obs["reported_pathology_stage"] = "NOT_AVAILABLE"
            obs["invasion_category"] = "NOT_AVAILABLE"
            obs["histology_label"] = "NOT_AVAILABLE"
        positive = obs["frozen_malignant_positive_only"].astype(str).eq("FROZEN_POSITIVE")
        obs["malignancy_status_unified"] = np.where(positive, "FROZEN_POSITIVE", "UNCLASSIFIED_NOT_IN_POSITIVE_ONLY_INPUT")
        conflict = positive & obs["final_epithelial_status"].astype(str).eq("FINAL_NORMAL_EPITHELIAL")
        obs["malignancy_conflict_flag"] = conflict.to_numpy(dtype=bool)
        obs["malignancy_label_provenance"] = "FROZEN_POSITIVE_ONLY_OBJECT; NONPOSITIVE CELLS NOT RECLASSIFIED"
    else:
        source_l1 = obs["author_cell_type_level_1"].astype(str)
        l1 = source_l1.map(KAP_LEVEL1).fillna("Other/Unresolved")
        source_l2 = obs["author_cell_type_level_2"].astype(str)
        l2 = [l2_kap(x, y) for x, y in zip(source_l2, l1.astype(str))]
        obs["source_cell_type_level1"] = source_l1
        obs["source_cell_type_level2"] = source_l2
        obs["cell_type_level1_unified"] = l1.astype(str).to_numpy()
        obs["cell_type_level2_unified"] = np.asarray(l2, dtype=object)
        obs["annotation_evidence_status"] = "AUTHOR_ANNOTATION_TRANSFERRED; NOT_RECLASSIFIED"
        obs["reported_pathology_stage"] = "NOT_AVAILABLE"
        obs["invasion_category"] = "NOT_AVAILABLE"
        obs["histology_label"] = obs["luad_histologic_subtype"].astype(str).to_numpy()
        obs["malignancy_status_unified"] = "UNCLASSIFIED_NO_FROZEN_MALIGNANCY_LABEL"
        obs["malignancy_conflict_flag"] = False
        obs["malignancy_label_provenance"] = "NO_FROZEN_MALIGNANCY_LABEL_IN_SOURCE; NO CNV INFERENCE PERFORMED"

    # Do not let concat turn categorical source labels into implicit status calls.
    for col in ["source_dataset", "global_cell_id", "global_patient_id", "global_sample_id", "source_patient_or_donor_id",
                "source_sample_id", "sample_id_status", "cell_type_level1_unified", "cell_type_level2_unified",
                "annotation_evidence_status", "reported_pathology_stage", "invasion_category", "histology_label",
                "malignancy_status_unified", "malignancy_label_provenance"]:
        obs[col] = obs[col].astype(str)
    obs["malignancy_conflict_flag"] = obs["malignancy_conflict_flag"].astype(bool)
    a.obs_names = pd.Index(obs["global_cell_id"].astype(str), name="global_cell_id")
    if not a.obs_names.is_unique:
        raise ValueError(f"Namespaced global cell IDs not unique in {dataset}")
    return a


def main() -> None:
    sc.settings.verbosity = 2
    sc.settings.n_jobs = 4
    out_objects = OUT / "objects"
    src_dir = out_objects / "source_annotated_full"
    prep_dir = out_objects / "prepared_common_protein_coding"
    src_dir.mkdir(parents=True, exist_ok=True)
    prep_dir.mkdir(parents=True, exist_ok=True)
    feature_map = pd.read_csv(OUT / "tables" / "COMMON_PROTEIN_CODING_FEATURE_MAP.tsv", sep="\t", dtype=str)
    prepared_paths = {}
    integration_params = {
        "gene_universe": "17,226 exact common symbols; unique within each dataset; protein_coding per CELLxGENE KAP feature_type",
        "normalization": "GSE189357 and GSE171145 existing normalize_total(target_sum=10000)+log1p X reused; KAP integer raw counts normalized to 10,000 and log1p on derived copy; all raw counts preserved in layers/counts",
        "hvg": "Scanpy seurat flavor, n_top_genes=3000 per dataset, batch_key=source_dataset; union for PCA",
        "pca": "Scanpy PCA, 30 components, zero_center=False, arpack, random_state=20261019",
        "harmony": "scanpy.external.pp.harmony_integrate, key=source_dataset, basis=X_pca, adjusted_basis=X_pca_harmony, default harmonypy parameters",
        "neighbors": "15 neighbors on 30 Harmony components, Euclidean metric",
        "umap": "joint Scanpy UMAP from Harmony neighbors, random_state=20261019",
        "leiden": "Scanpy Leiden resolution=0.4, flavor=igraph, directed=False, n_iterations=2, random_state=20261019",
        "malignancy": "No inferCNV/CopyKAT/TCfinder or new malignancy calls; source frozen positives retained; all else unclassified",
    }
    (OUT / "CONFIG.json").write_text(json.dumps(integration_params, indent=2, ensure_ascii=False), encoding="utf-8")

    # Process one full source object at a time: write an annotated full-feature
    # derivative, then retain only the shared coding feature subset for integration.
    for dataset, path in INPUTS.items():
        log(f"Reading {dataset}: {path}")
        a = ad.read_h5ad(path)
        if a.n_obs != len(a.obs) or not a.obs_names.is_unique:
            raise ValueError(f"Invalid obs index in {dataset}")
        raw_obs_columns = list(a.obs.columns)
        add_standardized_metadata(a, dataset)

        if "counts" not in a.layers:
            # This object has no counts layer; sampled X storage is nonnegative
            # integer-valued and KAP feature annotation confirms raw count data.
            a.layers["counts"] = a.X.copy()
        source_out = src_dir / f"{dataset}_SOURCE_ANNOTATED_FULL.h5ad"
        log(f"Writing source-preserving annotated derivative: {source_out.name}")
        a.write_h5ad(source_out, compression="gzip")

        ids = feature_map[f"{dataset}_feature_id"].astype(str).tolist()
        genes = feature_map["canonical_gene_symbol"].astype(str).tolist()
        missing = sorted(set(ids) - set(a.var_names.astype(str)))
        if missing:
            raise ValueError(f"{dataset}: {len(missing)} mapped feature IDs are absent; first={missing[:5]}")
        common = a[:, ids].copy()
        common.var["source_feature_id"] = ids
        common.var["canonical_gene_symbol"] = genes
        common.var["gene_symbol"] = genes
        common.var_names = pd.Index(genes, name="gene_symbol")
        if dataset == "KAP241022":
            sc.pp.normalize_total(common, target_sum=10000)
            sc.pp.log1p(common)
            common.uns["source_matrix_note"] = "Original CELLxGENE X verified integer-valued, nonnegative raw counts; normalized only in this derived integration copy."
        else:
            common.uns["source_matrix_note"] = "Existing STEP2A-R2 normalize_total(10000)+log1p X reused without re-normalizing."
        # Keep every original source obs field under an unambiguous namespaced key.
        common.obs.rename(columns={c: f"source__{dataset}__{c}" for c in raw_obs_columns}, inplace=True)
        common.obs["source_dataset"] = dataset
        common_path = prep_dir / f"{dataset}_COMMON_PC_LOGNORM.h5ad"
        log(f"Writing shared-gene integration copy: {common_path.name}; shape={common.shape}")
        common.write_h5ad(common_path, compression="gzip")
        prepared_paths[dataset] = common_path
        del common, a
        gc.collect()
        log(f"Finished source {dataset}")

    log("Loading three common-feature derivatives for joint integration")
    prepared = {dataset: ad.read_h5ad(path) for dataset, path in prepared_paths.items()}
    # Ensure feature order and definitions are exactly aligned.
    ref_genes = prepared["GSE189357"].var_names.astype(str).tolist()
    for dataset, obj in prepared.items():
        if obj.var_names.astype(str).tolist() != ref_genes:
            raise ValueError(f"Feature order mismatch in {dataset}")
    with threadpool_limits(limits=4):
        # The shared feature universe is already identical across inputs.
        # Outer join is required here to retain dataset-specific source obs
        # fields (clinical/pathology/annotation); inner join would silently
        # discard fields absent from another cohort.
        integrated = ad.concat(prepared, join="outer", merge="same", uns_merge=None, index_unique=None, pairwise=False)
        del prepared
        gc.collect()
        if not integrated.obs_names.is_unique:
            raise ValueError("Integrated global cell IDs are not unique")
        integrated.var["gene_symbol"] = integrated.var_names.astype(str)
        integrated.var["protein_coding_source"] = "KAP241022 CELLxGENE feature_type=protein_coding"
        integrated.uns["log1p"] = {"base": None}
        integrated.uns["source_gene_feature_map"] = "../tables/COMMON_PROTEIN_CODING_FEATURE_MAP.tsv"
        integrated.uns["integration_config"] = integration_params
        integrated.obs["source_dataset"] = pd.Categorical(integrated.obs["source_dataset"], categories=list(INPUTS))
        integrated.obs["cell_type_level1_unified"] = pd.Categorical(
            integrated.obs["cell_type_level1_unified"],
            categories=["Epithelial", "T", "NK", "Myeloid", "B", "Plasma", "Fibroblast", "Endothelial", "Pericyte/SMC", "Mast", "Other/Unresolved"],
            ordered=True,
        )
        log(f"Joint object shape: {integrated.shape}; X nnz={integrated.X.nnz if sparse.issparse(integrated.X) else 'dense'}")
        log("Selecting batch-aware highly variable genes")
        sc.pp.highly_variable_genes(
            integrated, flavor="seurat", n_top_genes=3000, batch_key="source_dataset", subset=False,
        )
        n_hvg = int(integrated.var["highly_variable"].sum())
        integrated.uns["integration_hvg"] = {"batch_key": "source_dataset", "n_top_genes_per_batch": 3000, "union_hvg_n": n_hvg}
        log(f"Union HVGs={n_hvg}; computing joint PCA")
        sc.tl.pca(integrated, n_comps=30, use_highly_variable=True, svd_solver="arpack", zero_center=False, random_state=20261019)
        log("Running Harmony on joint PCA")
        sce.pp.harmony_integrate(integrated, key="source_dataset", basis="X_pca", adjusted_basis="X_pca_harmony")
        log("Building Harmony graph, joint UMAP and Leiden")
        sc.pp.neighbors(integrated, n_neighbors=15, n_pcs=30, use_rep="X_pca_harmony", metric="euclidean", random_state=20261019)
        sc.tl.umap(integrated, random_state=20261019, min_dist=0.3, spread=1.0)
        sc.tl.leiden(integrated, resolution=0.4, key_added="leiden_full3", flavor="igraph", directed=False, n_iterations=2, random_state=20261019)
        integrated.uns["integration_run"] = {
            "tag": TAG,
            "parameters": integration_params,
            "n_cells": int(integrated.n_obs),
            "n_patients": int(integrated.obs.global_patient_id.nunique()),
            "n_features": int(integrated.n_vars),
            "n_union_hvg": n_hvg,
            "n_leiden_clusters": int(integrated.obs.leiden_full3.nunique()),
        }
    final_obj = out_objects / "LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad"
    log(f"Writing integrated reference: {final_obj}")
    integrated.write_h5ad(final_obj, compression="gzip")
    log("Integration object finished")


if __name__ == "__main__":
    main()

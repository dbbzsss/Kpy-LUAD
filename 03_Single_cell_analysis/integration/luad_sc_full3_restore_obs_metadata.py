from __future__ import annotations

import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

TAG = "20261019T024735Z"
OUT = Path(os.environ["KPY_SC_OUTPUT_ROOT"]).expanduser()
FINAL = OUT / "objects" / "LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad"
PREP = OUT / "objects" / "prepared_common_protein_coding"
DATASETS = ["GSE189357", "GSE171145", "KAP241022"]


def main() -> None:
    a = ad.read_h5ad(FINAL)
    if "X_umap_source_original" not in a.obsm:
        raise ValueError("Source-original UMAP preservation is missing; stop before obs repair")
    audit = []
    for ds in DATASETS:
        p = PREP / f"{ds}_COMMON_PC_LOGNORM.h5ad"
        src = ad.read_h5ad(p, backed="r")
        try:
            cols = [c for c in src.obs.columns if c.startswith(f"source__{ds}__")]
            if not cols:
                raise ValueError(f"No namespaced original source obs fields found for {ds}")
            idx = a.obs_names.get_indexer(src.obs_names.astype(str))
            if (idx < 0).any():
                raise ValueError(f"{ds}: {int((idx < 0).sum())} prepared global cell IDs missing from integrated object")
            for col in cols:
                if col in a.obs:
                    raise ValueError(f"Source field already exists and would be overwritten: {col}")
                s = src.obs[col]
                vals = s.astype(object).to_numpy()
                if isinstance(s.dtype, pd.CategoricalDtype):
                    full = np.empty(a.n_obs, dtype=object)
                    full[:] = None
                    full[idx] = vals
                    a.obs[col] = pd.Categorical(full, categories=s.cat.categories, ordered=s.cat.ordered)
                elif pd.api.types.is_bool_dtype(s.dtype):
                    full = np.empty(a.n_obs, dtype=object)
                    full[:] = pd.NA
                    full[idx] = vals
                    a.obs[col] = pd.array(full, dtype="boolean")
                elif pd.api.types.is_numeric_dtype(s.dtype):
                    full = np.full(a.n_obs, np.nan, dtype=np.float64)
                    full[idx] = pd.to_numeric(s, errors="coerce").to_numpy(dtype=np.float64)
                    a.obs[col] = full
                else:
                    full = np.empty(a.n_obs, dtype=object)
                    full[:] = None
                    full[idx] = vals
                    categories = sorted({str(v) for v in vals if v is not None and not pd.isna(v)})
                    a.obs[col] = pd.Categorical(full, categories=categories)
            audit.append({"source_dataset": ds, "n_cells": int(src.n_obs), "n_original_obs_fields_restored": len(cols),
                          "n_global_cell_ids_matched": int(len(idx)), "status": "PASS"})
        finally:
            src.file.close()
    if not a.obs_names.is_unique:
        raise ValueError("Obs join changed integrated cell identifiers")

    audit = []
    for ds, field, expected in [
        ("GSE189357", "pathology", 115253),
        ("GSE189357", "cnv_score", 25173),
        ("GSE171145", "cnv_score", 6056),
        ("GSE171145", "pathology", 27168),
        ("KAP241022", "luad_histologic_subtype", 117266),
        ("KAP241022", "sex", 117266),
    ]:
        col = f"source__{ds}__{field}"
        if col not in a.obs:
            raise ValueError(f"Restored field not found: {col}")
        source_mask = a.obs.source_dataset.astype(str).eq(ds).to_numpy()
        observed = int(a.obs.loc[source_mask, col].notna().sum())
        audit.append({"source_dataset": ds, "source_field": field, "expected_source_cells": expected,
                      "observed_nonmissing_source_cells": observed, "status": "PASS" if observed == expected else "CHECK"})
    audit_df = pd.DataFrame(audit)
    if not audit_df.status.eq("PASS").all():
        raise ValueError("Source metadata field completeness check failed")

    tmp = FINAL.with_name("LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0_OBS_RESTORED.h5ad")
    if tmp.exists():
        raise FileExistsError(tmp)
    a.write_h5ad(tmp, compression="gzip")
    check = ad.read_h5ad(tmp, backed="r")
    try:
        for field in ["source__GSE189357__pathology", "source__GSE189357__cnv_score",
                      "source__GSE171145__cnv_score", "source__KAP241022__luad_histologic_subtype"]:
            if field not in check.obs:
                raise ValueError(f"Post-write source metadata verification failed: {field}")
        if check.n_obs != a.n_obs or not check.obs_names.is_unique:
            raise ValueError("Post-write object shape or cell ID verification failed")
    finally:
        check.file.close()
    os.replace(tmp, FINAL)
    audit_df.to_csv(OUT / "tables" / "OBS_METADATA_RESTORATION_FIELD_AUDIT.tsv", sep="\t", index=False)
    pd.DataFrame(audit).to_csv(OUT / "tables" / "OBS_METADATA_RESTORATION_AUDIT.tsv", sep="\t", index=False)
    restored_cols = [c for c in a.obs.columns if c.startswith("source__")]
    print(f"RESTORED_SOURCE_OBS_FIELDS={len(restored_cols)}")
    print(f"INTEGRATED_OBS_COLUMNS={len(a.obs.columns)}")
    print(f"INTEGRATED_OBJECT={FINAL}")
    print(audit_df.to_string(index=False))


if __name__ == "__main__":
    main()

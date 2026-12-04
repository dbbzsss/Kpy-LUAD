from __future__ import annotations

import json
import os
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

TAG = "20261019T024735Z"
OUT = Path(os.environ["KPY_SC_OUTPUT_ROOT"]).expanduser()
INPUTS = {
    "GSE189357": Path(os.environ["KPY_SC_GSE189357_H5AD"]).expanduser(),
    "GSE171145": Path(os.environ["KPY_SC_GSE171145_H5AD"]).expanduser(),
    "KAP241022": Path(os.environ["KPY_SC_KAP241022_H5AD"]).expanduser(),
}


def normalize_symbol(x: object) -> str:
    if pd.isna(x):
        return ""
    s = str(x).strip()
    return "" if s.lower() in {"nan", "none", "na", ""} else s


def main() -> None:
    symbols: dict[str, pd.DataFrame] = {}
    stats = []
    patients = []
    samples = []
    conflict_rows = []
    for dataset, path in INPUTS.items():
        aa = ad.read_h5ad(path, backed="r")
        try:
            var = aa.var.copy()
            var["source_feature_id"] = aa.var_names.astype(str)
            if dataset == "KAP241022":
                # CELLxGENE's feature_name is populated across the catalog;
                # gene_symbol is sparse in this object. Use feature_name and
                # explicitly audit agreement wherever gene_symbol is present.
                var["canonical_symbol"] = var["feature_name"].map(normalize_symbol)
                present_both = var.gene_symbol.notna() & var.feature_name.notna()
                mismatch = int((var.loc[present_both, "gene_symbol"].astype(str).str.strip() != var.loc[present_both, "feature_name"].astype(str).str.strip()).sum())
            else:
                var["canonical_symbol"] = var["gene_symbol"].map(normalize_symbol)
                mismatch = None
            valid = var.loc[var.canonical_symbol.ne("")].copy()
            counts = valid.canonical_symbol.value_counts()
            valid["symbol_occurrence"] = valid.canonical_symbol.map(counts)
            valid["unique_symbol_in_source"] = valid.symbol_occurrence.eq(1)
            symbols[dataset] = valid
            stats.append({
                "dataset": dataset,
                "n_features": int(aa.n_vars),
                "n_nonempty_symbols": int(len(valid)),
                "n_unique_symbols": int(valid.canonical_symbol.nunique()),
                "n_symbols_unique_1to1": int(valid.loc[valid.unique_symbol_in_source, "canonical_symbol"].nunique()),
                "n_symbols_duplicated": int((counts > 1).sum()),
                "n_features_in_duplicate_symbols": int(valid.symbol_occurrence.gt(1).sum()),
                "n_features_protein_coding_if_available": int((valid.feature_type == "protein_coding").sum()) if "feature_type" in valid else None,
                "n_protein_coding_symbols_unique_1to1": int(valid.loc[valid.feature_type.eq("protein_coding") & valid.unique_symbol_in_source, "canonical_symbol"].nunique()) if "feature_type" in valid else None,
                "symbol_map_basis": "feature_name (CELLxGENE); gene_symbol agreement audited" if dataset == "KAP241022" else "gene_symbol",
                "n_gene_symbol_feature_name_mismatch_when_both_present": mismatch,
            })
            obs = aa.obs
            if dataset == "KAP241022":
                id_col = "donor_id"
                path_col = "luad_histologic_subtype"
            else:
                id_col = "patient_id"
                path_col = "pathology"
            for patient, block in obs.groupby(id_col, observed=True, dropna=False):
                def vals(col: str) -> str:
                    if col not in block:
                        return "NOT_AVAILABLE"
                    vv = sorted({str(v) for v in block[col].dropna().tolist()})
                    return "|".join(vv) if vv else "NOT_AVAILABLE"
                samples_for_patient = vals("sample_id") if "sample_id" in obs else "NOT_PROVIDED_BY_SOURCE"
                patients.append({
                    "dataset": dataset,
                    "source_patient_or_donor_id": str(patient),
                    "n_cells": int(len(block)),
                    "n_source_samples": int(block.sample_id.nunique(dropna=True)) if "sample_id" in block else None,
                    "source_sample_ids": samples_for_patient,
                    "reported_pathology_or_histology": vals(path_col),
                    "sex": vals("sex") if "sex" in block else vals("sex_ontology_term_id"),
                    "disease": vals("disease") if "disease" in block else "NOT_AVAILABLE",
                    "treatment_status": vals("treatment_status") if "treatment_status" in block else "NOT_AVAILABLE",
                    "development_stage": vals("development_stage") if "development_stage" in block else vals("development_stage_ontology_term_id"),
                    "pathology_values_n": int(block[path_col].nunique(dropna=True)) if path_col in block else 0,
                })
            if "sample_id" in obs:
                for sample, block in obs.groupby("sample_id", observed=True, dropna=False):
                    samples.append({
                        "dataset": dataset,
                        "source_sample_id": str(sample),
                        "source_patient_or_donor_ids": "|".join(sorted(map(str, block[id_col].dropna().unique()))),
                        "n_cells": int(len(block)),
                        "reported_pathology_or_histology": "|".join(sorted(map(str, block[path_col].dropna().unique()))) if path_col in block else "NOT_AVAILABLE",
                    })
            else:
                samples.append({
                    "dataset": dataset,
                    "source_sample_id": "NOT_PROVIDED_BY_SOURCE",
                    "source_patient_or_donor_ids": "|".join(sorted(map(str, obs[id_col].dropna().unique()))),
                    "n_cells": int(aa.n_obs),
                    "reported_pathology_or_histology": "|".join(sorted(map(str, obs[path_col].dropna().unique()))) if path_col in obs else "NOT_AVAILABLE",
                })
            if dataset != "KAP241022" and {"frozen_malignant_positive_only", "final_epithelial_status"}.issubset(obs.columns):
                positive = obs.frozen_malignant_positive_only.astype(str).eq("FROZEN_POSITIVE")
                normal = obs.final_epithelial_status.astype(str).eq("FINAL_NORMAL_EPITHELIAL")
                for ix in np.flatnonzero(positive & normal):
                    r = obs.iloc[ix]
                    conflict_rows.append({
                        "dataset": dataset,
                        "source_cell_id": str(obs.index[ix]),
                        "source_patient_id": str(r.patient_id),
                        "source_sample_id": str(r.sample_id),
                        "frozen_malignancy_label": str(r.frozen_malignant_positive_only),
                        "existing_epithelial_status": str(r.final_epithelial_status),
                        "decision": "UNRESOLVED_CONFLICT_PRESERVED_NO_LABEL_OVERRIDDEN",
                    })
        finally:
            aa.file.close()

    unique_sets = {
        d: set(v.loc[v.unique_symbol_in_source, "canonical_symbol"].astype(str))
        for d, v in symbols.items()
    }
    common = sorted(set.intersection(*unique_sets.values()))
    coding_sets = {
        d: set(v.loc[v.unique_symbol_in_source & (v.feature_type.eq("protein_coding") if "feature_type" in v else True), "canonical_symbol"].astype(str))
        for d, v in symbols.items()
    }
    # The two R2 objects do not encode biotype. Their exact symbols are
    # intersected against the authoritative CELLxGENE protein_coding class.
    common_coding = sorted(set.intersection(*coding_sets.values()))

    def make_rows(symbol_list: list[str]) -> list[dict]:
        rows = []
        for symbol in symbol_list:
            row = {"canonical_gene_symbol": symbol}
            for dataset in INPUTS:
                item = symbols[dataset].loc[symbols[dataset].canonical_symbol.eq(symbol)].iloc[0]
                row[f"{dataset}_feature_id"] = str(item.source_feature_id)
                row[f"{dataset}_feature_type"] = str(item.feature_type) if "feature_type" in item.index else "NOT_PROVIDED"
                row[f"{dataset}_feature_name"] = str(item.feature_name) if "feature_name" in item.index else "NOT_PROVIDED"
            rows.append(row)
        return rows
    out = OUT / "tables"
    out.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(stats).to_csv(out / "GENE_UNIVERSE_AUDIT.tsv", sep="\t", index=False)
    pd.DataFrame(make_rows(common)).to_csv(out / "COMMON_GENE_FEATURE_MAP.tsv", sep="\t", index=False)
    pd.DataFrame(make_rows(common_coding)).to_csv(out / "COMMON_PROTEIN_CODING_FEATURE_MAP.tsv", sep="\t", index=False)
    pd.DataFrame(patients).to_csv(out / "MASTER_PATIENT_CLINICAL_METADATA.tsv", sep="\t", index=False)
    pd.DataFrame(samples).to_csv(out / "MASTER_SAMPLE_METADATA.tsv", sep="\t", index=False)
    pd.DataFrame(conflict_rows).to_csv(out / "MALIGNANCY_CONFLICT_AUDIT.tsv", sep="\t", index=False)
    summary = {
        "n_common_unique_symbols": len(common),
        "n_common_unique_protein_coding_symbols": len(common_coding),
        "common_gene_symbols_first_25": common[:25],
        "n_patients_or_donors": int(pd.DataFrame(patients)[["dataset", "source_patient_or_donor_id"]].drop_duplicates().shape[0]),
        "n_conflicting_cells": len(conflict_rows),
        "dataset_stats": stats,
        "source_rule": "Exact nonempty gene_symbol intersection; retain only symbols represented once per source; no unapproved aggregation or alias inference.",
    }
    (out / "ASSET_AUDIT_SUMMARY.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(summary, ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()

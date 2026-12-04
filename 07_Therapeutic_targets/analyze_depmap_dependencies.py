from pathlib import Path
import csv
import hashlib
import json
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd

ROOT = Path(r"external_data/KPY_FIG6_D1_MULTIAgent_TARGET_DISCOVERY_20261104T154800Z")
AGENT_A = ROOT / "02_AGENT_A_FIG6A"
AGENT_B = ROOT / "03_AGENT_B_FIG6B"
AGENT_C = ROOT / "04_AGENT_C_FIG6C"
DEPMAP = Path(r"external_data/生信原始数据/04_其他组学来源数据/DepMap/DepMap_Public_26Q3")
CRISPR_PATH = DEPMAP / "CRISPRGeneEffect.csv"
MODEL_PATH = DEPMAP / "Model.csv"
ROSTER_PATH = AGENT_C / "LUAD_CELL_LINE_MANIFEST_R1.tsv"
CANDIDATE_PATH = AGENT_B / "FIG6B_A_INTERSECT_KPYSIG_20261105T004413Z.tsv"
A_SELECTED_PATH = AGENT_A / "KpySig_DRUGGABLE_CORRELATION_SELECTED.tsv"
EXPECTED_CRISPR_SHA = "1E0C492944A7297C0EDA179081A1E81A1CFE41A97628FACD7EDDBDDA1A7504EE"
EXPECTED_MODEL_SHA = "65EB1895800E71A963A3AB56E5D08C8D006CB0D9E7AA68F7E34A3810A2A3CBC7"

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()

def main():
    roster = pd.read_csv(ROSTER_PATH, sep="\t", dtype=str)
    candidates = pd.read_csv(CANDIDATE_PATH, sep="\t", dtype={"gene_symbol": str})
    selected = pd.read_csv(A_SELECTED_PATH, sep="\t", dtype={"gene_symbol": str})
    if sha256(CRISPR_PATH) != EXPECTED_CRISPR_SHA or sha256(MODEL_PATH) != EXPECTED_MODEL_SHA:
        raise RuntimeError("DepMap Public 26Q3 source SHA-256 mismatch")
    if len(candidates) != 15 or candidates.gene_symbol.nunique() != len(candidates):
        raise RuntimeError("Expected 15 unique exact B-stage intersection candidates")
    eligible = roster[roster["Eligible_for_Chronos_extraction"].astype(str).str.upper().isin(["TRUE", "1"])].copy()
    if len(eligible) != 53 or eligible.ModelID.nunique() != 53:
        raise RuntimeError("Expected 53 unique eligible exact-LUAD ModelIDs")
    model_full = pd.read_csv(MODEL_PATH, dtype=str, low_memory=False)
    model_by_id = model_full.drop_duplicates("ModelID").set_index("ModelID")
    for col in ["CellLineName", "OncotreeCode", "OncotreeSubtype"]:
        if col not in model_by_id.columns:
            raise RuntimeError(f"Required Model.csv field missing: {col}")
    if not set(eligible.ModelID).issubset(set(model_by_id.index.astype(str))):
        raise RuntimeError("One or more roster ModelIDs do not match the original Model.csv")

    # Match exact HGNC gene symbol token in the official DepMap header, preserve full source column.
    with open(CRISPR_PATH, "r", encoding="utf-8-sig", newline="") as f:
        header = next(csv.reader(f))
    index_by_symbol = {}
    headers_by_symbol = {}
    for pos, raw in enumerate(header):
        if pos == 0:
            continue
        sym = raw.rsplit(" (", 1)[0] if raw.endswith(")") and " (" in raw else raw
        headers_by_symbol.setdefault(sym, []).append((pos, raw))
    gene_map = {}
    mapping_rows = []
    candidate_symbols = candidates["gene_symbol"].tolist()
    for symbol in candidate_symbols:
        hits = headers_by_symbol.get(symbol, [])
        if len(hits) == 1:
            gene_map[symbol] = hits[0]
            status = "EXACT_UNIQUE_SYMBOL_COLUMN"
        elif len(hits) == 0:
            status = "GENE_COLUMN_NOT_FOUND"
        else:
            status = "AMBIGUOUS_DUPLICATE_SYMBOL_COLUMNS"
        mapping_rows.append({"gene_symbol": symbol, "depmap_header_match_count": len(hits), "depmap_headers": ";".join(x[1] for x in hits), "mapping_status": status})

    use_positions = [0] + [pos for pos, _ in gene_map.values()]
    if len(use_positions) != len(set(use_positions)):
        raise RuntimeError("Duplicate DepMap column positions selected")
    effect = pd.read_csv(CRISPR_PATH, usecols=use_positions, low_memory=False)
    effect = effect.rename(columns={effect.columns[0]: "ModelID"})
    if not effect.ModelID.is_unique:
        raise RuntimeError("CRISPR effect ModelID is not unique")
    effect_cols = list(effect.columns[1:])
    header_to_symbol = {raw: symbol for symbol, (_, raw) in gene_map.items()}
    effect = effect.rename(columns={raw: header_to_symbol[raw] for raw in effect_cols})
    effect["ModelID"] = effect["ModelID"].astype(str)

    info_cols = ["CellLineName", "OncotreeCode", "OncotreeSubtype", "OncotreePrimaryDisease", "OncotreeLineage", "PrimaryOrMetastasis"]
    line_info = eligible.merge(model_by_id[info_cols].reset_index(), on="ModelID", how="left", validate="one_to_one", suffixes=("_roster", "_model"))
    line_data = line_info.merge(effect, on="ModelID", how="left", validate="one_to_one")
    if len(line_data) != 53:
        raise RuntimeError(f"Expected all 53 eligible LUAD models after join, observed {len(line_data)}")

    long_rows = []
    summary_rows = []
    for symbol in candidate_symbols:
        status = next(x["mapping_status"] for x in mapping_rows if x["gene_symbol"] == symbol)
        if symbol in line_data.columns:
            vals = pd.to_numeric(line_data[symbol], errors="coerce")
        else:
            vals = pd.Series(np.nan, index=line_data.index)
        for i, line in line_data.iterrows():
            value = float(vals.iloc[i]) if pd.notna(vals.iloc[i]) else np.nan
            long_rows.append({
                "gene_symbol": symbol,
                "ModelID": line["ModelID"],
                "CellLineName": line.get("CellLineName_model", line.get("CellLineName")),
                "OncotreeCode": line.get("OncotreeCode_model", line.get("OncotreeCode")),
                "OncotreeSubtype": line.get("OncotreeSubtype_model", line.get("OncotreeSubtype")),
                "Chronos_score": value,
                "effect_row_present": bool(line_data["ModelID"].isin(effect["ModelID"]).iloc[i]),
                "gene_column_status": status,
                "DepMap_release": "DepMap Public 26Q3",
                "LUAD_classification_basis": "Exact official OncotreeCode=LUAD and subtype=Lung Adenocarcinoma; roster file retained",
            })
        x = vals.dropna().to_numpy(dtype=float)
        summary_rows.append({
            "gene_symbol": symbol,
            "n_exact_LUAD_models": 98,
            "n_LUAD_models_with_Chronos_row": 53,
            "n_LUAD_models_with_gene_score": int(len(x)),
            "median_Chronos": float(np.median(x)) if len(x) else np.nan,
            "Q1_Chronos": float(np.quantile(x, .25)) if len(x) else np.nan,
            "Q3_Chronos": float(np.quantile(x, .75)) if len(x) else np.nan,
            "IQR_Chronos": float(np.quantile(x, .75) - np.quantile(x, .25)) if len(x) else np.nan,
            "mean_Chronos": float(np.mean(x)) if len(x) else np.nan,
            "min_Chronos": float(np.min(x)) if len(x) else np.nan,
            "max_Chronos": float(np.max(x)) if len(x) else np.nan,
            "n_Chronos_lt_minus_0_5": int(np.sum(x < -0.5)),
            "proportion_Chronos_lt_minus_0_5": float(np.mean(x < -0.5)) if len(x) else np.nan,
            "n_Chronos_lt_minus_1": int(np.sum(x < -1.0)),
            "proportion_Chronos_lt_minus_1": float(np.mean(x < -1.0)) if len(x) else np.nan,
            "gene_column_status": status,
            "stronger_dependency_interpretation": "More negative Chronos indicates greater knockout dependency; descriptive, not LUAD-specific causality",
        })
    long = pd.DataFrame(long_rows)
    summary = pd.DataFrame(summary_rows).sort_values(["median_Chronos", "gene_symbol"], na_position="last").reset_index(drop=True)
    rho = selected[["gene_symbol", "spearman_rho", "p_value", "fdr_bh", "druggability_tier"]]
    summary = summary.merge(rho, on="gene_symbol", how="left", validate="one_to_one")
    long.to_csv(AGENT_C / "KpySig_TARGET_DEPMAP_CHRONOS.tsv", sep="\t", index=False, na_rep="NA")
    summary.to_csv(AGENT_C / "KpySig_TARGET_DEPENDENCY_SUMMARY.tsv", sep="\t", index=False, na_rep="NA")
    pd.DataFrame(mapping_rows).to_csv(AGENT_C / "TARGET_DEPMAP_GENE_COLUMN_MAPPING.tsv", sep="\t", index=False)
    # Versioned assay/analysis metadata does not replace original roster outputs.
    meta = {
        "execution_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "release": "DepMap Public 26Q3",
        "source_crispr_bytes": CRISPR_PATH.stat().st_size,
        "source_crispr_sha256": sha256(CRISPR_PATH),
        "source_model_bytes": MODEL_PATH.stat().st_size,
        "source_model_sha256": sha256(MODEL_PATH),
        "B_candidate_count": int(len(candidates)),
        "exact_LUAD_model_count": 98,
        "LUAD_models_with_unique_effect_row": int(len(eligible)),
        "per_gene_scores_expected": 53,
        "gene_column_mapping": mapping_rows,
        "status": "CHRONOS_EXTRACTION_COMPLETE",
    }
    (AGENT_C / "FIGURE6C_RUN_METADATA_R1.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(meta, indent=2, ensure_ascii=False))
    print("DEPENDENCY_SUMMARY")
    print(summary[["gene_symbol", "median_Chronos", "IQR_Chronos", "mean_Chronos", "proportion_Chronos_lt_minus_0_5", "proportion_Chronos_lt_minus_1"]].to_string(index=False))

if __name__ == "__main__":
    main()

from pathlib import Path
import csv
import hashlib
import json
import math
import re
from datetime import datetime, timezone

import numpy as np
import pandas as pd
from openpyxl import load_workbook
from scipy.stats import spearmanr

ROOT = Path(r"external_data/KPY_FIG6_D1_MULTIAgent_TARGET_DISCOVERY_20261104T154800Z")
INP = ROOT / "01_FROZEN_INPUTS"
OUT = ROOT / "02_AGENT_A_FIG6A"
EXPR_PATH = Path(r"external_data/KPYD1ASCII/DSS_SC3B_TCGA_BULK_RNA_ORTHOGONAL_VALIDATION_v1/processed/PATIENT_DETERMINISTIC_LOG2TPM.parquet")
FINAN_PATH = OUT / "FINAN_2017_TABLE_S1.xlsx"
RISK_PATH = INP / "TCGA_KpySig_RISK_504.tsv"
MAP_PATH = INP / "EXPRESSION_SAMPLE_MAPPING.tsv"
EXPECTED_EXPR_SHA = "683C87ADE955A80A2E98597B5393FA4CAE980E63A50199255BA76ABD8C7EA41A"
EXPECTED_FINAN_SHA = "BFFB21DD667A8C1E7C163D030AF04E16FB66ABB01D03729DB9A0114CD2C9A062"
EXPECTED_MODEL_SHA = "1C9E99E2F372D9078B6DD0D2E783B8676CC4EB8F03821B16EAF74B118A43BEB6"
TIERS = {"Tier 1", "Tier 2", "Tier 3A", "Tier 3B"}

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(8 * 1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()

def bh_adjust(pvalues):
    p = np.asarray(pvalues, dtype=float)
    n = len(p)
    order = np.argsort(p)
    ranked = p[order]
    q_ranked = ranked * n / np.arange(1, n + 1)
    q_ranked = np.minimum.accumulate(q_ranked[::-1])[::-1]
    q = np.empty(n, dtype=float)
    q[order] = np.clip(q_ranked, 0, 1)
    return q

def fail(message):
    raise RuntimeError(message)

def main():
    OUT.mkdir(parents=True, exist_ok=True)
    risk = pd.read_csv(RISK_PATH, sep="\t", dtype={"patient_id": str, "sample_id": str})
    mapping = pd.read_csv(MAP_PATH, sep="\t", dtype=str)
    if len(risk) != 504 or risk.patient_id.nunique() != 504 or risk.sample_id.nunique() != 504:
        fail("Frozen risk roster is not 504 unique patient/sample pairs")
    if risk["RSF_risk_score"].isna().any() or not np.isfinite(pd.to_numeric(risk["RSF_risk_score"], errors="coerce")).all():
        fail("Frozen risk score has missing/nonfinite values")
    model_decl = pd.read_csv(INP / "MODEL_FILE_FINGERPRINT.tsv", sep="\t", dtype=str)
    actual_model_sha = sha256(INP / "RSF_218_MODEL.rds")
    if actual_model_sha != EXPECTED_MODEL_SHA:
        fail(f"Frozen RSF object hash mismatch: {actual_model_sha}")
    if EXPECTED_EXPR_SHA != sha256(EXPR_PATH):
        fail("D1 expression source SHA-256 mismatch")
    if EXPECTED_FINAN_SHA != sha256(FINAN_PATH):
        fail("Finan workbook SHA-256 mismatch")
    if not mapping.patient_id.is_unique or not mapping.sample_id.is_unique:
        fail("Sample mapping patient_id or sample_id is not unique")
    map_j = risk.merge(mapping[["patient_id", "sample_id", "sample_barcode", "exact_frozen_sample_match"]], on=["patient_id", "sample_id"], how="left", validate="one_to_one", indicator=True)
    if not (map_j["_merge"] == "both").all() or not map_j["exact_frozen_sample_match"].astype(str).str.upper().isin({"TRUE", "1", "YES"}).all():
        fail("Frozen risk-to-expression sample mapping is not a complete exact match")

    expr = pd.read_parquet(EXPR_PATH)
    expr.index = expr.index.astype(str)
    if expr.index.name != "patient_id" or not expr.index.is_unique:
        fail("D1 expression parquet index contract is not unique patient_id")
    if expr.columns.has_duplicates:
        dup = expr.columns[expr.columns.duplicated()].astype(str).tolist()
        fail(f"Expression matrix has duplicate gene symbol columns: {dup[:10]}")
    absent_patients = sorted(set(risk.patient_id) - set(expr.index))
    if absent_patients:
        fail(f"Frozen risk patients missing from D1 expression: {len(absent_patients)}")
    expr = expr.loc[risk.patient_id.tolist()]
    if expr.shape[0] != 504:
        fail(f"Analysis row count unexpected: {expr.shape[0]}")
    x_risk = pd.to_numeric(risk["RSF_risk_score"], errors="coerce").to_numpy(dtype=float)

    wb = load_workbook(FINAN_PATH, read_only=True, data_only=True)
    ws = wb["Data"]
    it = ws.iter_rows(values_only=True)
    headers = [str(x).strip() if x is not None else "" for x in next(it)]
    records = [dict(zip(headers, row)) for row in it]
    src = pd.DataFrame(records)
    src["druggability_tier"] = src["druggability_tier"].astype("string").str.strip()
    src["hgnc_names"] = src["hgnc_names"].astype("string").str.strip()
    eligible = src[src["druggability_tier"].isin(TIERS)].copy()
    # Use exact HGNC symbols only. Ambiguous/multi-symbol cells are not split or fuzzy-matched.
    symbol_pattern = re.compile(r"^[A-Z0-9][A-Z0-9-]*$")
    eligible["symbol_status"] = np.where(eligible["hgnc_names"].isna() | eligible["hgnc_names"].eq(""), "MISSING_SYMBOL", "EXACT_SYMBOL_CANDIDATE")
    eligible.loc[eligible["hgnc_names"].notna() & ~eligible["hgnc_names"].map(lambda z: bool(symbol_pattern.fullmatch(str(z)))), "symbol_status"] = "AMBIGUOUS_OR_NONSTANDARD_SYMBOL"
    valid = eligible[eligible["symbol_status"] == "EXACT_SYMBOL_CANDIDATE"].copy()
    valid["gene_symbol"] = valid["hgnc_names"].astype(str)
    # Collapse only exact repeated HGNC symbols; retain row/Ensembl/tier provenance.
    tier_rank = {"Tier 1": 1, "Tier 2": 2, "Tier 3A": 3, "Tier 3B": 4}
    valid["_tier_rank"] = valid["druggability_tier"].map(tier_rank)
    unique = valid.sort_values(["_tier_rank", "ensembl_gene_id"], kind="stable").drop_duplicates("gene_symbol", keep="first").copy()
    source_n = valid.groupby("gene_symbol").size().rename("source_row_count")
    unique = unique.merge(source_n, on="gene_symbol", validate="one_to_one")
    available = set(map(str, expr.columns))

    rows = []
    tested_idx = []
    tested_p = []
    for _, r in unique.iterrows():
        sym = str(r["gene_symbol"])
        base = {
            "gene_symbol": sym,
            "ensembl_gene_id": r.get("ensembl_gene_id"),
            "druggability_tier": r.get("druggability_tier"),
            "source_row_count": int(r["source_row_count"]),
            "n_patients": 0,
            "spearman_rho": np.nan,
            "p_value": np.nan,
            "fdr_bh": np.nan,
            "tested": False,
            "selection_pass": False,
            "status": "NOT_MEASURABLE_IN_EXPRESSION",
        }
        if sym not in available:
            rows.append(base)
            continue
        y = pd.to_numeric(expr[sym], errors="coerce").to_numpy(dtype=float)
        valid_pair = np.isfinite(x_risk) & np.isfinite(y)
        base["n_patients"] = int(valid_pair.sum())
        if valid_pair.sum() != 504:
            base["status"] = "MISSING_EXPRESSION_VALUES"
            rows.append(base)
            continue
        if np.unique(y).size < 2:
            base["status"] = "CONSTANT_EXPRESSION_UNTESTABLE"
            rows.append(base)
            continue
        stat = spearmanr(x_risk, y, nan_policy="raise")
        base["spearman_rho"] = float(stat.statistic)
        base["p_value"] = float(stat.pvalue)
        base["tested"] = True
        base["status"] = "TESTED"
        tested_idx.append(len(rows))
        tested_p.append(float(stat.pvalue))
        rows.append(base)
    result = pd.DataFrame(rows)
    if not tested_p:
        fail("No eligible druggable genes were testable")
    result.loc[tested_idx, "fdr_bh"] = bh_adjust(tested_p)
    result["selection_pass"] = result["tested"] & (result["spearman_rho"] > 0.30) & (result["fdr_bh"] < 0.05)
    result["neg_log10_fdr"] = np.where(result["tested"], -np.log10(np.maximum(result["fdr_bh"].astype(float), np.finfo(float).tiny)), np.nan)
    result = result.sort_values(["selection_pass", "fdr_bh", "spearman_rho"], ascending=[False, True, False], na_position="last")
    all_path = OUT / "KpySig_DRUGGABLE_CORRELATION_ALL.tsv"
    sel_path = OUT / "KpySig_DRUGGABLE_CORRELATION_SELECTED.tsv"
    result.to_csv(all_path, sep="\t", index=False, na_rep="NA", quoting=csv.QUOTE_MINIMAL)
    result[result["selection_pass"]].to_csv(sel_path, sep="\t", index=False, na_rep="NA")
    universe_audit = pd.DataFrame({
        "metric": ["Finan source rows tiers 1-3", "Eligible rows with exact symbol", "Unique exact HGNC symbols", "Symbols measurable in complete D1 matrix", "Genes with 504 finite expression values and variable expression (tested)", "Genes not measurable", "Constant/un-testable symbols", "BH family size", "Selected rho>0.30 and FDR<0.05"],
        "value": [len(eligible), len(valid), len(unique), int(unique.gene_symbol.isin(available).sum()), len(tested_p), int((result.status == "NOT_MEASURABLE_IN_EXPRESSION").sum()), int((result.status == "CONSTANT_EXPRESSION_UNTESTABLE").sum()), len(tested_p), int(result.selection_pass.sum())]
    })
    universe_audit.to_csv(OUT / "FIGURE6A_GENE_UNIVERSE_AUDIT.tsv", sep="\t", index=False)
    row_audit = eligible[["ensembl_gene_id", "druggability_tier", "hgnc_names", "symbol_status"]].copy()
    row_audit.to_csv(OUT / "FIGURE6A_FINAN_ELIGIBLE_SOURCE_ROSTER.tsv", sep="\t", index=False, na_rep="NA")
    map_j.to_csv(OUT / "FIGURE6A_RISK_EXPRESSION_SAMPLE_MATCH.tsv", sep="\t", index=False)

    status = {
        "execution_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "risk_patients": 504,
        "risk_unique_samples": 504,
        "risk_score_column": "RSF_risk_score (frozen, continuous)",
        "expression_path": str(EXPR_PATH),
        "expression_sha256": sha256(EXPR_PATH),
        "expression_scale": "D1-provenanced log2(TPM + 1)",
        "expression_rows_analyzed": int(expr.shape[0]),
        "expression_gene_columns": int(expr.shape[1]),
        "risk_expression_patient_match": 504,
        "drug_source": "Finan et al. 2017 official Table S1; Tier 1, Tier 2, Tier 3A, Tier 3B",
        "drug_source_sha256": sha256(FINAN_PATH),
        "eligible_source_rows": int(len(eligible)),
        "unique_exact_symbol_universe": int(len(unique)),
        "measurable_symbols": int(unique.gene_symbol.isin(available).sum()),
        "tested_genes": int(len(tested_p)),
        "bh_family": int(len(tested_p)),
        "selected_genes": int(result.selection_pass.sum()),
        "thresholds": {"rho_strictly_greater_than": 0.30, "fdr_strictly_less_than": 0.05},
        "model_sha256": actual_model_sha,
        "input_frozen_risk_sha256": sha256(RISK_PATH),
        "status": "FIGURE6A_ANALYSIS_COMPLETE",
    }
    (OUT / "FIGURE6A_STATUS_RESUMED.md").write_text(
        "# Figure 6A resumed analysis\n\n"
        f"Execution UTC: {status['execution_utc']}\n\n"
        f"Status: **{status['status']}**\n\n"
        "Frozen continuous RSF risk scores were correlated with exact HGNC-symbol expression in the 504 prespecified TCGA-LUAD patients. Finan et al. 2017 Table S1 Tier 1/2/3A/3B was used because the complete Yang roster was unavailable. Spearman tests were run once per measurable, non-constant unique exact symbol; BH correction was applied over all successful tests. Selection is strictly rho > 0.30 and BH FDR < 0.05.\n\n"
        f"- Exact source rows in tiers 1–3: {len(eligible)}\n- Unique exact symbols: {len(unique)}\n- Measurable symbols: {status['measurable_symbols']}\n- Tested genes / BH family: {len(tested_p)}\n- Selected genes: {status['selected_genes']}\n- Frozen risk patients and samples: 504 / 504\n- Source matrix: `{EXPR_PATH}`\n- Expression scale: log2(TPM + 1)\n\n"
        "See the gene universe audit, full result table, selected list, and exact sample-match audit. No risk model was refit.\n",
        encoding="utf-8")
    (OUT / "FIGURE6A_RUN_METADATA.json").write_text(json.dumps(status, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(status, indent=2, ensure_ascii=False))
    print("TOP_SELECTED")
    print(result[result.selection_pass][["gene_symbol", "druggability_tier", "spearman_rho", "p_value", "fdr_bh"]].head(30).to_string(index=False))

if __name__ == "__main__":
    main()

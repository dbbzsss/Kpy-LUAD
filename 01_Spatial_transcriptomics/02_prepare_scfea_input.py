from __future__ import annotations

import gzip
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.io import mmread
from scipy.sparse import csr_matrix, vstack


ROOT = Path(r"external_data/KPY_FIG1D_SCFEA_PYRUVATE_FLUX_20261022T024231Z")
FIG1A = Path(r"external_data/KPY_FIG1A_SPATIAL_REGION_20261021T114059Z")
FIG1C = Path(r"external_data/KPY_FIG1C_PYRUVATE_METABOLIC_LANDSCAPE_20261022T010045Z")
RAW = Path(r"external_data/生信原始数据/01_转录组/03_空间转录组/M2_ST1A/01_GSE273378/expression/GSM8427440")
REPO = ROOT / "08_software" / "scFEA_official"
INPUT = ROOT / "01_input"
TABLES = ROOT / "05_tables"
NETWORK = ROOT / "02_network"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest().upper()


def load_tsv_gz(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", compression="gzip")


def main() -> None:
    started = time.time()
    INPUT.mkdir(parents=True, exist_ok=True)
    TABLES.mkdir(parents=True, exist_ok=True)
    NETWORK.mkdir(parents=True, exist_ok=True)

    matrix_path = RAW / "GSM8427440_LM_SD_1216_12_matrix.mtx.gz"
    feature_path = RAW / "GSM8427440_LM_SD_1216_12_features.tsv.gz"
    barcode_path = RAW / "GSM8427440_LM_SD_1216_12_barcodes.tsv.gz"
    mat = mmread(matrix_path).tocsr()
    features = pd.read_csv(feature_path, sep="\t", header=None, compression="gzip", dtype=str)
    barcodes = pd.read_csv(barcode_path, sep="\t", header=None, compression="gzip", dtype=str)[0].astype(str)
    feature_map = pd.read_csv(FIG1A / "01_inventory" / "FIG1A_FEATURE_ID_MAPPING_AUDIT.tsv", sep="\t", dtype=str)
    roster = load_tsv_gz(FIG1A / "02_results" / "tables" / "FIG1A_SPOT_REGION_ROSTER.tsv.gz")
    fig1c_roster = load_tsv_gz(FIG1C / "02_tables" / "FIG1C_SPOT_METABOLISM_ROSTER.tsv.gz")
    frozen_input_hashes = pd.read_csv(FIG1C / "02_tables" / "FIG1C_INPUT_SHA256.tsv", sep="\t")
    expected_hashes = {Path(r.file).name: str(r.sha256).upper() for r in frozen_input_hashes.itertuples() if str(r.file).startswith("H:")}
    for p in [matrix_path, feature_path, barcode_path]:
        if sha256(p) != expected_hashes[p.name]:
            raise ValueError(f"Source hash differs from frozen Figure 1C manifest: {p}")

    if mat.shape != (17943, 3604) or len(features) != mat.shape[0] or len(barcodes) != mat.shape[1]:
        raise ValueError(f"Unexpected matrix/features/barcodes dimensions: {mat.shape}, {len(features)}, {len(barcodes)}")
    if not barcodes.is_unique or not feature_map["feature_id"].astype(str).tolist() == features.iloc[:, 0].astype(str).tolist():
        raise ValueError("Frozen feature IDs/order or barcode uniqueness check failed")
    if feature_map["feature_id"].astype(str).tolist() != features.iloc[:, 0].astype(str).tolist():
        raise ValueError("Raw feature IDs/order differ from the frozen Figure 1A mapping")
    raw_spot_umi = np.asarray(mat.sum(axis=0)).reshape(-1).astype(np.int64)
    raw_spot_genes = np.asarray(mat.getnnz(axis=0)).reshape(-1).astype(np.int64)
    raw_feature_umi = np.asarray(mat.sum(axis=1)).reshape(-1).astype(np.int64)
    frozen_feature_umi = pd.to_numeric(feature_map["feature_total_umi"], errors="raise").to_numpy(dtype=np.int64)
    if not np.array_equal(raw_feature_umi, frozen_feature_umi):
        raise ValueError("Raw per-feature UMI sums differ from the frozen feature audit")
    if int(raw_spot_umi.sum()) != 45_634_292:
        raise ValueError(f"Raw UMI total differs from frozen record: {int(raw_spot_umi.sum())}")

    # Identity joins are by barcode only; never by row order.
    roster = roster.rename(columns={"spot_barcode": "barcode", "region": "SpaCET_region", "raw_umi": "frozen_raw_umi", "detected_genes": "frozen_detected_genes"})
    fig1c_roster = fig1c_roster.rename(columns={"raw_umi": "fig1c_raw_umi"})
    if roster["barcode"].duplicated().any() or fig1c_roster["barcode"].duplicated().any():
        raise ValueError("Frozen roster contains duplicate spot barcodes")
    if set(barcodes) != set(roster["barcode"]) or set(barcodes) != set(fig1c_roster["barcode"]):
        raise ValueError("Raw and frozen spot barcode sets differ")
    spot_meta = roster.merge(fig1c_roster[["barcode", "patient_id", "sample_id", "array_row", "array_col", "fig1c_raw_umi"]], on="barcode", how="left", suffixes=("", "_fig1c"), validate="one_to_one")
    spot_meta = spot_meta.set_index("barcode").loc[barcodes].reset_index()
    if not np.array_equal(raw_spot_umi, pd.to_numeric(spot_meta["frozen_raw_umi"]).to_numpy(dtype=np.int64)):
        raise ValueError("Per-spot raw UMI totals differ from frozen Figure 1A roster")
    if not np.array_equal(raw_spot_umi, pd.to_numeric(spot_meta["fig1c_raw_umi"]).to_numpy(dtype=np.int64)):
        raise ValueError("Per-spot raw UMI totals differ from Figure 1C roster")
    if not np.array_equal(raw_spot_genes, pd.to_numeric(spot_meta["frozen_detected_genes"]).to_numpy(dtype=np.int64)):
        raise ValueError("Per-spot detected feature counts differ from frozen Figure 1A roster")
    spot_meta["raw_matrix_total_UMI"] = raw_spot_umi
    spot_meta["n_detected_genes_from_raw_matrix"] = raw_spot_genes

    module_gene = pd.read_csv(REPO / "data" / "module_gene_m168.csv", index_col=0)
    module_info = pd.read_csv(REPO / "data" / "Human_M168_information.symbols.csv")
    module_info["module_id"] = module_info["Module_id"].astype(int).map(lambda x: f"M_{x}")
    module_gene.index = module_gene.index.astype(str)
    if len(module_gene) != 168 or module_gene.index.tolist() != module_info["module_id"].tolist():
        raise ValueError("Official 168 module order differs between module-gene and module-information files")
    module_set = set()
    membership_rows = []
    for module_id, row in module_gene.iterrows():
        for gene in row.dropna().astype(str).tolist():
            if gene in {"", "nan", "None"}:
                continue
            module_set.add(gene)
            membership_rows.append({"module_id": module_id, "module_gene_symbol": gene})
    symbols = feature_map["gene_symbol"].astype(str)
    source_symbol_index: dict[str, list[int]] = {}
    for ix, symbol in enumerate(symbols.tolist()):
        if symbol in module_set:
            source_symbol_index.setdefault(symbol, []).append(ix)
    present_network_genes = sorted(set(source_symbol_index))
    if len(present_network_genes) != 603:
        raise ValueError(f"Expected 603 mapped network gene symbols from preflight, got {len(present_network_genes)}")

    # Deterministic gene-ID collapse: sum counts for all source feature IDs sharing a symbol.
    symbol_rows = []
    symbol_mat_rows = []
    for symbol in present_network_genes:
        idx = source_symbol_index[symbol]
        collapsed = mat[idx, :].sum(axis=0)
        symbol_mat_rows.append(csr_matrix(collapsed))
        symbol_rows.append({
            "gene_symbol": symbol,
            "source_feature_row_count": len(idx),
            "source_feature_ids": ";".join(feature_map.iloc[idx]["feature_id"].astype(str).tolist()),
            "duplicate_symbol_policy": "sum raw counts across source feature IDs sharing the canonical gene_symbol; no random row selection",
            "raw_total_umi": int(raw_feature_umi[idx].sum()),
            "spots_detected": int((np.asarray(collapsed).reshape(-1) > 0).sum()),
        })
    collapsed_counts = vstack(symbol_mat_rows, format="csr")
    scale = 10_000.0 / raw_spot_umi.astype(np.float64)
    normalized = collapsed_counts.multiply(scale).tocsr()
    if normalized.data.size and (np.min(normalized.data) < 0 or not np.isfinite(normalized.data).all()):
        raise ValueError("Normalized scFEA input contains negative or non-finite values")
    max_input = float(normalized.data.max()) if normalized.data.size else 0.0
    if int((normalized.data > 50).sum() > 0) != int(max_input > 50):
        raise ValueError("Internal scFEA log-transform trigger audit is inconsistent")

    expression_path = INPUT / "FIG1D_SCFEA_INPUT_10K.csv"
    dense = normalized.toarray()
    input_df = pd.DataFrame(dense, index=present_network_genes, columns=barcodes)
    input_df.index.name = "gene_symbol"
    input_df.to_csv(expression_path, float_format="%.10g")

    spot_meta["normalization_factor_to_10k"] = scale
    spot_meta["network_gene_raw_UMI"] = np.asarray(collapsed_counts.sum(axis=0)).reshape(-1).astype(np.int64)
    spot_meta["network_gene_normalized_sum"] = np.asarray(normalized.sum(axis=0)).reshape(-1)
    spot_meta["scfea_input_total_expression_after_10k"] = 10_000.0 * spot_meta["network_gene_raw_UMI"] / spot_meta["raw_matrix_total_UMI"]
    spot_meta.to_csv(TABLES / "FIG1D_INPUT_NORMALIZATION_QC.tsv", sep="\t", index=False, float_format="%.10g")

    gene_qc = pd.DataFrame(symbol_rows)
    gene_qc["mean_normalized_expression_across_3604_spots"] = np.asarray(normalized.mean(axis=1)).reshape(-1)
    gene_qc["module_membership_count"] = gene_qc["gene_symbol"].map(pd.Series([r["module_gene_symbol"] for r in membership_rows]).value_counts()).fillna(0).astype(int)
    gene_qc.to_csv(TABLES / "FIG1D_NETWORK_GENE_COLLAPSE_AUDIT.tsv", sep="\t", index=False, float_format="%.10g")

    symbol_qc_lookup = gene_qc.set_index("gene_symbol")
    module_coverage_rows = []
    for row in membership_rows:
        gene = row["module_gene_symbol"]
        if gene in symbol_qc_lookup.index:
            g = symbol_qc_lookup.loc[gene]
            mapped = True
            feature_count = int(g["source_feature_row_count"])
            source_ids = g["source_feature_ids"]
            total = int(g["raw_total_umi"])
            detected_spots = int(g["spots_detected"])
            mean_norm = float(g["mean_normalized_expression_across_3604_spots"])
        else:
            mapped, feature_count, source_ids, total, detected_spots, mean_norm = False, 0, "", 0, 0, 0.0
        module_coverage_rows.append({
            "module_id": row["module_id"], "gene_symbol": gene,
            "mapped_to_source_feature": mapped, "source_feature_row_count": feature_count,
            "source_feature_ids": source_ids, "raw_total_umi": total,
            "spots_detected": detected_spots, "fraction_spots_detected": detected_spots / len(barcodes),
            "mean_normalized_expression": mean_norm,
        })
    module_coverage = pd.DataFrame(module_coverage_rows)
    module_coverage.to_csv(TABLES / "FIG1D_MODULE_GENE_COVERAGE.tsv", sep="\t", index=False, float_format="%.10g")

    module_map = module_info[["module_id", "Module_id", "Compound_IN_name", "Compound_IN_ID", "Compound_OUT_name", "Compound_OUT_ID", "Supermodule_id"]].copy()
    module_map = module_map.rename(columns={"Compound_IN_name": "substrate", "Compound_IN_ID": "substrate_id", "Compound_OUT_name": "product", "Compound_OUT_ID": "product_id"})
    module_map["module_gene_count"] = module_map["module_id"].map(module_coverage.groupby("module_id").size())
    module_map["mapped_gene_count"] = module_map["module_id"].map(module_coverage.groupby("module_id")["mapped_to_source_feature"].sum())
    module_map["gene_coverage_fraction"] = module_map["mapped_gene_count"] / module_map["module_gene_count"]
    module_map.to_csv(TABLES / "FIG1D_MODULE_MAPPING.tsv", sep="\t", index=False, float_format="%.10g")

    network_source_names = ["module_gene_m168.csv", "cmMat_c70_m168.csv", "cName_c70_m168.csv", "Human_M168_information.symbols.csv"]
    (NETWORK / "README.md").write_text(
        "# Frozen official scFEA human network\n\n"
        "These files are exact copies from the pinned official upstream checkout at commit `4c1fb76d52f07bafad84ce7686ad7c3acfcf0126`. "
        "No network content was edited. The working code checkout is under `08_software/scFEA_official`.\n",
        encoding="utf-8",
    )
    import shutil
    for name in network_source_names:
        shutil.copy2(REPO / "data" / name, NETWORK / name)

    input_report = {
        "raw_matrix_shape_features_by_spots": list(mat.shape),
        "spot_count": len(barcodes),
        "source_feature_count": len(features),
        "raw_umi_total": int(raw_spot_umi.sum()),
        "raw_umi_min_median_max": [int(raw_spot_umi.min()), float(np.median(raw_spot_umi)), int(raw_spot_umi.max())],
        "detected_gene_min_median_max": [int(raw_spot_genes.min()), float(np.median(raw_spot_genes)), int(raw_spot_genes.max())],
        "region_counts": spot_meta["SpaCET_region"].value_counts().to_dict(),
        "network_unique_symbols": len(module_set),
        "mapped_network_symbols": len(present_network_genes),
        "official_module_gene_membership_rows": len(module_coverage),
        "input_matrix_shape_gene_by_spot": list(normalized.shape),
        "normalization": "raw counts per spot scaled to 10,000 using all-feature raw total UMI; no pre-log transform",
        "input_min": float(normalized.data.min()) if normalized.data.size else 0.0,
        "input_max": max_input,
        "official_script_internal_log2_trigger_gt_50": bool(max_input > 50),
        "zero_fraction_within_network_matrix": float(1.0 - normalized.nnz / (normalized.shape[0] * normalized.shape[1])),
        "input_csv_bytes": expression_path.stat().st_size,
        "input_csv_sha256": sha256(expression_path),
        "input_hashes": [{"file": p.name, "sha256": sha256(p), "bytes": p.stat().st_size} for p in [matrix_path, feature_path, barcode_path]],
        "elapsed_seconds": round(time.time() - started, 3),
    }
    (ROOT / "00_admin" / "INPUT_PREPARATION_QA.json").write_text(json.dumps(input_report, indent=2), encoding="utf-8")
    print(json.dumps(input_report, indent=2))


if __name__ == "__main__":
    main()

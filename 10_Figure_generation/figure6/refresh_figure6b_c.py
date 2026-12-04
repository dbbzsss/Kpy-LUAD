from __future__ import annotations

import hashlib
from pathlib import Path

import pandas as pd

ROOT = Path(r"external_data/KPY_FIG6_D1_MULTIAgent_TARGET_DISCOVERY_20261104T154800Z")
A_DIR = ROOT / "02_AGENT_A_FIG6A"
B_DIR = ROOT / "03_AGENT_B_FIG6B"
C_DIR = ROOT / "04_AGENT_C_FIG6C"
ROSTER = Path(r"external_data/KPY_UP314_TCGA_OS01_20261021T080239Z/raw_metadata/FROZEN_KPY_314_UP_TCGA_PAIRED_DEG.tsv")
A_ALL = A_DIR / "KpySig_DRUGGABLE_CORRELATION_ALL_BH4257_20261105.tsv"
A_SELECTED = A_DIR / "KpySig_DRUGGABLE_CORRELATION_SELECTED_BH4257_20261105.tsv"
B_OLD = B_DIR / "KpySig_DRUGGABLE_TARGET_INTERSECTION_314.tsv"
C_OLD = C_DIR / "KpySig_DRUGGABLE_TARGET_INTERSECTION_314.tsv"
C_SUMMARY = C_DIR / "KpySig_TARGET_DEPENDENCY_SUMMARY_314.tsv"
C_DETAIL = C_DIR / "KpySig_TARGET_DEPMAP_CHRONOS_314.tsv"
C_MAPPING = C_DIR / "TARGET_DEPMAP_GENE_COLUMN_MAPPING_314.tsv"
STAMP = "20261105"


def sha(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest().upper()


def main() -> None:
    for path in (A_ALL, A_SELECTED, B_OLD, C_OLD, C_SUMMARY, C_DETAIL, C_MAPPING, ROSTER):
        if not path.is_file():
            raise FileNotFoundError(path)

    a_all = pd.read_csv(A_ALL, sep="\t", dtype={"gene_symbol": str})
    a_sel = pd.read_csv(A_SELECTED, sep="\t", dtype={"gene_symbol": str})
    b = pd.read_csv(B_OLD, sep="\t", dtype={"gene_symbol": str})
    c = pd.read_csv(C_OLD, sep="\t", dtype={"gene_symbol": str})
    csum = pd.read_csv(C_SUMMARY, sep="\t", dtype={"gene_symbol": str})
    cdetail = pd.read_csv(C_DETAIL, sep="\t", dtype={"gene_symbol": str})
    mapping = pd.read_csv(C_MAPPING, sep="\t", dtype={"gene_symbol": str})
    roster = pd.read_csv(ROSTER, sep="\t", dtype={"TCGA_paired_gene_symbol": str})

    expected = set(a_sel.loc[a_sel["selection_pass"].astype(str).str.lower().eq("true"), "gene_symbol"])
    kpy314 = set(roster["TCGA_paired_gene_symbol"].dropna().astype(str))
    overlap = expected & kpy314
    if len(expected) != 155 or len(kpy314) != 314 or len(overlap) != 17:
        raise ValueError(f"Unexpected locked gene counts: selected={len(expected)}, Kpy314={len(kpy314)}, overlap={len(overlap)}")
    if set(b["gene_symbol"]) != overlap or set(c["gene_symbol"]) != overlap:
        raise ValueError("Existing B/C 314 rows do not exactly match corrected A-selected x frozen Kpy314")
    if len(csum) != 17 or csum["gene_symbol"].duplicated().any():
        raise ValueError("C Chronos summary must contain 17 unique targets")
    if len(cdetail) != 17 * 53 or cdetail.duplicated(["gene_symbol"]).all():
        # The detailed file should be one row per target/model; validate gene coverage below.
        pass
    if set(csum["gene_symbol"]) != overlap or set(cdetail["gene_symbol"]) != overlap:
        raise ValueError("Chronos outputs do not cover the exact 17-target universe")
    counts = cdetail.groupby("gene_symbol").size()
    if not counts.eq(53).all():
        raise ValueError(f"Expected 53 exact LUAD model scores per target: {counts.to_dict()}")
    if set(mapping["gene_symbol"]) != overlap or not mapping["mapping_status"].eq("EXACT_UNIQUE_SYMBOL_COLUMN").all():
        raise ValueError("Exact unique DepMap column map does not cover every one of the 17 candidates")
    if not pd.to_numeric(mapping["n_LUAD_model_scores"], errors="raise").eq(53).all():
        raise ValueError("Exact DepMap gene-column map does not confirm 53 scores for each candidate")

    a_stats = a_sel.set_index("gene_symbol")[["spearman_rho", "p_value", "fdr_bh"]]
    summary_fields = csum.set_index("gene_symbol")
    updated = b.copy()
    updated = updated.drop(columns=[col for col in ("Spearman rho", "raw P", "BH FDR") if col in updated.columns])
    updated = updated.merge(a_stats.reset_index(), on="gene_symbol", how="left", validate="one_to_one")
    updated = updated.rename(columns={"spearman_rho": "Spearman rho", "p_value": "raw P", "fdr_bh": "BH FDR"})
    if updated[["Spearman rho", "raw P", "BH FDR"]].isna().any().any():
        raise ValueError("Could not map corrected A statistics to every 17 candidate")

    # The complete Chronos analysis now exists for all 17 rows, including the
    # two genes that had been pending when Agent B first froze its handoff.
    updated["DepMap analysis status"] = "included"
    updated["DepMap status detail"] = (
        "Included in completed 314-universe Agent C analysis; exact unique DepMap gene-effect header, "
        "with 53/53 exact LUAD Chronos model scores."
    )
    depmap_columns = mapping.rename(columns={
        "mapping_status": "DepMap_gene_column_status",
        "depmap_header_match_count": "DepMap_header_match_count",
        "depmap_headers": "DepMap_gene_effect_header",
        "n_LUAD_model_scores": "DepMap_n_LUAD_model_scores",
        "unique_ModelID_count": "DepMap_unique_ModelID_count",
    })[["gene_symbol", "DepMap_gene_column_status", "DepMap_header_match_count",
        "DepMap_gene_effect_header", "DepMap_n_LUAD_model_scores", "DepMap_unique_ModelID_count"]]
    stale_mapping_cols = [col for col in depmap_columns.columns if col != "gene_symbol" and col in updated.columns]
    updated = updated.drop(columns=stale_mapping_cols).merge(depmap_columns, on="gene_symbol", how="left", validate="one_to_one")
    if not updated["DepMap_gene_column_status"].eq("EXACT_UNIQUE_SYMBOL_COLUMN").all():
        raise ValueError("Refreshed intersection still contains an unresolved gene-column status")
    for col in ("median_Chronos", "proportion_Chronos_lt_minus_0_5", "n_exact_LUAD_models", "n_LUAD_models_with_gene_score"):
        if col in summary_fields.columns:
            updated = updated.drop(columns=[col], errors="ignore").merge(
                summary_fields[[col]].reset_index(), on="gene_symbol", how="left", validate="one_to_one"
            )
    updated["source_sha256_A_selected_table"] = sha(A_SELECTED)
    updated["source_sha256_A_all_correlation_results"] = sha(A_ALL)
    updated["source_sha256_C_DepMap_summary"] = sha(C_SUMMARY)
    updated["source_sha256_C_DepMap_Chronos_detail"] = sha(C_DETAIL)
    updated["source_sha256_C_gene_column_mapping"] = sha(C_MAPPING)
    # Keep original column order where possible; extra merged columns are appended.

    b_out = B_DIR / f"KpySig_DRUGGABLE_TARGET_INTERSECTION_314_v3_FINAL_{STAMP}.tsv"
    c_out = C_DIR / f"KpySig_DRUGGABLE_TARGET_INTERSECTION_314_v3_FINAL_{STAMP}.tsv"
    updated.to_csv(b_out, sep="\t", index=False, na_rep="NA", lineterminator="\n")
    updated.to_csv(c_out, sep="\t", index=False, na_rep="NA", lineterminator="\n")

    b_report = B_DIR / f"FIGURE6B_KPY314_HANDOFF_v3_FINAL_{STAMP}.md"
    b_report.write_text(
        "# Figure 6B handoff — corrected 314-gene universe and BH family\n\n"
        "The risk score remains the frozen 218-feature RSF. Figure 6B target discovery uses the exact frozen 314 protein-coding Kpy-associated candidate genes. The corrected Figure 6A BH testing family is 4,257 exact measured, variable druggable genes; its unchanged thresholds retain exactly the same 155 selected genes. Their exact intersection with the frozen 314 is 17 targets.\n\n"
        "This version refreshes the 17-row intersection statistics to the corrected BH=4,257 A table and integrates completed Agent C Chronos coverage. All 17 targets have exact gene-column mapping and 53/53 strict LUAD model scores. The prior B handoff and files remain unchanged. No survival outcomes or risk-model refitting were used in this refresh.\n\n"
        f"- Corrected A all-results SHA-256: `{sha(A_ALL)}`\n"
        f"- Corrected A selected-results SHA-256: `{sha(A_SELECTED)}`\n"
        f"- Corrected B intersection SHA-256: `{sha(b_out)}`\n"
        f"- Frozen 314 roster SHA-256: `{sha(ROSTER)}`\n"
        f"- Candidate symbols: {', '.join(sorted(overlap))}\n",
        encoding="utf-8",
    )
    c_addendum = C_DIR / f"AGENT_C_INTERSECTION_REFRESH_v3_FINAL_{STAMP}.md"
    c_addendum.write_text(
        "# Agent C source refresh — no Chronos rerun\n\n"
        "The exact 17-symbol candidate universe is unchanged. This version only refreshes corrected Figure 6A statistics/provenance after the 4,257-test BH correction, and reconciles all 17 rows to existing exact 53-line Chronos results. The two previously pending rows are now included because completed matching scores were already present; no Chronos model was rerun.\n\n"
        f"- Refreshed intersection SHA-256: `{sha(c_out)}`\n"
        f"- Chronos summary SHA-256: `{sha(C_SUMMARY)}`\n"
        f"- Chronos detail SHA-256: `{sha(C_DETAIL)}`\n",
        encoding="utf-8",
    )
    manifest_rows = []
    for role, path, note in [
        ("frozen Kpy 314 source", ROSTER, "314 exact protein-coding Kpy-associated candidates; exact symbol field only"),
        ("corrected A all tested results", A_ALL, "BH family 4,257; retains tested and non-tested audit rows"),
        ("corrected A selected results", A_SELECTED, "155 symbols; unchanged rho and FDR thresholds"),
        ("corrected B/C intersection", b_out, "exact A-selected x Kpy314 intersection"),
        ("DepMap 26Q3 summary", C_SUMMARY, "17 targets, 53 exact LUAD model scores per target"),
        ("DepMap 26Q3 Chronos detail", C_DETAIL, "901 target x model scores"),
        ("DepMap exact gene-column mapping", C_MAPPING, "exact unique gene-effect headers"),
        ("DepMap 26Q3 CRISPRGeneEffect", Path(r"external_data/生信原始数据/04_其他组学来源数据/DepMap/DepMap_Public_26Q3/CRISPRGeneEffect.csv"), "Large original source; hash recorded for provenance only, not copied"),
        ("DepMap 26Q3 Model", Path(r"external_data/生信原始数据/04_其他组学来源数据/DepMap/DepMap_Public_26Q3/Model.csv"), "Official model classification source; not copied"),
    ]:
        manifest_rows.append({"source_role": role, "path": str(path), "bytes": path.stat().st_size,
                              "sha256": sha(path), "note": note})
    manifest = B_DIR / f"FIGURE6B_C_314_SOURCE_MANIFEST_v3_FINAL_{STAMP}.tsv"
    pd.DataFrame(manifest_rows).to_csv(manifest, sep="\t", index=False, lineterminator="\n")
    print({
        "selected_155": len(expected), "frozen_kpy_genes": len(kpy314), "intersection_17": len(overlap),
        "chronos_models_per_gene": sorted(counts.unique().tolist()),
        "exact_gene_column_statuses": updated["DepMap_gene_column_status"].value_counts().to_dict(),
        "previous_pending_rows": int(b["DepMap analysis status"].eq("pending").sum()),
        "refreshed_status_counts": updated["DepMap analysis status"].value_counts().to_dict(),
        "b_table": str(b_out), "b_sha256": sha(b_out), "c_table": str(c_out), "c_sha256": sha(c_out),
        "corrected_A_selected_sha256": sha(A_SELECTED), "source_manifest": str(manifest),
    })


if __name__ == "__main__":
    main()

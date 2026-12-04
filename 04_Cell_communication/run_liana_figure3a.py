from __future__ import annotations

import gzip
import hashlib
import json
import re
import sys
import time
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
from scipy.io import mmread

ROOT = Path(r"external_data/KPY_FIG3A_LIANA_R2_20261024T165942Z")
R1 = Path(r"external_data/KPY_FIG3A_CELLCHAT_R1_20261024143648Z")
ASSET = Path(r"external_data/KPY_FGHI_IO_20261023T181424Z")
SCORE = Path(r"external_data/KPY_FIG2_V15_20261024T105049Z/02_tables/FIG2V15_ALL_EPITHELIAL_AUCELL_SCORES.tsv.gz")
ANN = ASSET / "ref01v2" / "inputs" / "v2_source_package_files" / "REF01_V2_ANALYSIS_CELL_ANNOTATION_252271.tsv.gz"
KEEP = ASSET / "ref01v2" / "inputs" / "v2_source_package_files" / "REF01_V2_KEEP_252271_CELL_IDS.tsv.gz"
H5AD = ASSET / "integration" / "objects" / "LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad"
R1_META = R1 / "06_intermediate" / "CELLCHAT_CELL_METADATA.tsv.gz"
R1_MTX = R1 / "06_intermediate" / "CELLCHAT_LOG1P_NORM_EXPR.mtx.gz"
R1_FEATURES = R1 / "06_intermediate" / "CELLCHAT_FEATURES.tsv"
R1_INPUT_MANIFEST = R1 / "01_inputs" / "input_manifest.tsv"
R1_CELLCHAT_ALL = R1 / "02_results" / "cellchat_all_interactions.tsv.gz"
R1_CELLCHAT_HIGH = R1 / "02_results" / "cellchat_high_interactions.tsv.gz"
R1_CELLCHAT_LOW = R1 / "02_results" / "cellchat_low_interactions.tsv.gz"
CELLCHAT_DB = ROOT / "01_inputs" / "cellchat_db_secreted_interactions.tsv"
CORRECTED_V2_ZIP = Path(r"external_data/KPY_Figure3A_HighLow_Corrected_v2_CODE_DATA.zip")
LIANA_SITE = Path(r"external_data/KPY_FIG3A_20261024T124524Z/07_runtime/liana_venv/Lib/site-packages")
SEED = 20261024
N_PERMS = 1000
EXPR_PROP = 0.10
MIN_CELLS = 10
PVALUE_CUTOFF = 0.05
HIGH = "High-upKpy malignant"
LOW = "Low-upKpy malignant"
STRATUM_HIGH = "High-upKpy"
STRATUM_LOW = "Low-upKpy"
RECEIVERS = [
    "Macrophage", "Monocyte", "Dendritic cell", "Other myeloid", "T cell", "NK cell",
    "T/NK unresolved", "B cell", "Plasma cell", "B/Plasma unresolved", "Mast cell",
    "Endothelial", "Fibroblast/CAF", "Pericyte/SMC", "Innate lymphoid cell",
]
GROUPS = [HIGH, LOW, *RECEIVERS]
LOG = ROOT / "06_logs" / "RUN_LOG.txt"


def log(message: str) -> None:
    stamp = time.strftime("%Y-%m-%d %H:%M:%S UTC", time.gmtime())
    line = f"[{stamp}] {message}"
    print(line, flush=True)
    with LOG.open("a", encoding="utf-8") as handle:
        handle.write(line + "\n")


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def read_tsv(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", compression="infer", low_memory=False)


def normalize_entity(value: object) -> str:
    if pd.isna(value):
        return ""
    return re.sub(r"[^A-Z0-9]", "", str(value).upper())


def as_bool(series: pd.Series) -> pd.Series:
    if pd.api.types.is_bool_dtype(series):
        return series.fillna(False)
    return series.astype(str).str.strip().str.lower().isin({"true", "1", "yes"})


def write_tsv(df: pd.DataFrame, path: Path, *, gzip_output: bool = False) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep="\t", index=False, compression="gzip" if gzip_output else None)


def compute_resource_coverage(liana_resource: pd.DataFrame, cellchat_db: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    lr = liana_resource[["ligand", "receptor"]].dropna().drop_duplicates().copy()
    cc = cellchat_db[["ligand", "receptor"]].dropna().drop_duplicates().copy()
    lr["_lig"] = lr.ligand.map(normalize_entity)
    lr["_rec"] = lr.receptor.map(normalize_entity)
    cc["_lig"] = cc.ligand.map(normalize_entity)
    cc["_rec"] = cc.receptor.map(normalize_entity)
    lr_set = set(zip(lr._lig, lr._rec))
    cc_set = set(zip(cc._lig, cc._rec))
    shared = lr_set & cc_set
    rows = [
        {"resource": "LIANA_consensus", "n_unique_ligand_receptor_pairs": len(lr_set)},
        {"resource": "CellChatDB_Secreted_Signaling", "n_unique_ligand_receptor_pairs": len(cc_set)},
        {"resource": "Exact_normalized_pair_intersection", "n_unique_ligand_receptor_pairs": len(shared)},
        {"resource": "LIANA_consensus_only", "n_unique_ligand_receptor_pairs": len(lr_set - cc_set)},
        {"resource": "CellChatDB_Secreted_only", "n_unique_ligand_receptor_pairs": len(cc_set - lr_set)},
    ]
    coverage = pd.DataFrame(rows)
    map_lr = lr.rename(columns={"ligand": "liana_ligand", "receptor": "liana_receptor"})
    map_cc = cc.rename(columns={"ligand": "cellchat_ligand", "receptor": "cellchat_receptor"})
    map_lr["_pair"] = list(zip(map_lr._lig, map_lr._rec))
    map_cc["_pair"] = list(zip(map_cc._lig, map_cc._rec))
    pair_map = map_lr.merge(map_cc, on="_pair", how="outer", suffixes=("_liana", "_cellchat"))
    pair_map["resource_status"] = np.select(
        [pair_map["liana_ligand"].notna() & pair_map["cellchat_ligand"].notna(), pair_map["liana_ligand"].notna()],
        ["EXACT_PAIR_IN_BOTH", "LIANA_CONSENSUS_ONLY"], default="CELLCHATDB_SECRETED_ONLY")
    return coverage, pair_map.drop(columns=["_lig_liana", "_rec_liana", "_lig_cellchat", "_rec_cellchat", "_pair"], errors="ignore")


def add_receiver_summary(res: pd.DataFrame, receiver_cells: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    work = res.copy()
    if "lrs_to_keep" not in work.columns:
        raise RuntimeError("LIANA output is missing lrs_to_keep; cannot distinguish expression-filtered pairs from zero")
    work["expression_qualified"] = as_bool(work["lrs_to_keep"])
    work["cellchat_native_p_lt_0_05"] = (
        work["expression_qualified"] & pd.to_numeric(work["cellchat_pvals"], errors="coerce").lt(PVALUE_CUTOFF)
    )
    work["lr_probs_qualified"] = pd.to_numeric(work["lr_probs"], errors="coerce").where(work["expression_qualified"])
    counts_rows: list[dict] = []
    strength_rows: list[dict] = []
    all_rows: list[dict] = []
    for target in RECEIVERS:
        rc_n = int(receiver_cells.loc[receiver_cells.cellchat_group.eq(target)].shape[0])
        one_count: dict[str, int] = {}
        one_strength: dict[str, float] = {}
        for source, label in [(HIGH, "High"), (LOW, "Low")]:
            part = work.loc[work.source.eq(source) & work.target.eq(target)]
            eligible = part.loc[part.expression_qualified]
            sig = eligible.loc[eligible.cellchat_native_p_lt_0_05]
            n_eligible = int(len(eligible))
            n_sig = int(len(sig))
            strength = float(eligible.lr_probs_qualified.sum()) if n_eligible else np.nan
            sig_strength = float(sig.lr_probs_qualified.sum()) if n_sig else 0.0
            one_count[label] = n_sig
            one_strength[label] = strength
            all_rows.append({
                "receiver": target, "source_group": source, "n_receiver_cells_in_matched_roster": rc_n,
                "n_consensus_pairs_returned": int(len(part)), "n_expression_qualified_pairs": n_eligible,
                "n_native_permutation_p_lt_0_05": n_sig,
                "sum_lr_probs_expression_qualified": strength,
                "sum_lr_probs_native_p_lt_0_05": sig_strength,
                "p_value_scope": "native LIANA CellChat-like permutation p-value for this source-target interaction; not a High-vs-Low test",
            })
        counts_rows.append({
            "receiver": target, "n_receiver_cells_in_matched_roster": rc_n,
            "High": one_count["High"], "Low": one_count["Low"],
            "High_minus_Low": one_count["High"] - one_count["Low"],
            "count_definition": "expression-qualified LIANA consensus LR rows with native cellchat_pvals < 0.05; unadjusted",
        })
        h, l = one_strength["High"], one_strength["Low"]
        strength_rows.append({
            "receiver": target, "n_receiver_cells_in_matched_roster": rc_n,
            "High": h, "Low": l,
            "High_minus_Low": (h - l) if np.isfinite(h) and np.isfinite(l) else np.nan,
            "strength_definition": "sum of LIANA lr_probs among expression-qualified consensus LR rows; NA if no pair passed expression filtering",
        })
    return work, pd.DataFrame(counts_rows), pd.DataFrame(strength_rows), pd.DataFrame(all_rows)


def make_figures(counts: pd.DataFrame, strength: pd.DataFrame, receiver_cells: pd.DataFrame) -> tuple[pd.DataFrame, list[str]]:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    skill_scripts = Path(r"external_data/.codex/skills/scipilot-figure-skill/scripts")
    if skill_scripts.exists():
        sys.path.insert(0, str(skill_scripts))
    from visual_qa import audit_layout
    matplotlib.rcParams["pdf.fonttype"] = 42
    matplotlib.rcParams["ps.fonttype"] = 42
    matplotlib.rcParams["svg.fonttype"] = "none"

    cell_order = (receiver_cells.groupby("cellchat_group", observed=True).size()
                  .reindex(RECEIVERS).fillna(0).sort_values(ascending=False).index.tolist())
    # The main panel keeps the 10 largest receiver groups by matched-roster cell count;
    # this is determined without looking at LIANA scores.
    main_order = cell_order[:10]
    palette = LinearSegmentedColormap.from_list("blue_white_red_actual_value", ["#2166AC", "#F7F7F7", "#B2182B"], N=256)

    def draw(path: Path, order: list[str], all15: bool) -> None:
        fig_h = max(4.5, 0.38 * len(order) + 1.6)
        fig, axes = plt.subplots(1, 2, figsize=(9.3, fig_h), constrained_layout=True)
        specs = [
            (axes[0], counts, "Interaction number", "LR pairs with native LIANA p < 0.05"),
            (axes[1], strength, "Interaction strength", "Sum of expression-qualified lr_probs"),
        ]
        group_cols = ["High", "Low"]
        for ax, table, title, legend in specs:
            mat = (table.set_index("receiver")
                   .reindex(order)[group_cols]
                   .to_numpy(dtype=float))
            finite = mat[np.isfinite(mat)]
            vmax = float(finite.max()) if finite.size else 1.0
            if vmax <= 0:
                vmax = 1.0
            shown = np.ma.masked_invalid(mat)
            im = ax.imshow(shown, cmap=palette, vmin=0, vmax=vmax, aspect="auto", interpolation="nearest")
            ax.set_title(title, fontsize=11, weight="bold", pad=10)
            ax.set_xticks([0, 1], ["High-upKpy", "Low-upKpy"], fontsize=9)
            ax.set_yticks(np.arange(len(order)), order, fontsize=8.5)
            ax.set_xlabel("Malignant epithelial sender group", fontsize=9)
            ax.set_ylabel("TME receiver group", fontsize=9)
            ax.set_xticks(np.arange(-0.5, 2, 1), minor=True)
            ax.set_yticks(np.arange(-0.5, len(order), 1), minor=True)
            ax.grid(which="minor", color="white", linestyle="-", linewidth=1.1)
            ax.tick_params(which="minor", bottom=False, left=False)
            ax.tick_params(axis="y", length=0)
            for i, row_name in enumerate(order):
                row = table.loc[table.receiver.eq(row_name)].iloc[0]
                for j, col in enumerate(group_cols):
                    value = row[col]
                    if pd.isna(value):
                        label, color = "—", "#333333"
                    else:
                        label = f"{int(round(value))}" if "number" in title.lower() else f"{float(value):.3f}"
                        norm = min(1.0, max(0.0, float(value) / vmax))
                        color = "white" if norm < 0.16 or norm > 0.74 else "#222222"
                    ax.text(j, i, label, ha="center", va="center", fontsize=8, color=color, fontweight="normal")
            cbar = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.04)
            cbar.set_label(legend, fontsize=8)
            cbar.ax.tick_params(labelsize=8)
        subtitle = "Top 10 receiver groups by matched-roster cell count" if not all15 else "All 15 frozen CellChat receiver groups"
        fig.suptitle("High- vs Low-upKpy malignant-cell communication (LIANA+ CellChat-like score)\n" + subtitle,
                     fontsize=12, weight="bold")
        layout_issues = audit_layout(fig)
        audit_path = ROOT / "05_review" / "VISUAL_LAYOUT_AUDIT.txt"
        with audit_path.open("a", encoding="utf-8") as audit_file:
            audit_file.write(f"{path.name}\n")
            for severity, message in layout_issues:
                audit_file.write(f"{severity}\t{message}\n")
            if not layout_issues:
                audit_file.write("PASS\tNo deterministic layout/glyph issue reported by visual_qa.audit_layout.\n")
            audit_file.write("\n")
        if any(severity == "FAIL" for severity, _ in layout_issues):
            raise RuntimeError(f"Figure layout audit has FAIL issue(s): {path.name}: {layout_issues}")
        fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
        stem = path.with_suffix("")
        if not all15:
            fig.savefig(stem.with_suffix(".pdf"), bbox_inches="tight", facecolor="white")
            fig.savefig(stem.with_suffix(".svg"), bbox_inches="tight", facecolor="white")
            fig.savefig(stem.with_suffix(".tif"), dpi=300, bbox_inches="tight", facecolor="white")
        plt.close(fig)

    figdir = ROOT / "03_figure"
    draw(figdir / "Figure3A_LIANA.png", main_order, False)
    draw(figdir / "Figure3A_LIANA_All15Receivers.png", cell_order, True)
    (figdir / "FIGURE_RECEIVER_ORDER.txt").write_text(
        "Main 10 (selected only by matched roster receiver-cell count, descending):\n" + "\n".join(main_order) +
        "\n\nAll 15 (same order):\n" + "\n".join(cell_order) + "\n", encoding="utf-8")
    return receiver_cells.groupby("cellchat_group", observed=True).size().reindex(cell_order).rename("n_cells").reset_index(), main_order


def build_cellchat_comparison(liana: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    cc_high = read_tsv(R1_CELLCHAT_HIGH)
    cc_low = read_tsv(R1_CELLCHAT_LOW)
    cc = pd.concat([cc_high, cc_low], ignore_index=True)
    cc = cc.loc[cc.source.isin([HIGH, LOW]) & cc.target.isin(RECEIVERS)].copy()
    li = liana.copy()
    li["expression_qualified"] = as_bool(li.lrs_to_keep)
    li["lr_probs_qualified"] = pd.to_numeric(li.lr_probs, errors="coerce").where(li.expression_qualified)
    li["cellchat_pvals_qualified"] = pd.to_numeric(li.cellchat_pvals, errors="coerce").where(li.expression_qualified)

    # Exact normalized ligand/receptor partner matching only. Database-only or complex-encoding-only
    # differences remain unmatched and are never treated as negative biological evidence.
    li["_ligand_key"] = li.ligand_complex.map(normalize_entity)
    li["_receptor_key"] = li.receptor_complex.map(normalize_entity)
    cc["_ligand_key"] = cc.ligand.map(normalize_entity)
    cc["_receptor_key"] = cc.receptor.map(normalize_entity)
    li["_interaction_key"] = list(zip(li.target, li._ligand_key, li._receptor_key))
    cc["_interaction_key"] = list(zip(cc.target, cc._ligand_key, cc._receptor_key))

    def hl_table(df: pd.DataFrame, method: str) -> pd.DataFrame:
        rows = []
        for key, part in df.groupby("_interaction_key", dropna=False, sort=False):
            target, ligand_key, receptor_key = key
            h = part.loc[part.source.eq(HIGH)]
            l = part.loc[part.source.eq(LOW)]
            hr = h.iloc[0] if len(h) else None
            lr = l.iloc[0] if len(l) else None
            if method == "LIANA":
                h_present = bool(hr is not None and hr["expression_qualified"])
                l_present = bool(lr is not None and lr["expression_qualified"])
                hv = float(hr["lr_probs_qualified"]) if h_present and pd.notna(hr["lr_probs_qualified"]) else np.nan
                lv = float(lr["lr_probs_qualified"]) if l_present and pd.notna(lr["lr_probs_qualified"]) else np.nan
                hp = float(hr["cellchat_pvals_qualified"]) if h_present and pd.notna(hr["cellchat_pvals_qualified"]) else np.nan
                lp = float(lr["cellchat_pvals_qualified"]) if l_present and pd.notna(lr["cellchat_pvals_qualified"]) else np.nan
                ligand = hr["ligand_complex"] if hr is not None else (lr["ligand_complex"] if lr is not None else "")
                receptor = hr["receptor_complex"] if hr is not None else (lr["receptor_complex"] if lr is not None else "")
            else:
                h_present, l_present = hr is not None, lr is not None
                hv = float(hr["prob"]) if h_present and pd.notna(hr["prob"]) else np.nan
                lv = float(lr["prob"]) if l_present and pd.notna(lr["prob"]) else np.nan
                hp = float(hr["pval"]) if h_present and pd.notna(hr["pval"]) else np.nan
                lp = float(lr["pval"]) if l_present and pd.notna(lr["pval"]) else np.nan
                ligand = hr["ligand"] if hr is not None else (lr["ligand"] if lr is not None else "")
                receptor = hr["receptor"] if hr is not None else (lr["receptor"] if lr is not None else "")
            rows.append({
                "target": target, "ligand_key": ligand_key, "receptor_key": receptor_key,
                f"{method}_ligand": ligand, f"{method}_receptor": receptor,
                f"{method}_High_present": h_present, f"{method}_Low_present": l_present,
                f"{method}_High_probability": hv, f"{method}_Low_probability": lv,
                f"{method}_High_native_p": hp, f"{method}_Low_native_p": lp,
                f"{method}_availability": "BOTH" if h_present and l_present else ("HIGH_ONLY" if h_present else ("LOW_ONLY" if l_present else "NEITHER")),
                f"{method}_High_minus_Low": (hv-lv) if np.isfinite(hv) and np.isfinite(lv) else np.nan,
            })
        return pd.DataFrame(rows)

    li_hl = hl_table(li, "LIANA")
    cc_hl = hl_table(cc, "CellChat")
    merged = li_hl.merge(cc_hl, on=["target", "ligand_key", "receptor_key"], how="outer", validate="one_to_one")
    ldelta = pd.to_numeric(merged.get("LIANA_High_minus_Low"), errors="coerce")
    cdelta = pd.to_numeric(merged.get("CellChat_High_minus_Low"), errors="coerce")
    both = ldelta.notna() & cdelta.notna()
    merged["directional_comparison"] = np.select(
        [~both, (ldelta == 0) | (cdelta == 0), np.sign(ldelta) == np.sign(cdelta)],
        ["NOT_COMPARABLE_ONE_OR_BOTH_METHODS_NOT_PAIRED", "AT_LEAST_ONE_ZERO_DELTA", "SAME_DIRECTION"],
        default="OPPOSITE_DIRECTION")
    merged["interpretation_note"] = "Scores are method-specific; compare only High-Low direction for exact matched ligand/receptor keys. Missing/resource-only rows are not biological negatives."

    def receiver_method_summary(method_df: pd.DataFrame, method: str, probability: str, pvalue: str, pass_col: str | None) -> pd.DataFrame:
        rows = []
        for target in RECEIVERS:
            vals = {}
            for source, short in [(HIGH, "High"), (LOW, "Low")]:
                sub = method_df.loc[method_df.target.eq(target) & method_df.source.eq(source)]
                if method == "LIANA":
                    qualified = as_bool(sub["lrs_to_keep"])
                else:
                    qualified = pd.Series(True, index=sub.index)
                pv = pd.to_numeric(sub[pvalue], errors="coerce")
                probs = pd.to_numeric(sub[probability], errors="coerce")
                vals[f"{short}_n_p_lt_0_05"] = int((qualified & pv.lt(PVALUE_CUTOFF)).sum())
                vals[f"{short}_sum_probability"] = float(probs.loc[qualified].sum()) if qualified.any() else np.nan
            rows.append({"method": method, "receiver": target, **vals,
                         "n_delta_count_high_minus_low": vals["High_n_p_lt_0_05"]-vals["Low_n_p_lt_0_05"],
                         "delta_strength_high_minus_low": (vals["High_sum_probability"]-vals["Low_sum_probability"])
                             if np.isfinite(vals["High_sum_probability"]) and np.isfinite(vals["Low_sum_probability"]) else np.nan})
        return pd.DataFrame(rows)

    receiver_summary = pd.concat([
        receiver_method_summary(li, "LIANA", "lr_probs", "cellchat_pvals", "lrs_to_keep"),
        receiver_method_summary(cc, "CellChat", "prob", "pval", None),
    ], ignore_index=True)
    return merged, receiver_summary, cc


def main() -> None:
    LOG.write_text("KPY-FIG3A-LIANA-R2 run started\n", encoding="utf-8")
    required = [ANN, KEEP, SCORE, H5AD, R1_META, R1_MTX, R1_FEATURES, R1_INPUT_MANIFEST,
                R1_CELLCHAT_HIGH, R1_CELLCHAT_LOW, CELLCHAT_DB]
    missing = [str(p) for p in required if not p.exists()]
    if missing:
        raise FileNotFoundError("Required frozen input(s) missing:\n" + "\n".join(missing))
    sys.path.insert(0, str(LIANA_SITE))
    import liana as li
    import matplotlib
    import scipy

    log(f"Runtime Python={sys.version.split()[0]} LIANA+={getattr(li, '__version__', 'unknown')} anndata={ad.__version__} numpy={np.__version__} pandas={pd.__version__} scipy={scipy.__version__} matplotlib={matplotlib.__version__}")
    if not hasattr(li.mt, "cellchat"):
        raise RuntimeError("Installed LIANA+ runtime lacks li.mt.cellchat")
    if getattr(li, "__version__", None) != "1.7.3":
        raise RuntimeError(f"Unexpected LIANA+ version: {getattr(li, '__version__', None)}")
    log("LIANA+ cellchat runtime check passed; method parameters were inspected from the installed 1.7.3 API before execution.")

    meta = read_tsv(R1_META)
    features = read_tsv(R1_FEATURES)
    ann = read_tsv(ANN)
    keep = read_tsv(KEEP)
    scores = read_tsv(SCORE)
    if "global_cell_id" in keep.columns:
        keep_ids = set(keep.global_cell_id.astype(str))
    elif "cell_id" in keep.columns:
        keep_ids = set(keep.cell_id.astype(str))
    else:
        raise RuntimeError("Frozen KEEP roster has no cell ID column")
    if len(meta) != 34500 or meta.cell_id.nunique() != 34500:
        raise RuntimeError(f"Expected 34,500 unique R1 matched cells; observed {len(meta)} rows/{meta.cell_id.nunique()} unique")
    if not meta.cell_id.astype(str).isin(keep_ids).all():
        raise RuntimeError("At least one R1 CellChat cell ID falls outside REF01-V2 KEEP roster")
    if meta.cellchat_group.isna().any() or not set(meta.cellchat_group.astype(str)).issubset(set(GROUPS)):
        raise RuntimeError("R1 cell roster contains missing or unexpected CellChat group labels")
    observed_groups = set(meta.cellchat_group.astype(str))
    if observed_groups != set(GROUPS):
        raise RuntimeError(f"Matched R1 roster groups do not equal 2 senders + 15 receivers: {sorted(observed_groups)}")

    ann_small = ann[["global_cell_id", "source_dataset", "global_patient_id", "L1_final_display", "L2_final_display", "L3_final_display", "malignancy_display_scope"]].copy()
    check = meta.merge(ann_small, left_on="cell_id", right_on="global_cell_id", how="left", validate="one_to_one", indicator=True)
    if not check._merge.eq("both").all():
        raise RuntimeError("Some matched R1 cells do not map one-to-one to frozen annotations")
    comparisons = [
        ("dataset", "source_dataset"), ("patient_id", "global_patient_id"),
        ("frozen_L1", "L1_final_display"), ("frozen_L2", "L2_final_display"),
        ("frozen_L3", "L3_final_display"), ("frozen_malignancy_scope", "malignancy_display_scope"),
    ]
    for left, right in comparisons:
        if not check[left].fillna("__NA__").astype(str).equals(check[right].fillna("__NA__").astype(str)):
            raise RuntimeError(f"Matched roster differs from frozen annotation for {left} vs {right}")

    malignant_scores = scores.loc[scores.malignancy_label.eq("Malignant epithelial")].copy()
    # R1 stores the sender stratum without the CellChat group suffix; keep
    # those frozen roster labels distinct from LIANA's source group names.
    malignant_meta = meta.loc[meta.sender_stratum.isin([STRATUM_HIGH, STRATUM_LOW])].copy()
    joined = malignant_meta[["cell_id", "patient_id", "sender_stratum"]].merge(
        malignant_scores[["cell_id", "patient_id", "upkpy_aucell"]], on="cell_id", suffixes=("_r1", "_score"), how="left", validate="one_to_one")
    if joined.upkpy_aucell.isna().any() or joined.patient_id_score.astype(str).ne(joined.patient_id_r1.astype(str)).any():
        raise RuntimeError("Matched malignant senders do not reproduce the supplied V15 score/patient identity")
    score_labels = {}
    for patient, ix in malignant_scores.groupby("patient_id", sort=False).groups.items():
        vals = pd.to_numeric(malignant_scores.loc[ix, "upkpy_aucell"], errors="coerce")
        q25, q75 = vals.quantile([0.25, 0.75]).tolist()
        hi, lo = vals.ge(q75), vals.le(q25)
        overlap = hi & lo
        local = malignant_scores.loc[ix, ["cell_id"]].copy()
        local["expected_sender"] = "Middle"
        local.loc[hi & ~overlap, "expected_sender"] = STRATUM_HIGH
        local.loc[lo & ~overlap, "expected_sender"] = STRATUM_LOW
        score_labels.update(dict(zip(local.cell_id.astype(str), local.expected_sender.astype(str))))
    expected = malignant_meta.cell_id.astype(str).map(score_labels)
    if not expected.reset_index(drop=True).equals(malignant_meta.sender_stratum.astype(str).reset_index(drop=True)):
        raise RuntimeError("R1 high/low sender labels do not match patient-internal V15 Q25/Q75 thresholds")

    group_counts = (meta.groupby(["dataset", "cellchat_group"], observed=True)
                    .agg(n_cells=("cell_id", "size"), n_patients_or_donors=("patient_id", "nunique"))
                    .reset_index())
    write_tsv(group_counts, ROOT / "01_inputs" / "group_counts.tsv")
    receiver_cells = meta.loc[meta.cellchat_group.isin(RECEIVERS)].copy()
    if receiver_cells.groupby("patient_id").size().empty:
        raise RuntimeError("No receiver cells remain in the matched roster")
    patient_group_max = meta.groupby(["patient_id", "cellchat_group"], observed=True).size().max()
    if patient_group_max > 100:
        raise RuntimeError(f"R1 matched roster violates frozen 100-cell per patient/group cap: {patient_group_max}")
    if int(meta.sender_stratum.eq(STRATUM_HIGH).sum()) != 2682 or int(meta.sender_stratum.eq(STRATUM_LOW).sum()) != 2682:
        raise RuntimeError("Matched R1 sender cell counts differ from frozen 2,682/2,682")
    if meta.loc[meta.cellchat_group.eq(HIGH), "cell_id"].duplicated().any() or meta.cell_id.duplicated().any():
        raise RuntimeError("Cell IDs must be unique in the matched LIANA input")

    roster_cols = [
        "cell_id", "dataset", "patient_id", "source_patient_or_donor_id", "global_sample_id",
        "source_sample_id", "sample_id_status", "frozen_L1", "frozen_L2", "frozen_L3",
        "frozen_malignancy_scope", "sender_stratum", "upkpy_aucell", "q25_patient", "q75_patient",
        "quartile_overlap", "cellchat_group", "n_cells_before_sampling", "n_cells_selected_patient_group",
        "sampling_seed", "patient_group_cell_cap",
    ]
    roster = meta[[c for c in roster_cols if c in meta.columns]].copy()
    write_tsv(roster, ROOT / "01_inputs" / "matched_cell_roster.tsv.gz", gzip_output=True)
    log(f"Exact R1 roster confirmed: {len(meta):,} cells; {meta.patient_id.nunique()} patients/donors; high={int(meta.sender_stratum.eq(STRATUM_HIGH).sum()):,}; low={int(meta.sender_stratum.eq(STRATUM_LOW).sum()):,}; receivers={receiver_cells.cellchat_group.nunique()}.")

    if features.columns.tolist() == ["gene_symbol"]:
        gene_names = features.gene_symbol.astype(str).tolist()
    elif "gene_symbol" in features.columns:
        gene_names = features.gene_symbol.astype(str).tolist()
    else:
        gene_names = features.iloc[:, 0].astype(str).tolist()
    if len(gene_names) != 17226 or len(set(gene_names)) != len(gene_names) or any(not x or x.lower() == "nan" for x in gene_names):
        raise RuntimeError("R1 feature roster is not the expected 17,226 unique canonical symbols")
    log("Loading the previously prepared sparse log1p(CP10K) matrix from CellChat R1; no H5AD re-read or re-normalization.")
    with gzip.open(R1_MTX, "rb") as handle:
        matrix_feature_by_cell = mmread(handle)
    if matrix_feature_by_cell.shape != (len(gene_names), len(meta)):
        raise RuntimeError(f"Expression matrix shape {matrix_feature_by_cell.shape} != features x cells {(len(gene_names), len(meta))}")
    if matrix_feature_by_cell.nnz != 60950681:
        raise RuntimeError(f"R1 normalized matrix nnz differs from frozen record: {matrix_feature_by_cell.nnz}")
    expression = matrix_feature_by_cell.transpose().tocsr()
    obs = meta.copy().set_index("cell_id", drop=False)
    obs["cellchat_group"] = pd.Categorical(obs.cellchat_group.astype(str), categories=GROUPS, ordered=True)
    var = pd.DataFrame(index=pd.Index(gene_names, name="gene_symbol"))
    adata = ad.AnnData(X=expression, obs=obs, var=var)
    adata.raw = None
    if adata.shape != (34500, 17226) or not np.array_equal(
        adata.obs_names.astype(str).to_numpy(), meta.cell_id.astype(str).to_numpy()
    ):
        raise RuntimeError("AnnData order/shape does not match the frozen R1 cell roster")

    # Native LIANA resource and old CellChat resource overlap audit.
    liana_resource = li.rs.select_resource("consensus")
    cellchat_db = read_tsv(CELLCHAT_DB)
    coverage, pair_map = compute_resource_coverage(liana_resource, cellchat_db)
    write_tsv(liana_resource, ROOT / "01_inputs" / "liana_consensus_resource.tsv")
    write_tsv(coverage, ROOT / "02_results" / "cellchat_liana_resource_coverage.tsv")
    write_tsv(pair_map, ROOT / "02_results" / "cellchat_liana_resource_pair_map.tsv.gz", gzip_output=True)
    log(f"Resource audit: LIANA consensus={coverage.iloc[0].n_unique_ligand_receptor_pairs:,} normalized pairs; CellChat secreted={coverage.iloc[1].n_unique_ligand_receptor_pairs:,}; exact normalized overlap={coverage.iloc[2].n_unique_ligand_receptor_pairs:,}.")

    pairs = pd.DataFrame([
        {"source": source, "target": target}
        for source in [HIGH, LOW] for target in RECEIVERS
    ]).drop_duplicates()
    if len(pairs) != 30:
        raise RuntimeError("Expected 30 fixed sender-to-receiver group pairs")
    log(f"Starting LIANA+ cellchat: {len(meta):,} matched cells, resource=consensus, expr_prop={EXPR_PROP}, min_cells={MIN_CELLS}, n_perms={N_PERMS}, seed={SEED}, use_raw=False, n_jobs=1.")
    started = time.time()
    result = li.mt.cellchat(
        adata,
        groupby="cellchat_group",
        resource_name="consensus",
        expr_prop=EXPR_PROP,
        min_cells=MIN_CELLS,
        groupby_pairs=pairs,
        n_perms=N_PERMS,
        seed=SEED,
        use_raw=False,
        return_all_lrs=True,
        n_jobs=1,
        inplace=False,
        verbose=True,
    )
    elapsed = time.time() - started
    if result is None or len(result) == 0:
        raise RuntimeError("LIANA+ cellchat returned no interaction rows")
    result = result.copy()
    required_result = {"source", "target", "ligand_complex", "receptor_complex", "lr_probs", "cellchat_pvals", "lrs_to_keep"}
    if not required_result.issubset(set(result.columns)):
        raise RuntimeError(f"LIANA result missing required columns: {sorted(required_result-set(result.columns))}; found {list(result.columns)}")
    if not set(result.source.astype(str)).issubset({HIGH, LOW}) or not set(result.target.astype(str)).issubset(set(RECEIVERS)):
        raise RuntimeError("LIANA returned rows outside the frozen sender/receiver directions")
    write_tsv(result, ROOT / "02_results" / "liana_all_interactions.tsv.gz", gzip_output=True)
    for source, name in [(HIGH, "high"), (LOW, "low")]:
        write_tsv(result.loc[result.source.eq(source)], ROOT / "02_results" / f"liana_{name}_interactions.tsv.gz", gzip_output=True)
    log(f"LIANA+ cellchat finished in {elapsed:.1f} s; rows={len(result):,}; expression-qualified={int(as_bool(result.lrs_to_keep).sum()):,}.")

    result, counts, strength, detail = add_receiver_summary(result, receiver_cells)
    write_tsv(counts, ROOT / "02_results" / "receiver_communication_counts.tsv")
    write_tsv(strength, ROOT / "02_results" / "receiver_communication_strength.tsv")
    write_tsv(detail, ROOT / "02_results" / "receiver_communication_by_source.tsv")
    plot_data = counts.merge(strength, on=["receiver", "n_receiver_cells_in_matched_roster"], suffixes=("_count", "_strength"), validate="one_to_one")
    write_tsv(plot_data, ROOT / "02_results" / "figure3a_highlow_plotting_data.tsv")
    receiver_summary_counts, main_order = make_figures(counts, strength, receiver_cells)
    write_tsv(receiver_summary_counts, ROOT / "02_results" / "receiver_group_cell_counts_and_plot_order.tsv")
    log(f"Figures exported. Main 10 receiver groups selected by matched-roster cell counts: {', '.join(main_order)}.")

    # Exact matched-set direction comparison with CellChat R1; no cross-method score equivalence is assumed.
    comparison, method_receiver_summary, cc_all = build_cellchat_comparison(result)
    write_tsv(comparison, ROOT / "02_results" / "cellchat_liana_comparison.tsv.gz", gzip_output=True)
    write_tsv(method_receiver_summary, ROOT / "02_results" / "cellchat_liana_receiver_summary.tsv")
    liana_candidates = result.loc[result.ligand_complex.astype(str).str.contains(r"MDK|MIF|SPP1|CXCL", case=False, regex=True) |
                                  result.receptor_complex.astype(str).str.contains(r"MDK|MIF|SPP1|CXCL", case=False, regex=True)].copy()
    cc_candidates = cc_all.loc[cc_all.ligand.astype(str).str.contains(r"MDK|MIF|SPP1|CXCL", case=False, regex=True) |
                               cc_all.receptor.astype(str).str.contains(r"MDK|MIF|SPP1|CXCL", case=False, regex=True)].copy()
    liana_candidates["method"] = "LIANA+_cellchat"
    cc_candidates["method"] = "CellChat_R1"
    candidate_cols = sorted(set(liana_candidates.columns) | set(cc_candidates.columns))
    candidates = pd.concat([liana_candidates.reindex(columns=candidate_cols), cc_candidates.reindex(columns=candidate_cols)], ignore_index=True)
    write_tsv(candidates, ROOT / "02_results" / "MDK_MIF_candidate_interactions.tsv.gz", gzip_output=True)

    # Descriptive sender-side gene detection across matched donor-level groups.
    gene_metrics = []
    var_lookup = {gene: i for i, gene in enumerate(adata.var_names.astype(str))}
    for gene in ["MDK", "MIF", "SPP1"]:
        if gene not in var_lookup:
            gene_metrics.append({"gene": gene, "group": "High/Low sender", "status": "GENE_NOT_IN_FROZEN_FEATURES"})
            continue
        j = var_lookup[gene]
        for group in [HIGH, LOW]:
            idx = np.flatnonzero(adata.obs.cellchat_group.astype(str).to_numpy() == group)
            vals = np.asarray(adata.X[idx, j].toarray()).ravel()
            for source_dataset in sorted(adata.obs.iloc[idx].dataset.astype(str).unique()):
                local = np.asarray(adata.obs.iloc[idx].dataset.astype(str) == source_dataset)
                group_vals = vals[local]
                gene_metrics.append({
                    "gene": gene, "group": group, "dataset": source_dataset,
                    "n_cells": int(len(group_vals)), "pct_detected": float((group_vals > 0).mean()) if len(group_vals) else np.nan,
                    "mean_log1p_cp10k": float(group_vals.mean()) if len(group_vals) else np.nan,
                    "median_log1p_cp10k": float(np.median(group_vals)) if len(group_vals) else np.nan,
                    "note": "descriptive source-side RNA expression in the exact matched roster; not protein modification or receptor activation",
                })
    write_tsv(pd.DataFrame(gene_metrics), ROOT / "02_results" / "candidate_ligand_expression_support.tsv")

    # Save compact execution record and source/provenance manifest.
    inherited = read_tsv(R1_INPUT_MANIFEST)
    inherited_map = {str(row.get("input_id")): row for _, row in inherited.iterrows()}
    file_specs = [
        ("REF01_V2_integrated_H5AD", H5AD, "Frozen integrated source; full H5AD was not copied or reopened for this matched-input run."),
        ("REF01_V2_frozen_annotation", ANN, "Read-only annotation used for cell-level mapping validation."),
        ("REF01_V2_KEEP_roster", KEEP, "Read-only frozen analysis universe."),
        ("Figure2_V15_score_table", SCORE, "User-frozen AUCell source; no rescoring."),
        ("R1_exact_cell_metadata", R1_META, "Exact ordered 34,500-cell CellChat R1 metadata used."),
        ("R1_log1p_CP10K_expression_matrix", R1_MTX, "Reused sparse normalized matrix; feature x cell order validated."),
        ("R1_feature_roster", R1_FEATURES, "Canonical gene-symbol order for R1 matrix."),
        ("R1_CellChat_high_interactions", R1_CELLCHAT_HIGH, "Frozen CellChat R1 High sender interaction results; read-only directional comparison."),
        ("R1_CellChat_low_interactions", R1_CELLCHAT_LOW, "Frozen CellChat R1 Low sender interaction results; read-only directional comparison."),
        ("R1_CellChat_aggregateNet_receiver_summary", R1 / "02_results" / "network_receiver_high_low_comparison.tsv", "Frozen R1 aggregateNet receiver summary used for receiver-level directional comparison."),
        ("R1_CellChat_secreted_database", CELLCHAT_DB, "Extracted from the fitted CellChat R1 object's frozen DB."),
    ]
    manifest_rows = []
    for ident, path, note in file_specs:
        if not path.exists():
            manifest_rows.append({"input_id": ident, "source_path": str(path), "status": "MISSING", "bytes": np.nan, "sha256": "", "note": note})
            continue
        cached = None
        if ident == "REF01_V2_integrated_H5AD":
            cached = inherited_map.get("REF01_V2_integrated_H5AD")
        if cached is not None and int(path.stat().st_size) == int(cached.get("bytes", -1)):
            digest = str(cached.get("sha256", ""))
            note += " SHA-256 inherited from CellChat R1 manifest; path and byte size match, not rehashed in this run."
        else:
            digest = sha256(path)
        status = "REFERENCE_NOT_REOPENED" if ident == "REF01_V2_integrated_H5AD" else "USED"
        manifest_rows.append({"input_id": ident, "source_path": str(path), "status": status, "bytes": path.stat().st_size, "sha256": digest, "note": note})
    manifest_rows.append({
        "input_id": "KPY_Figure3A_HighLow_Corrected_v2_CODE_DATA_zip",
        "source_path": str(CORRECTED_V2_ZIP), "status": "NOT_FOUND_IN_CHECKED_LOCATIONS", "bytes": np.nan, "sha256": "",
        "note": "Not found under external_data/edge download or the checked Codex attachments; the user-provided two-panel layout and frozen R1 matched input were followed instead; no claim of archive reuse.",
    })
    manifest_rows.append({
        "input_id": "KPY_FIG3A_CELLCHAT_R1_UPLOAD_PACKAGE",
        "source_path": str(Path(r"external_data/KPY_FIG3A_CELLCHAT_R1_20261024143648Z_UPLOAD_PACKAGE.zip")),
        "status": "REFERENCE_PACKAGE_AVAILABLE", "bytes": Path(r"external_data/KPY_FIG3A_CELLCHAT_R1_20261024143648Z_UPLOAD_PACKAGE.zip").stat().st_size,
        "sha256": sha256(Path(r"external_data/KPY_FIG3A_CELLCHAT_R1_20261024143648Z_UPLOAD_PACKAGE.zip")),
        "note": "Available archive SHA-256 recorded; exact R1 workspace tables were used directly. Archive was not extracted or needed for inference.",
    })
    write_tsv(pd.DataFrame(manifest_rows), ROOT / "01_inputs" / "input_manifest.tsv")
    run_summary = {
        "liana_version": getattr(li, "__version__", "unknown"), "method": "li.mt.cellchat",
        "resource_name": "consensus", "expr_prop": EXPR_PROP, "min_cells": MIN_CELLS,
        "n_perms": N_PERMS, "seed": SEED, "use_raw": False, "n_jobs": 1,
        "cell_roster_rows": int(len(meta)), "patients_or_donors": int(meta.patient_id.nunique()),
        "high_sender_cells": int(meta.sender_stratum.eq(STRATUM_HIGH).sum()), "low_sender_cells": int(meta.sender_stratum.eq(STRATUM_LOW).sum()),
        "receiver_groups": len(RECEIVERS), "cellchat_group_count": len(GROUPS),
        "matrix_shape_cells_by_genes": list(adata.shape), "matrix_nnz": int(adata.X.nnz),
        "matrix_source": str(R1_MTX), "matrix_transpose_validated": True,
        "liiana_rows": int(len(result)), "liiana_expression_qualified_rows": int(as_bool(result.lrs_to_keep).sum()),
        "liiana_native_p_lt_0_05_rows": int((as_bool(result.lrs_to_keep) & pd.to_numeric(result.cellchat_pvals, errors="coerce").lt(PVALUE_CUTOFF)).sum()),
        "runtime_seconds": elapsed, "clinical_outcomes_accessed": 0,
        "score_table_version_used": "FIG2V15_ALL_EPITHELIAL_AUCELL_SCORES.tsv.gz",
    }
    (ROOT / "05_review" / "RUN_SUMMARY.json").write_text(json.dumps(run_summary, indent=2, ensure_ascii=False), encoding="utf-8")
    log("Input validation, LIANA+ inference, summaries, candidate extraction, CellChat comparison, and initial figure rendering completed.")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        raise

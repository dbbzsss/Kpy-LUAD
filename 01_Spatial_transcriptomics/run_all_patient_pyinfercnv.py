from __future__ import annotations

import gc
import gzip
import json
import subprocess
import sys
import time
import traceback
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.io import mmread
from scipy.stats import wilcoxon

ROOT = Path(r"external_data/KPY_FIG1B_ALL_PATIENT_CNV_PYINFERCNV_20261113T064943Z")
REPO = Path(r"external_data/KPY_FIG1B_PYINFERCNV_COTTRAZM_COMPARISON_20261021T235054Z/03_software/py-inferCNV")
GENCODE38 = Path(r"external_data/KPY_FIG1B_COTTRAZM_CNV_20261021T135230Z/01_input_audit/source_code/upstream_snapshot/inst/extdata/gencode_v38_gene_pos.txt")
FEATURE_MAP = Path(r"external_data/KPY_FIG1_NATURE_R4_20261111T133204Z/01_INPUTS/FROZEN_FIG1_DATA/FIG1A_FEATURE_ID_MAPPING_AUDIT.tsv")
FROZEN_ROSTER = ROOT / "01_INPUTS" / "FROZEN" / "FIG1E_ALL_SPOT_REGIONS.tsv.gz"
SAMPLE_MANIFEST = ROOT / "01_INPUTS" / "FROZEN" / "eligible_sample_manifest.tsv"
REF_DIR = ROOT / "02_REFERENCE_CLUSTERS"
SCORE_DIR = ROOT / "03_RESULTS" / "SPOT"
STATE_DIR = ROOT / "03_RESULTS" / "HMM_STATES"
LOG_DIR = ROOT / "06_LOGS"
for p in (SCORE_DIR, STATE_DIR, LOG_DIR, ROOT / "03_RESULTS" / "PATIENT"):
    p.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(REPO))

EXPECTED_COMMIT = "1fa832c68c8c493c338a37ac8e06306511049231"
NEUTRAL_ZERO_BASED = 2
CONFIG_VALUES = {
    "cutoff": 0.1, "min_cells_per_gene": 3, "window_length": 101,
    "smooth_method": "pyramidinal", "max_centered_threshold": 3.0,
    "scale_data": False, "prune_outliers": False, "counts_layer": "counts",
    "chr_exclude": ("chrX", "chrY", "chrM"),
    "HMM": True, "HMM_type": "i6",
    "HMM_transition_prob": 1e-6, "HMM_report_by": "subcluster",
    "BayesMaxPNormal": 0.0, "analysis_mode": "subclusters",
    "tumor_subcluster_partition_method": "random_trees",
    "cluster_by_groups": False, "denoise": True, "noise_logistic": False,
    "num_threads": 12, "random_state": 42, "debug": True,
}

def chr_key(value: str):
    c = str(value).removeprefix("chr")
    try:
        return (0, int(c))
    except ValueError:
        return (1, c)

def bh_adjust(pvalues: list[float]) -> list[float]:
    vals = np.asarray(pvalues, dtype=float)
    n = len(vals)
    order = np.argsort(vals)
    q = np.empty(n, dtype=float)
    running = 1.0
    for rank0 in range(n - 1, -1, -1):
        i = order[rank0]
        running = min(running, vals[i] * n / (rank0 + 1))
        q[i] = min(running, 1.0)
    return q.tolist()

def significance(q: float) -> str:
    if q < 1e-4:
        return "****"
    if q < 1e-3:
        return "***"
    if q < 1e-2:
        return "**"
    if q < 0.05:
        return "*"
    return "ns"

def load_region_roster() -> pd.DataFrame:
    x = pd.read_csv(FROZEN_ROSTER, sep="\t", compression="gzip",
                    dtype={"sample_id": str, "patient_id": str, "spot_barcode": str})
    x["region_eligible"] = x["region_eligible"].astype(str).str.upper().eq("TRUE")
    return x

def load_gene_positions() -> pd.DataFrame:
    x = pd.read_csv(GENCODE38, sep="\t", header=None,
                    names=["gene_symbol", "chromosome", "start", "stop"],
                    quotechar='"', dtype={"gene_symbol": str, "chromosome": str})
    x["start"] = pd.to_numeric(x["start"], errors="raise").astype(np.int64)
    x["stop"] = pd.to_numeric(x["stop"], errors="raise").astype(np.int64)
    if x["gene_symbol"].duplicated().any():
        x = x.drop_duplicates("gene_symbol", keep="first")
    return x.set_index("gene_symbol", drop=False)

def load_sample_input(sample: str, patient: str, sample_roster: pd.DataFrame,
                      gene_positions: pd.DataFrame, feature_policy: pd.DataFrame):
    base = ROOT / "01_INPUTS" / "RAW_STAGING" / sample / "filtered_feature_bc_matrix"
    features = pd.read_csv(base / "features.tsv.gz", sep="\t", header=None,
                           names=["feature_id", "gene_symbol", "feature_type"], dtype=str)
    barcodes = pd.read_csv(base / "barcodes.tsv.gz", sep="\t", header=None,
                           names=["spot_barcode"], dtype=str)["spot_barcode"]
    if barcodes.duplicated().any():
        raise ValueError(f"{sample}: duplicated raw barcodes")
    if features["feature_id"].duplicated().any():
        raise ValueError(f"{sample}: duplicated 10x feature IDs")
    if sample_roster["spot_barcode"].duplicated().any():
        raise ValueError(f"{sample}: duplicated frozen spot roster")
    if set(barcodes) != set(sample_roster["spot_barcode"]):
        raise ValueError(f"{sample}: frozen all-spot roster does not exactly match raw 10x barcodes")

    joined = features.merge(
        feature_policy[["feature_id", "gene_symbol", "canonical_symbol_for_SpaCET"]],
        on=["feature_id", "gene_symbol"], how="left", validate="one_to_one", indicator=True,
    )
    if (joined["_merge"] != "both").any() or len(joined) != len(features):
        raise ValueError(f"{sample}: frozen feature-ID mapping does not exactly cover raw features")
    canonical = joined["canonical_symbol_for_SpaCET"].astype(str).str.upper().eq("TRUE")
    if joined.loc[canonical, "gene_symbol"].duplicated().any():
        raise ValueError(f"{sample}: frozen canonical gene-symbol mapping is not unique")
    feature_rows = (canonical & joined["gene_symbol"].isin(gene_positions.index)).to_numpy()
    meta = joined.loc[feature_rows, ["feature_id", "gene_symbol"]].copy().reset_index(drop=True)
    pos = gene_positions.loc[meta["gene_symbol"]].reset_index(drop=True)
    meta["chromosome"] = pos["chromosome"].astype(str).to_numpy()
    meta["start"] = pos["start"].to_numpy(dtype=np.int64)
    meta["stop"] = pos["stop"].to_numpy(dtype=np.int64)
    mapped_idx = np.flatnonzero(feature_rows)

    matrix_path = base / "matrix.mtx.gz"
    with gzip.open(matrix_path, "rb") as f:
        counts_gxc = mmread(f).tocsr()
    if counts_gxc.shape != (len(features), len(barcodes)):
        raise ValueError(f"{sample}: 10x matrix dimensions do not match features/barcodes")
    counts = counts_gxc[mapped_idx, :].T.tocsr().astype(np.float32)
    del counts_gxc
    obs = pd.DataFrame(index=pd.Index(barcodes, name="spot_barcode"))
    obs["annotation"] = sample_roster.set_index("spot_barcode").loc[barcodes, "reference_group"].astype(str).to_numpy()
    obs["reference_group"] = pd.Categorical(obs["annotation"], categories=["reference", "observation"])
    var = meta.set_index("gene_symbol", drop=False)
    var.index = pd.Index(var.index.astype(str), name="gene_symbol")
    adata = ad.AnnData(X=counts, obs=obs, var=var)
    adata.layers["counts"] = counts.copy()
    return adata, barcodes.to_numpy(dtype=str), meta["gene_symbol"].astype(str).tolist()

def run_one(sample: str, patient: str, sample_roster: pd.DataFrame,
            gene_positions: pd.DataFrame, feature_policy: pd.DataFrame,
            InferCNVConfig, run_infercnv, gene_filter) -> dict:
    out_path = SCORE_DIR / f"{sample}_spot_cnv_roster.tsv.gz"
    state_path = STATE_DIR / f"{sample}_pyinfercnv_i6_states.npz"
    ref_path = REF_DIR / f"{sample}_reference.tsv.gz"
    if not ref_path.exists():
        raise FileNotFoundError(f"{sample}: reference cluster table is missing")
    ref = pd.read_csv(ref_path, sep="\t", compression="gzip",
                      dtype={"spot_barcode": str, "reference_group": str})
    if ref["spot_barcode"].duplicated().any():
        raise ValueError(f"{sample}: duplicate spot IDs in reference table")
    if ref["reference_group"].isna().any() or set(ref["reference_group"]) != {"reference", "observation"}:
        raise ValueError(f"{sample}: invalid reference/observation labels")
    sample_roster = sample_roster.copy()
    sample_roster["reference_group"] = sample_roster["spot_barcode"].map(
        ref.set_index("spot_barcode")["reference_group"]
    )
    if sample_roster["reference_group"].isna().any():
        raise ValueError(f"{sample}: reference labels failed barcode join")

    start = time.perf_counter()
    adata, barcodes, mapped_genes = load_sample_input(sample, patient, sample_roster, gene_positions, feature_policy)
    if list(adata.obs_names.astype(str)) != list(barcodes):
        raise ValueError(f"{sample}: AnnData barcode order changed unexpectedly")

    cfg = InferCNVConfig(**CONFIG_VALUES)
    keep = gene_filter(adata.X, cutoff=cfg.cutoff, min_cells_per_gene=cfg.min_cells_per_gene)
    var_kept = adata.var.iloc[np.flatnonzero(keep)].copy()
    var_kept = var_kept.loc[~var_kept["chromosome"].isin(cfg.chr_exclude)]
    ordered = []
    for chrom in sorted(var_kept["chromosome"].astype(str).unique(), key=chr_key):
        chrom_df = var_kept.loc[var_kept["chromosome"].astype(str) == chrom]
        ordered.extend(chrom_df.sort_values("start").index.astype(str).tolist())

    cp = state_path
    if cp.exists():
        with np.load(cp, allow_pickle=False) as z:
            states = z["states_zero_based"].copy()
            saved_barcodes = z["barcodes"].astype(str).tolist()
            saved_genes = z["genes"].astype(str).tolist()
            infer_seconds = float(z["inference_seconds"].item())
            profile = json.loads(str(z["profile_json"].item()))
        if saved_barcodes != list(barcodes) or saved_genes != ordered:
            raise ValueError(f"{sample}: saved state checkpoint keys do not match current inputs")
    else:
        t0 = time.perf_counter()
        result = run_infercnv(
            adata, config=cfg, reference_key="reference_group",
            reference_cat=["reference"], inplace=False,
        )
        infer_seconds = time.perf_counter() - t0
        if result is None or result.hmm_states is None:
            raise RuntimeError(f"{sample}: pyinfercnv produced no i6 states")
        states = np.asarray(result.hmm_states, dtype=np.int8)
        profile = result.profile or {}
        np.savez_compressed(
            cp, states_zero_based=states, barcodes=np.asarray(barcodes, dtype=str),
            genes=np.asarray(ordered, dtype=str),
            inference_seconds=np.asarray(infer_seconds),
            profile_json=np.asarray(json.dumps(profile, ensure_ascii=False, default=str)),
        )

    if states.shape != (len(barcodes), len(ordered)):
        raise ValueError(f"{sample}: HMM state dimensions {states.shape} differ from expected {(len(barcodes), len(ordered))}")
    if not np.isin(states, np.arange(6)).all():
        raise ValueError(f"{sample}: i6 state labels are outside 0..5")
    ref_mask = sample_roster["reference_group"].astype(str).to_numpy() == "reference"
    if not np.all(states[ref_mask] == NEUTRAL_ZERO_BASED):
        raise ValueError(f"{sample}: selected reference spots are not all neutral in pyinfercnv i6 output")

    weighted = np.abs(states.astype(np.int16) - NEUTRAL_ZERO_BASED).sum(axis=1).astype(np.int64)
    non_neutral = np.count_nonzero(states != NEUTRAL_ZERO_BASED, axis=1).astype(np.int64)
    out = sample_roster.set_index("spot_barcode").loc[barcodes].reset_index()
    out["pyinfercnv_i6_weighted_hmm_deviation"] = weighted
    out["pyinfercnv_i6_non_neutral_gene_count"] = non_neutral
    out["pyinfercnv_i6_genes_modelled"] = len(ordered)
    out["pyinfercnv_reference_cluster"] = ref["selected_reference_cluster"].iloc[0]
    out["pyinfercnv_reference_spots"] = int(ref_mask.sum())
    out["pyinfercnv_runtime_sec"] = float(infer_seconds)
    out.to_csv(out_path, sep="\t", index=False, compression="gzip")

    summary = {
        "sample_id": sample, "patient_id": patient, "raw_spots": len(barcodes),
        "region_eligible_spots": int(sample_roster["region_eligible"].sum()),
        "reference_spots": int(ref_mask.sum()), "genes_mapped_to_gencode38": len(mapped_genes),
        "genes_modelled": len(ordered), "inference_seconds": float(infer_seconds),
        "wall_seconds_including_load_and_export": time.perf_counter() - start,
        "state_values_zero_based": sorted(np.unique(states).astype(int).tolist()),
        "reference_all_neutral": bool(np.all(states[ref_mask] == NEUTRAL_ZERO_BASED)),
        "profile": profile,
    }
    (SCORE_DIR / f"{sample}_summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
    del adata, states, out
    gc.collect()
    return summary

def main() -> int:
    commit = subprocess.check_output(["git", "-C", str(REPO), "rev-parse", "HEAD"], text=True).strip()
    if commit != EXPECTED_COMMIT:
        raise RuntimeError(f"pyinfercnv source commit mismatch: expected {EXPECTED_COMMIT}, got {commit}")
    import pyinfercnv
    from pyinfercnv.config import InferCNVConfig
    from pyinfercnv.preprocess.filter_genes import filter_low_expression_genes
    from pyinfercnv.pipeline import infercnv as run_infercnv

    manifest = pd.read_csv(SAMPLE_MANIFEST, sep="\t", dtype=str)
    if manifest["sample_id"].nunique() != 15 or manifest["patient_id"].nunique() != 13:
        raise ValueError("Frozen analysis must contain 15 sections and 13 patients")
    roster = load_region_roster()
    roster = roster[roster["sample_id"].isin(manifest["sample_id"])].copy()
    expected_samples = set(manifest["sample_id"])
    if set(roster["sample_id"]) != expected_samples:
        raise ValueError("Frozen region roster and sample manifest disagree")
    gene_positions = load_gene_positions()
    feature_policy = pd.read_csv(FEATURE_MAP, sep="\t", dtype=str)
    feature_policy["canonical_symbol_for_SpaCET"] = feature_policy["canonical_symbol_for_SpaCET"].astype(str)
    if feature_policy["feature_id"].duplicated().any():
        raise ValueError("Frozen FIG1A feature mapping has duplicate feature IDs")
    canonical_feature_policy = feature_policy[
        feature_policy["canonical_symbol_for_SpaCET"].str.upper().eq("TRUE")
    ]
    if canonical_feature_policy["gene_symbol"].duplicated().any():
        raise ValueError("Frozen FIG1A canonical gene mapping has duplicate symbols")
    meta = {
        "package": "pyinfercnv", "version": "0.2.0",
        "source_repository": "https://github.com/omicverse/py-inferCNV",
        "source_commit": commit, "reference_rule": "Cottrazm highest mean NormalScore cluster; algorithm-selected reference, not pathology-confirmed normal",
        "score_definition": "sum(abs(i6_zero_based_state - 2)); zero-based neutral state 2; matching the Cottrazm source formula sum(abs(R_i6_state - 3)) after +1 state relabeling",
        "duplicate_symbol_policy": "use the frozen FIG1A feature-ID mapping; retain the canonical SpaCET symbol row for each duplicated symbol in gene-coordinate CNV input; retain all raw source count rows unchanged; duplicate rows are listed in FEATURE_DUPLICATE_AUDIT.tsv",
        "config": CONFIG_VALUES,
        "cohort_sections": 15, "cohort_patients": 13,
        "raw_source": "external_data/生信原始数据/01_转录组/03_空间转录组/M2_ST1A/01_GSE273378; copied into task-local staging, original untouched",
    }
    (ROOT / "00_ADMIN" / "PYINFERCNV_CONFIG_AND_PROVENANCE.json").write_text(
        json.dumps(meta, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    log_path = LOG_DIR / "pyinfercnv_all_samples.log"
    statuses = []
    with log_path.open("a", encoding="utf-8") as log:
        log.write(f"UTC_START {pd.Timestamp.now(tz='UTC').isoformat()}\n")
        log.write(f"pyinfercnv_commit={commit}; python={sys.version.split()[0]}; anndata={ad.__version__ if hasattr(ad,'__version__') else 'unknown'}\n")
        for row in manifest.itertuples(index=False):
            sample, patient = row.sample_id, row.patient_id
            sample_roster = roster[roster["sample_id"] == sample].copy()
            if len(sample_roster) != int(row.n_raw_spots):
                raise ValueError(f"{sample}: raw roster count {len(sample_roster)} != frozen manifest {row.n_raw_spots}")
            all_path = SCORE_DIR / f"{sample}_spot_cnv_roster.tsv.gz"
            if all_path.exists() and (SCORE_DIR / f"{sample}_summary.json").exists():
                summary = json.loads((SCORE_DIR / f"{sample}_summary.json").read_text(encoding="utf-8"))
                status = {"sample_id": sample, "patient_id": patient, "status": "REUSED_COMPLETE_CHECKPOINT", "inference_seconds": summary["inference_seconds"], "error": ""}
                print(f"[{sample}] reused complete result", flush=True)
                statuses.append(status)
                continue
            print(f"[{sample}] start; raw_spots={len(sample_roster)}; UTC={pd.Timestamp.now(tz='UTC').isoformat()}", flush=True)
            t0 = time.perf_counter()
            try:
                summary = run_one(sample, patient, sample_roster, gene_positions, feature_policy, InferCNVConfig, run_infercnv, filter_low_expression_genes)
                status = {"sample_id": sample, "patient_id": patient, "status": "SUCCESS", "inference_seconds": summary["inference_seconds"], "error": ""}
                log.write(json.dumps(summary, ensure_ascii=False, default=str) + "\n")
                print(f"[{sample}] success; inference={summary['inference_seconds']:.2f}s; genes={summary['genes_modelled']}; refs={summary['reference_spots']}; wall={summary['wall_seconds_including_load_and_export']:.1f}s", flush=True)
            except Exception as e:
                status = {"sample_id": sample, "patient_id": patient, "status": "FAILED", "inference_seconds": np.nan, "error": repr(e)}
                log.write(f"[{sample}] ERROR {repr(e)}\n{traceback.format_exc()}\n")
                print(f"[{sample}] FAILED: {e}", flush=True)
            statuses.append(status)
            pd.DataFrame(statuses).to_csv(ROOT / "03_RESULTS" / "PATIENT" / "SAMPLE_RUN_STATUS.tsv", sep="\t", index=False)
        log.write(f"UTC_END {pd.Timestamp.now(tz='UTC').isoformat()}\n")
    status_df = pd.DataFrame(statuses)
    status_df.to_csv(ROOT / "03_RESULTS" / "PATIENT" / "SAMPLE_RUN_STATUS.tsv", sep="\t", index=False)
    if (status_df["status"] == "FAILED").any():
        print("Some samples failed; successful sample checkpoints were preserved for resumption.", flush=True)
        return 2

    complete = []
    for row in manifest.itertuples(index=False):
        p = SCORE_DIR / f"{row.sample_id}_spot_cnv_roster.tsv.gz"
        complete.append(pd.read_csv(p, sep="\t", compression="gzip", dtype={"sample_id": str, "patient_id": str, "spot_barcode": str}))
    spots = pd.concat(complete, ignore_index=True)
    roster_small = roster[["sample_id", "patient_id", "spot_barcode", "region_eligible", "SpaCET_region"]].copy()
    if spots.duplicated(["sample_id", "spot_barcode"]).any():
        raise ValueError("duplicate sample/spot output records")
    # One review-ready table containing every raw spot from all 15 frozen sections.
    # Keep the per-section files as the resumable source of truth.
    combined_path = SCORE_DIR / "ALL_15_SPOT_CNV_ROSTER.tsv.gz"
    spots.to_csv(combined_path, sep="\t", index=False, compression="gzip")
    if spots["sample_id"].nunique() != 15 or spots["patient_id"].nunique() != 13:
        raise ValueError("combined spot roster does not contain all 15 sections / 13 patients")
    eligible = spots[spots["region_eligible"] & spots["SpaCET_region"].isin(["Tumor", "Interface", "Stroma"])].copy()
    if set(eligible["sample_id"]) != expected_samples:
        raise ValueError("at least one eligible sample lacks region-valid CNV scores")

    sample_region = eligible.groupby(["sample_id", "patient_id", "SpaCET_region"], as_index=False).agg(
        n_spots=("spot_barcode", "size"),
        median_cnv=("pyinfercnv_i6_weighted_hmm_deviation", "median"),
        mean_cnv=("pyinfercnv_i6_weighted_hmm_deviation", "mean"),
    )
    sample_region.to_csv(ROOT / "03_RESULTS" / "PATIENT" / "SAMPLE_REGION_CNV_SUMMARY.tsv", sep="\t", index=False)

    patient_region = sample_region.groupby(["patient_id", "SpaCET_region"], as_index=False).agg(
        n_sections=("sample_id", "nunique"),
        patient_cnv_median=("median_cnv", "median"),
        patient_cnv_mean=("median_cnv", "mean"),
        spots_across_sections=("n_spots", "sum"),
    )
    patient_region.to_csv(ROOT / "03_RESULTS" / "PATIENT" / "PATIENT_REGION_CNV_SUMMARY.tsv", sep="\t", index=False)
    wide = patient_region.pivot(index="patient_id", columns="SpaCET_region", values="patient_cnv_median")
    tests = []
    for a, b in [("Tumor", "Stroma"), ("Tumor", "Interface"), ("Interface", "Stroma")]:
        pair = wide[[a, b]].dropna()
        stat = wilcoxon(pair[a].to_numpy(), pair[b].to_numpy(), alternative="two-sided", method="auto")
        tests.append({"comparison": f"{a} vs {b}", "n_patients_paired": len(pair), "wilcoxon_statistic": float(stat.statistic), "p_value": float(stat.pvalue)})
    qvals = bh_adjust([x["p_value"] for x in tests])
    for row, q in zip(tests, qvals):
        row["q_value_BH_3_comparisons"] = q
        row["star_by_BH_q"] = significance(q)
    pd.DataFrame(tests).to_csv(ROOT / "03_RESULTS" / "PATIENT" / "PATIENT_PAIRED_REGION_TESTS.tsv", sep="\t", index=False)
    print(f"COMPLETE: {len(spots)} spots; {len(eligible)} region-eligible spots; {spots['patient_id'].nunique()} patients; {spots['sample_id'].nunique()} sections", flush=True)
    return 0

if __name__ == "__main__":
    raise SystemExit(main())



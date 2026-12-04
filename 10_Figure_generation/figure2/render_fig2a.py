#!/usr/bin/env python3
"""Summarize and plot a two-replicate deepTools computeMatrix output."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


def read_deeptools_matrix(
    path: Path, regions_bed: Path, expected_columns: int | None = None
) -> tuple[list[list[str]], np.ndarray]:
    """Read deepTools' numeric matrix and its separate sorted-regions BED.

    ``--outFileNameMatrix`` writes matrix values without the six BED metadata
    columns. The region labels are kept in the paired ``sorted_regions.bed``;
    the tabular matrix also has a short, non-numeric sample-label header.
    """
    metadata: list[list[str]] = []
    with regions_bed.open("rt", encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, start=1):
            stripped = line.rstrip("\r\n")
            if not stripped or stripped.startswith("#"):
                continue
            fields = stripped.split("\t")
            if len(fields) < 6:
                raise ValueError(f"BED row {line_no} has fewer than six columns: {regions_bed}")
            metadata.append(fields[:6])

    values: list[list[float]] = []
    opener = gzip.open if str(path).lower().endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as handle:
        for line_no, line in enumerate(handle, start=1):
            stripped = line.rstrip("\r\n")
            if not stripped or stripped.startswith("@") or stripped.startswith("#"):
                continue
            fields = stripped.split("\t")
            if fields[0].startswith("genes:"):
                continue
            try:
                row_values = [float(x) if x not in {"", "NA", "nan", "NaN"} else 0.0 for x in fields]
            except ValueError as exc:
                raise ValueError(f"Unexpected non-numeric matrix row at line {line_no}: {exc}") from exc
            if expected_columns is not None and len(row_values) != expected_columns:
                raise ValueError(
                    f"Matrix row {line_no} has {len(row_values)} columns; expected {expected_columns}."
                )
            values.append(row_values)
    if not values:
        raise ValueError(f"No matrix rows found in {path}")
    if len(metadata) != len(values):
        raise ValueError(
            f"Matrix/BED row mismatch: matrix has {len(values)} rows, BED has {len(metadata)} rows."
        )
    matrix = np.asarray(values, dtype=np.float64)
    matrix[~np.isfinite(matrix)] = 0.0
    return metadata, matrix


def average_ranks(x: np.ndarray) -> np.ndarray:
    order = np.argsort(x, kind="mergesort")
    ranks = np.empty(len(x), dtype=float)
    i = 0
    while i < len(order):
        j = i + 1
        while j < len(order) and x[order[j]] == x[order[i]]:
            j += 1
        ranks[order[i:j]] = (i + 1 + j) / 2.0
        i = j
    return ranks


def spearman(x: np.ndarray, y: np.ndarray) -> float:
    rx, ry = average_ranks(np.asarray(x)), average_ranks(np.asarray(y))
    if np.std(rx) == 0 or np.std(ry) == 0:
        return float("nan")
    return float(np.corrcoef(rx, ry)[0, 1])


def write_tsv(path: Path, header: list[str], rows: list[list]) -> None:
    with path.open("wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def save_figure(fig, base: Path) -> None:
    fig.savefig(base.with_suffix(".pdf"), bbox_inches="tight")
    fig.savefig(base.with_suffix(".png"), dpi=300, bbox_inches="tight")
    fig.savefig(base.with_suffix(".svg"), bbox_inches="tight")
    plt.close(fig)


def plot_profile(x: np.ndarray, profiles: list[np.ndarray], labels: list[str], title: str, path: Path) -> None:
    fig, ax = plt.subplots(figsize=(8.4, 4.8))
    for profile, label in zip(profiles, labels):
        ax.plot(x, profile, linewidth=1.8, label=label)
    ax.axvline(0, color="#444444", linewidth=0.8, linestyle="--")
    ax.set_xlabel("Distance from TSS (bp)")
    ax.set_ylabel("CPM-normalized coverage")
    ax.set_title(title)
    ax.legend(frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    save_figure(fig, path)


def plot_heatmap(matrix: np.ndarray, order: np.ndarray, x: np.ndarray, label: str, vmax: float, path: Path) -> None:
    sorted_matrix = matrix[order, :]
    height = max(4.0, min(12.0, 4.0 + sorted_matrix.shape[0] / 4000.0))
    fig, ax = plt.subplots(figsize=(8.4, height))
    im = ax.imshow(
        sorted_matrix,
        aspect="auto",
        interpolation="nearest",
        extent=[x[0] - (x[1] - x[0]) / 2, x[-1] + (x[1] - x[0]) / 2,
                sorted_matrix.shape[0], 0],
        cmap="magma",
        vmin=0,
        vmax=vmax,
        rasterized=True,
    )
    ax.axvline(0, color="cyan", linewidth=0.65, alpha=0.85)
    ax.set_xlabel("Distance from TSS (bp)")
    ax.set_ylabel("Genes (ordered by mean signal within ±500 bp)")
    ax.set_title(f"{label} TSS signal heatmap")
    fig.colorbar(im, ax=ax, label="CPM-normalized coverage", fraction=0.025, pad=0.02)
    save_figure(fig, path)


def process_matrix(
    matrix_path: Path,
    outdir: Path,
    tables_outdir: Path,
    regions_bed: Path,
    labels: list[str],
    upstream: int = 3000,
    downstream: int = 3000,
    bin_size: int = 50,
    top_n: int = 0,
) -> dict:
    if upstream != 3000 or downstream != 3000 or bin_size != 50:
        raise ValueError("This task is frozen to TSS ±3000 bp with 50 bp bins.")
    bins_per_sample = (upstream + downstream) // bin_size
    if (upstream + downstream) % bin_size:
        raise ValueError("Window size must be divisible by bin size.")
    metadata, flat = read_deeptools_matrix(
        matrix_path, regions_bed, expected_columns=bins_per_sample * len(labels)
    )
    if flat.shape[1] != bins_per_sample * len(labels):
        raise ValueError(
            f"Expected {bins_per_sample * len(labels)} signal columns for {len(labels)} samples; "
            f"found {flat.shape[1]}."
        )
    n_regions = len(metadata)
    by_sample = [flat[:, i * bins_per_sample:(i + 1) * bins_per_sample] for i in range(len(labels))]
    centers = np.arange(-upstream + bin_size / 2, downstream, bin_size, dtype=float)
    proximal = (centers >= -500) & (centers < 500)
    if int(proximal.sum()) != 20:
        raise AssertionError("The frozen ±500 bp window should cover exactly 20 bins.")
    combined_proximal = np.mean(np.stack([m[:, proximal] for m in by_sample], axis=0), axis=(0, 2))
    order = np.argsort(-combined_proximal, kind="mergesort")
    if top_n > 0:
        order = order[:top_n]
    profiles = [np.mean(m, axis=0) for m in by_sample]
    outdir.mkdir(parents=True, exist_ok=True)
    tables_outdir.mkdir(parents=True, exist_ok=True)

    upstream_flank = (centers >= -3000) & (centers < -1000)
    downstream_flank = (centers >= 1000) & (centers < 3000)
    enrichment_rows = []
    for label, profile in zip(labels, profiles):
        peak_idx = int(np.argmax(profile))
        proximal_mean = float(np.mean(profile[proximal]))
        upstream_mean = float(np.mean(profile[upstream_flank]))
        downstream_mean = float(np.mean(profile[downstream_flank]))
        enrichment_rows.append([
            label,
            float(centers[peak_idx]),
            float(profile[peak_idx]),
            proximal_mean,
            upstream_mean,
            downstream_mean,
            proximal_mean / upstream_mean if upstream_mean else float("nan"),
            proximal_mean / downstream_mean if downstream_mean else float("nan"),
        ])
    write_tsv(
        tables_outdir / "FIG2A_TSS_ENRICHMENT_QC.tsv",
        ["replicate", "peak_bin_center_bp", "peak_profile_mean_CPM", "mean_pm500_CPM",
         "mean_minus3000_to_minus1000_CPM", "mean_plus1000_to_plus3000_CPM",
         "pm500_to_upstream_flank_ratio", "pm500_to_downstream_flank_ratio"],
        enrichment_rows,
    )

    profile_rows = [
        [int(x), *[float(p[i]) for p in profiles], float(np.mean([p[i] for p in profiles]))]
        for i, x in enumerate(centers)
    ]
    write_tsv(
        tables_outdir / "FIG2A_TSS_PROFILE.tsv",
        ["distance_bp", *[f"{label}_mean_CPM" for label in labels], "both_replicates_mean_CPM"],
        profile_rows,
    )
    region_rows = []
    for i, meta in enumerate(metadata):
        region_rows.append(
            [*meta, *[float(m[i, proximal].mean()) for m in by_sample], float(combined_proximal[i])]
        )
    write_tsv(
        tables_outdir / "FIG2A_REGION_SIGNAL.tsv",
        ["chrom", "start", "end", "name", "score", "strand",
         *[f"{label}_mean_CPM_pm500" for label in labels], "both_replicates_mean_CPM_pm500"],
        region_rows,
    )
    order_rows = [[rank + 1, int(idx), metadata[idx][3], float(combined_proximal[idx])] for rank, idx in enumerate(order)]
    write_tsv(
        tables_outdir / "FIG2A_ROW_ORDER.tsv",
        ["display_rank", "matrix_row_zero_based", "region_name", "mean_CPM_both_replicates_pm500"],
        order_rows,
    )
    profile_corr = float(np.corrcoef(profiles[0], profiles[1])[0, 1]) if len(labels) == 2 else float("nan")
    gene_means = [m[:, proximal].mean(axis=1) for m in by_sample]
    gene_pearson = float(np.corrcoef(gene_means[0], gene_means[1])[0, 1]) if len(labels) == 2 else float("nan")
    gene_spearman = spearman(gene_means[0], gene_means[1]) if len(labels) == 2 else float("nan")
    nonzero = int(np.count_nonzero(flat))
    summary_rows = [
        ["input_matrix", str(matrix_path)],
        ["regions", n_regions],
        ["signal_columns", flat.shape[1]],
        ["replicates", len(labels)],
        ["bins_per_sample", bins_per_sample],
        ["bin_size_bp", bin_size],
        ["window_each_side_bp", upstream],
        ["nonzero_signal_cells", nonzero],
        ["zero_signal_fraction", float(1.0 - nonzero / flat.size)],
        ["replicate_profile_pearson", profile_corr],
        ["replicate_gene_mean_pearson_pm500", gene_pearson],
        ["replicate_gene_mean_spearman_pm500", gene_spearman],
        ["heatmap_ordering", "descending mean signal across both replicates, bins whose centers are in [-500,500)"],
        ["rendered_rows", len(order)],
    ]
    write_tsv(tables_outdir / "FIG2A_MATRIX_SUMMARY.tsv", ["metric", "value"], summary_rows)
    qc_rows = [
        [labels[0], labels[1], n_regions, profile_corr, gene_pearson, gene_spearman,
         float(np.mean(gene_means[0])), float(np.mean(gene_means[1])),
         float(np.mean(gene_means[0] - gene_means[1]))]
    ] if len(labels) == 2 else []
    write_tsv(
        tables_outdir / "FIG2A_REPLICATE_QC.tsv",
        ["replicate_1", "replicate_2", "regions", "profile_pearson", "gene_mean_pearson_pm500",
         "gene_mean_spearman_pm500", "rep1_global_gene_mean", "rep2_global_gene_mean", "mean_difference"],
        qc_rows,
    )

    plot_profile(centers, profiles, labels, "Kpy CUT&Tag signal around protein-coding TSSs", outdir / "Fig2A_TSS_profile")
    pooled = np.concatenate([m.ravel() for m in by_sample])
    positive = pooled[pooled > 0]
    vmax = float(np.quantile(positive, 0.99)) if positive.size else 1.0
    if not math.isfinite(vmax) or vmax <= 0:
        vmax = 1.0
    for label, sample_matrix in zip(labels, by_sample):
        plot_heatmap(sample_matrix, order, centers, label, vmax, outdir / f"Fig2A_{label}_TSS_heatmap")
    for label, profile in zip(labels, profiles):
        plot_profile(
            centers,
            [profile],
            [label],
            f"Kpy CUT&Tag signal around protein-coding TSSs: {label}",
            outdir / f"Fig2A_{label}_TSS_profile",
        )

    fig = plt.figure(figsize=(12, 10))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 2.6], hspace=0.32, wspace=0.2)
    ax_profile = fig.add_subplot(grid[0, :])
    for profile, label in zip(profiles, labels):
        ax_profile.plot(centers, profile, linewidth=1.8, label=label)
    ax_profile.axvline(0, color="#444444", linewidth=0.8, linestyle="--")
    ax_profile.set_xlabel("Distance from TSS (bp)")
    ax_profile.set_ylabel("CPM-normalized coverage")
    ax_profile.set_title("Kpy CUT&Tag signal around protein-coding TSSs")
    ax_profile.legend(frameon=False)
    ax_profile.spines[["top", "right"]].set_visible(False)
    for j, (label, sample_matrix) in enumerate(zip(labels, by_sample)):
        ax = fig.add_subplot(grid[1, j])
        sorted_matrix = sample_matrix[order, :]
        im = ax.imshow(
            sorted_matrix,
            aspect="auto",
            interpolation="nearest",
            extent=[centers[0] - bin_size / 2, centers[-1] + bin_size / 2, len(order), 0],
            cmap="magma",
            vmin=0,
            vmax=vmax,
            rasterized=True,
        )
        ax.axvline(0, color="cyan", linewidth=0.65, alpha=0.85)
        ax.set_xlabel("Distance from TSS (bp)")
        ax.set_ylabel("Genes ordered by combined ±500 bp mean")
        ax.set_title(label)
    fig.colorbar(im, ax=fig.axes[-1], label="CPM-normalized coverage", fraction=0.04, pad=0.03)
    save_figure(fig, outdir / "Fig2A_Combined_profile_and_heatmaps")
    return {
        "regions": n_regions,
        "bins_per_sample": bins_per_sample,
        "replicate_profile_pearson": profile_corr,
        "replicate_gene_mean_spearman_pm500": gene_spearman,
        "heatmap_vmax_99pct_positive": vmax,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--matrix", required=True, type=Path)
    parser.add_argument("--regions-bed", required=True, type=Path)
    parser.add_argument("--outdir", required=True, type=Path)
    parser.add_argument("--tables-outdir", required=True, type=Path)
    parser.add_argument("--sample-labels", default="Rep1,Rep2")
    parser.add_argument("--upstream", type=int, default=3000)
    parser.add_argument("--downstream", type=int, default=3000)
    parser.add_argument("--bin-size", type=int, default=50)
    parser.add_argument("--top-n", type=int, default=0, help="0 plots all genes")
    args = parser.parse_args(argv)
    labels = [x.strip() for x in args.sample_labels.split(",") if x.strip()]
    if len(labels) != 2:
        parser.error("Exactly two frozen biological replicate labels are required.")
    summary = process_matrix(
        args.matrix,
        args.outdir,
        args.tables_outdir,
        args.regions_bed,
        labels,
        args.upstream,
        args.downstream,
        args.bin_size,
        args.top_n,
    )
    print(json.dumps(summary, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())

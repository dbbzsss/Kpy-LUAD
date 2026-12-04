#!/usr/bin/env python3
"""Build a deterministic, one-transcript-per-protein-coding-gene TSS BED."""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import re
import sys
from collections import defaultdict
from pathlib import Path
from typing import Iterable

WINDOW = 3000
ALLOWED_CHROMS = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY"}
ATTR_RE = re.compile(r'([^ ;]+)\s+"([^"]*)"')


def open_text(path: Path):
    if str(path).lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("rt", encoding="utf-8")


def parse_attributes(raw: str) -> dict[str, list[str]]:
    out: dict[str, list[str]] = defaultdict(list)
    for key, value in ATTR_RE.findall(raw):
        out[key].append(value)
    return dict(out)


def first(attrs: dict[str, list[str]], *keys: str) -> str:
    for key in keys:
        vals = attrs.get(key)
        if vals:
            return vals[0]
    return ""


def tags(attrs: dict[str, list[str]]) -> set[str]:
    return set(attrs.get("tag", []))


def read_fasta_lengths(path: Path) -> dict[str, int]:
    """Stream a (possibly gzip-compressed) FASTA and return contig lengths."""
    lengths: dict[str, int] = {}
    current: str | None = None
    total = 0
    with open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if current is not None:
                    lengths[current] = total
                current = line[1:].strip().split()[0]
                total = 0
            elif current is not None:
                total += len(line.strip())
    if current is not None:
        lengths[current] = total
    return lengths


def read_chrom_sizes(path: Path) -> dict[str, int]:
    """Read a samtools .fai or a two-column chromosome-size file."""
    sizes: dict[str, int] = {}
    with path.open("rt", encoding="utf-8") as handle:
        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                try:
                    sizes[parts[0]] = int(parts[1])
                except ValueError:
                    continue
    if not sizes:
        raise ValueError(f"No chromosome lengths found in {path}")
    return sizes


def transcript_priority(candidate: dict) -> tuple:
    """MANE, then canonical, then longest; lexical transcript ID breaks ties."""
    ts = candidate["tags"]
    if "MANE_Select" in ts:
        return (0, 0, candidate["transcript_id"])
    if "Ensembl_canonical" in ts:
        return (1, 0, candidate["transcript_id"])
    return (2, -candidate["transcript_length"], candidate["transcript_id"])


def parse_transcripts(gtf_path: Path) -> tuple[dict[str, list[dict]], dict[str, int]]:
    grouped: dict[str, list[dict]] = defaultdict(list)
    counts: dict[str, int] = defaultdict(int)
    with open_text(gtf_path) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] != "transcript":
                continue
            chrom, _, _, start_s, end_s, _, strand, _, raw_attrs = fields
            attrs = parse_attributes(raw_attrs)
            gene_id = first(attrs, "gene_id")
            transcript_id = first(attrs, "transcript_id")
            gene_name = first(attrs, "gene_name") or gene_id
            gene_type = first(attrs, "gene_type", "gene_biotype", "transcript_type", "transcript_biotype")
            counts["transcript_rows"] += 1
            if not gene_id or not transcript_id:
                counts["missing_gene_or_transcript_id"] += 1
                continue
            if gene_type != "protein_coding":
                counts["non_protein_coding"] += 1
                continue
            if chrom not in ALLOWED_CHROMS:
                counts["non_primary_or_noncanonical_contig"] += 1
                continue
            if strand not in {"+", "-"}:
                counts["invalid_strand"] += 1
                continue
            start1, end1 = int(start_s), int(end_s)
            tss0 = start1 - 1 if strand == "+" else end1 - 1
            grouped[gene_id].append(
                {
                    "gene_id": gene_id,
                    "gene_name": gene_name,
                    "gene_type": gene_type,
                    "transcript_id": transcript_id,
                    "chrom": chrom,
                    "strand": strand,
                    "start1": start1,
                    "end1": end1,
                    "tss0": tss0,
                    "transcript_length": end1 - start1 + 1,
                    "tags": tags(attrs),
                }
            )
    return grouped, dict(counts)


def choose_one_tss(gtf_path: Path, chrom_sizes: dict[str, int]) -> tuple[list[dict], dict[str, int]]:
    grouped, counts = parse_transcripts(gtf_path)
    records: list[dict] = []
    for gene_id, candidates in grouped.items():
        chosen = min(candidates, key=transcript_priority)
        start0 = chosen["tss0"] - WINDOW
        end0 = chosen["tss0"] + WINDOW
        chrom_length = chrom_sizes.get(chosen["chrom"])
        status = "INCLUDED"
        reason = ""
        if chrom_length is None:
            status, reason = "EXCLUDED", "chromosome_missing_from_reference"
        elif start0 < 0 or end0 > chrom_length:
            status, reason = "EXCLUDED", "incomplete_6kb_window"
        if "MANE_Select" in chosen["tags"]:
            rule = "MANE_Select"
        elif "Ensembl_canonical" in chosen["tags"]:
            rule = "Ensembl_canonical"
        else:
            rule = "longest_transcript_fallback"
        records.append(
            {
                "gene_id": gene_id,
                "gene_name": chosen["gene_name"],
                "transcript_id": chosen["transcript_id"],
                "chrom": chosen["chrom"],
                "tss0": chosen["tss0"],
                "start0": start0,
                "end0": end0,
                "strand": chosen["strand"],
                "selection_rule": rule,
                "transcript_length": chosen["transcript_length"],
                "chrom_length": chrom_length if chrom_length is not None else "",
                "status": status,
                "exclusion_reason": reason,
                "bed_name": f'{gene_id}|{chosen["gene_name"]}',
            }
        )
    records.sort(key=lambda r: (r["chrom"], int(r["start0"]), r["gene_id"]))
    counts["protein_coding_genes_with_candidate_transcripts"] = len(records)
    counts["included_genes"] = sum(r["status"] == "INCLUDED" for r in records)
    counts["excluded_incomplete_window_or_reference"] = len(records) - counts["included_genes"]
    return records, counts


def write_outputs(
    records: Iterable[dict],
    counts: dict[str, int],
    bed_path: Path,
    point_bed_path: Path,
    manifest_path: Path,
    qc_path: Path,
) -> None:
    rows = list(records)
    bed_path.parent.mkdir(parents=True, exist_ok=True)
    point_bed_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    qc_path.parent.mkdir(parents=True, exist_ok=True)
    with bed_path.open("wt", encoding="utf-8", newline="") as bed:
        for r in rows:
            if r["status"] == "INCLUDED":
                bed.write(
                    f'{r["chrom"]}\t{r["start0"]}\t{r["end0"]}\t{r["bed_name"]}\t0\t{r["strand"]}\n'
                )
    # computeMatrix --referencePoint TSS expects the BED itself to mark the
    # anchor. Keep the ±3 kb window BED for eligibility/QC, and emit a 1-bp
    # TSS BED for the actual reference-point calculation.
    with point_bed_path.open("wt", encoding="utf-8", newline="") as bed:
        for r in rows:
            if r["status"] == "INCLUDED":
                tss0 = int(r["tss0"])
                bed.write(f'{r["chrom"]}\t{tss0}\t{tss0 + 1}\t{r["bed_name"]}\t0\t{r["strand"]}\n')
    with manifest_path.open("wt", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()) if rows else [
            "gene_id", "gene_name", "transcript_id", "chrom", "tss0", "start0", "end0",
            "strand", "selection_rule", "transcript_length", "chrom_length", "status",
            "exclusion_reason", "bed_name",
        ], delimiter="\t")
        writer.writeheader()
        writer.writerows(rows)
    with qc_path.open("wt", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(["metric", "value"])
        writer.writerows(sorted(counts.items()))
        writer.writerow(["window_bp_each_side", WINDOW])
        writer.writerow(["allowed_contigs", ",".join(sorted(ALLOWED_CHROMS))])


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--gtf", required=True, type=Path)
    parser.add_argument("--fasta", required=True, type=Path, help="FASTA or FASTA.gz; used only for contig lengths")
    parser.add_argument("--fai", type=Path, help="Optional prebuilt FASTA index; avoids streaming FASTA")
    parser.add_argument("--out-bed", required=True, type=Path)
    parser.add_argument("--out-point-bed", required=True, type=Path)
    parser.add_argument("--out-manifest", required=True, type=Path)
    parser.add_argument("--out-qc", required=True, type=Path)
    args = parser.parse_args(argv)
    if not args.gtf.is_file() or not args.fasta.is_file():
        parser.error("Both GTF and FASTA files must exist.")
    sizes = read_chrom_sizes(args.fai) if args.fai and args.fai.is_file() else read_fasta_lengths(args.fasta)
    records, counts = choose_one_tss(args.gtf, sizes)
    if not records:
        raise RuntimeError("No protein-coding canonical-contig transcripts were found.")
    write_outputs(records, counts, args.out_bed, args.out_point_bed, args.out_manifest, args.out_qc)
    print(json.dumps({"window_bed": str(args.out_bed), "point_bed": str(args.out_point_bed), "manifest": str(args.out_manifest), "counts": counts}, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())

from __future__ import annotations

import csv
import hashlib
import json
import os
import shutil
import sys
import zipfile
from datetime import datetime, timezone
from pathlib import Path


TAG = "20261019T024735Z"
ROOT = Path(os.environ["KPY_SC_OUTPUT_ROOT"]).expanduser()
ZIP_ROOT = Path(os.environ.get("KPY_SC_REVIEW_ROOT", str(ROOT.parent))).expanduser()
ZIP_PATH = ZIP_ROOT / f"LUAD_SC_FULL3_INTEGRATION_{TAG}_UPLOAD_PACKAGE.zip"
WORK = Path(os.environ.get("KPY_SC_TEMP_ROOT", str(ROOT.parent))).expanduser()

SOURCE_OBJECTS = [
    {
        "dataset_id": "GSE189357",
        "path": Path(os.environ["KPY_SC_GSE189357_H5AD"]).expanduser(),
        "cells": 115253,
        "patients_or_donors": 9,
    },
    {
        "dataset_id": "GSE171145",
        "path": Path(os.environ["KPY_SC_GSE171145_H5AD"]).expanduser(),
        "cells": 27168,
        "patients_or_donors": 8,
    },
    {
        "dataset_id": "KAP241022",
        "path": Path(os.environ["KPY_SC_KAP241022_H5AD"]).expanduser(),
        "cells": 117266,
        "patients_or_donors": 18,
    },
]

SCRIPT_NAMES = [
    "luad_sc_full3_preflight.py",
    "luad_sc_full3_asset_audit.py",
    "luad_sc_full3_gene_conflict_probe.py",
    "luad_sc_full3_prepare_integrate.py",
    "luad_sc_full3_restore_obs_metadata.py",
    "luad_sc_full3_postprocess.py",
    "luad_sc_full3_finalize.py",
]

REVIEW_OMIT_TABLES = {
    "MASTER_CELL_METADATA.tsv.gz": "Full per-cell metadata remains in the complete results directory.",
    "SOURCE_SPECIFIC_UMAP_COORDINATES.tsv.gz": "Per-cell coordinates remain in the complete results directory and full H5ADs.",
    "COMMON_GENE_FEATURE_MAP.tsv": "Detailed feature map remains in the complete results directory; concise gene-universe audit is packaged.",
    "COMMON_PROTEIN_CODING_FEATURE_MAP.tsv": "Detailed feature map remains in the complete results directory; concise gene-universe audit is packaged.",
    "PATIENT_SAMPLE_CELL_MAPPING.tsv.gz": "Large per-cell mapping remains in the complete results directory.",
    "FROZEN_CNV_SCORE_CELL_VALUES.tsv.gz": "Per-cell frozen CNV values remain in the complete results directory and full H5AD.",
    "MALIGNANCY_CONFLICT_AUDIT.tsv": "Cell-level conflict rows remain in the complete results directory; conflict summary and QA are packaged.",
}


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest().upper()


def write_tsv(path: Path, rows: list[dict], columns: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, delimiter="\t", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def update_audit_text() -> None:
    summary_path = ROOT / "tables" / "ASSET_AUDIT_SUMMARY.json"
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    summary["source_rule"] = (
        "Exact common symbols unique within each source; KAP CELLxGENE feature_name is used because "
        "gene_symbol is sparse; KAP feature_type=protein_coding anchors the protein-coding universe; "
        "exact-match only, with duplicate symbols excluded and no alias inference or aggregation."
    )
    summary_path.write_text(json.dumps(summary, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")

    qa_path = ROOT / "INTEGRATION_QA_REPORT.md"
    qa = qa_path.read_text(encoding="utf-8")
    qa = qa.replace(
        "Shared gene mapping: exact, nonempty symbols unique within each source; KAP CELLxGENE `feature_name` + `feature_type=protein_coding` anchors biotype; common universe contains 17,226 genes. No duplicate symbols were arbitrarily aggregated.",
        "Shared gene mapping: exact, nonempty symbols unique within each source; KAP CELLxGENE `feature_name` is used because `gene_symbol` is sparse, and KAP `feature_type=protein_coding` anchors the protein-coding universe. The common universe contains 17,226 genes. Duplicate symbols were excluded rather than arbitrarily aggregated; no aliases were inferred."
    )
    if "## Final metadata-preservation repair" not in qa:
        qa += (
            "\n\n## Final metadata-preservation repair\n\n"
            "A final audit found that an intermediate inner join had omitted source-specific `obs` fields from the joint object. "
            "Before delivery, those fields were restored by exact namespaced cell ID from the prepared source objects; a field-level "
            "restoration audit is in `tables/OBS_METADATA_RESTORATION_AUDIT.tsv` and `tables/OBS_METADATA_RESTORATION_FIELD_AUDIT.tsv`. "
            "The reproducible integration script now uses an outer join for metadata, and the delivered joint object has the original "
            "source-specific fields retained (namespaced) alongside canonical fields. Input objects remain unchanged.\n"
        )
    qa_path.write_text(qa, encoding="utf-8")


def copy_scripts() -> None:
    dest = ROOT / "scripts"
    dest.mkdir(parents=True, exist_ok=True)
    missing = []
    for name in SCRIPT_NAMES:
        source = WORK / name
        if not source.is_file():
            missing.append(str(source))
            continue
        shutil.copy2(source, dest / name)
    if missing:
        raise FileNotFoundError("Missing reproducibility scripts: " + "; ".join(missing))
    (dest / "README.md").write_text(
        "# Reproducibility scripts\n\n"
        "Run through the fixed launcher `configured project Python launcher`; do not invoke a bare Python executable. "
        "The scripts reference the frozen source objects and this run directory. `luad_sc_full3_finalize.py` builds delivery "
        "manifests and a compact review package with PDFs, concise tables, and no H5AD, duplicate PNG, or large per-cell tables. "
        "The diagnostic-only metadata probe is intentionally not included.\n",
        encoding="utf-8",
    )


def build_input_manifest() -> None:
    rows = []
    for item in SOURCE_OBJECTS:
        p = item["path"]
        if not p.is_file():
            raise FileNotFoundError(f"Frozen source input missing: {p}")
        resolved = p.resolve(strict=True)
        rows.append({
            "dataset_id": item["dataset_id"],
            "logical_path_from_preflight": str(p),
            "resolved_path": str(resolved),
            "exists": "YES",
            "size_bytes": p.stat().st_size,
            "sha256": sha256_file(p),
            "expected_cells_from_task": item["cells"],
            "expected_patients_or_donors_from_task": item["patients_or_donors"],
            "access": "READ_ONLY",
        })
    write_tsv(
        ROOT / "INPUT_MANIFEST.tsv",
        rows,
        ["dataset_id", "logical_path_from_preflight", "resolved_path", "exists", "size_bytes", "sha256",
         "expected_cells_from_task", "expected_patients_or_donors_from_task", "access"],
    )


def write_docs() -> None:
    now = utc_now()
    (ROOT / "README.md").write_text(
        f"""# LUAD three-cohort full-cell reference

Run tag: `{TAG}` (directory tag fixed when work began); final delivery audit: {now}.

This is an exploratory joint cell atlas for GSE189357, GSE171145, and KAP241022. The complete AnnData objects remain in `objects/`; the compact review ZIP omits `.h5ad` files, duplicate 300 dpi PNG copies, and large per-cell tables. The full-resolution PDFs and concise audit/clinical/annotation tables are packaged; omitted assets remain in this complete results directory.

- Joint cells: 259,687; namespaced patients/donors: 35.
- Shared feature space: 17,226 exact common protein-coding genes.
- Main object: `objects/LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad`.
- Canonical metadata and audit tables: `tables/`; formal figures: `figures/`; reproducible scripts: `scripts/`.
- Status: `REFERENCE_STATUS = EXPLORATORY_REFERENCE_UNVALIDATED_FOR_CROSS_STUDY_INFERENCE`.

No Kpy scoring, 75-gene reanalysis, CellChat, CytoSig, spatial analysis, virtual perturbation, survival/outcome analysis, or new malignancy model was run. Existing frozen CNV values were reused descriptively; GI score was unavailable.
""",
        encoding="utf-8",
    )
    (ROOT / "METHODS.md").write_text(
        """# Methods and data handling

## Cohorts and read-only inputs

Three previously processed full-cell AnnData objects were read from the paths in `INPUT_MANIFEST.tsv`. Original inputs were not modified. Cell identities were namespaced by dataset; original cell, patient/donor, sample, pathology, histology, cell-type, and malignancy fields were retained. KAP has donor-level but no explicit sample ID; no synthetic sample ID was made.

## Common feature universe and expression

Feature matching was exact-symbol only. For KAP/CELLxGENE, `feature_name` was used because `gene_symbol` is sparse; `feature_type=protein_coding` defines the coding universe. Features had to map uniquely within each dataset. Duplicate symbols were excluded; no aliases or arbitrary aggregation were used. This yielded 17,226 common coding features. Existing normalized/log1p expression in the two STEP2A-R2 cohorts was reused. KAP integer raw counts were normalized to 10,000 and log1p transformed only in derived working copies; raw counts are retained in `layers/counts`.

## Joint low-dimensional integration

Scanpy batch-aware Seurat-flavor HVG selection (3,000, source as batch), PCA (30 components; `zero_center=False`; ARPACK; seed 20261019), Harmony by source dataset, 15-neighbor Euclidean graph, UMAP, and Leiden (resolution 0.4, igraph, seed 20261019) were used. Batch correction was restricted to the representation; it does not replace expression. Source-specific original UMAPs are preserved separately from the joint UMAP.

## Annotation and malignancy

Unified labels are crosswalks of frozen GSE labels and KAP author labels, informed by canonical markers, cluster markers, and source/patient coverage. They are reference annotations, not newly validated ground truth. Frozen malignant-positive labels were retained; unlisted cells remain unclassified. 2,068 frozen-positive/source-normal-epithelial conflicts remain unresolved. No inferCNV, CopyKAT, or TCfinder was rerun. Existing epithelial `cnv_score` was reused only; GI score was not available in the input observations.

## Statistics and limits

All plots and counts are descriptive. Silhouette summaries use a fixed 4,000-cell sample and are diagnostics, not acceptance thresholds. Cross-study equivalence and harmonized disease-stage effects are not established. GSE171145 invasion category is not available; KAP histology is not recoded to AIS/MIA/IAC. Patient-level statistics retain patient/donor structure. See `INTEGRATION_QA_REPORT.md` for QA and limitations.
""",
        encoding="utf-8",
    )
    (ROOT / "ENVIRONMENT.txt").write_text(
        "Fixed launcher: configured project Python launcher\n"
        "Python executable: configured project Python executable\n"
        "Python: 3.11.5\n"
        "anndata: 0.10.9\nscanpy: 1.11.5\nharmonypy: 0.10\nleidenalg: 0.10.2\nigraph: 0.11.8\n"
        "scipy: 1.15.3\nnumpy: 1.26.4\npandas: 2.3.3\nmatplotlib: 3.11.1\nseaborn: 0.13.2\n"
        "scikit-learn: 1.9.0\numap-learn: 0.5.12\n"
        "No packages were installed for this task.\n",
        encoding="utf-8",
    )
    (ROOT / "RUN_LOG.txt").write_text(
        f"LUAD-SC-REF01 run and finalization log\nRun directory tag: {TAG}\nFinal delivery audit: {now}\n\n"
        "1. Located and verified the three frozen source objects through the existing E: aliases; read-only access only.\n"
        "2. Audited cell/gene IDs, counts, normalization scales, clinical/pathology fields, labels, and frozen annotations.\n"
        "3. Constructed exact common protein-coding feature universe; excluded duplicate symbols without aggregation.\n"
        "4. Prepared derived objects, preserved counts, and ran batch-aware HVG/PCA/Harmony/neighbors/UMAP/Leiden.\n"
        "5. Restored original source-specific observation metadata into the integrated object after a QA-detected inner-join loss; "
        "patched the reproducibility script to use an outer join.\n"
        "6. Reused frozen positive-only malignancy labels and existing epithelial CNV values; did not rerun malignancy/CNV/GI models.\n"
        "7. Generated final metadata tables, template panel completeness, QA figures, and checks below.\n"
        "8. Building the lightweight review ZIP; `.h5ad` files are explicitly excluded.\n",
        encoding="utf-8",
    )
    (ROOT / "chatgpt_audit_packet.md").write_text(
        """# ChatGPT audit packet — LUAD-SC-REF01

## Decision context

The requested three-cohort exploratory joint reference was created from the frozen GSE189357, GSE171145, and KAP241022 full-cell assets. The reference is not yet validated for cross-study biological inference. Do not interpret Harmony mixing as proof of equivalence.

## Core facts

- 259,687 cells; 35 namespaced patients/donors.
- Shared exact common protein-coding universe: 17,226 features.
- GSE189357 retains AIS/MIA/IAC; GSE171145 invasion category is unavailable; KAP retains A/P, A/P + Solid, MP, Solid.
- KAP has no sample ID in its source object; donor-only metadata rows are retained without fabricated sample IDs.
- 2,068 frozen malignancy-positive/source-normal-epithelial conflicts remain unresolved; all other cells not in frozen positive-only assets remain unclassified.
- Frozen epithelial CNV score was reused. GI score unavailable; corresponding template panel is explicitly not computed.

## Review files

Start with `README.md`, `INTEGRATION_QA_REPORT.md`, `TEMPLATE_FIGURE_COMPLETENESS.tsv`, `FIGURE_MANIFEST.tsv`, `INPUT_MANIFEST.tsv`, `OUTPUT_MANIFEST.csv`, `SHA256SUMS.txt`, and `UPLOAD_PACKAGE_CONTENTS.tsv`. Clinical fields, source mappings, conflicts, markers, and dataset coverage are in `tables/`. The compact review ZIP includes all 20 formal PDF figures, concise clinical/annotation/statistics tables, QA, scripts, and path/checksum manifests. It omits H5ADs, duplicate 300 dpi PNG copies, and large per-cell metadata/coordinate/mapping tables; these remain in the full E: work directory.

## Explicitly not performed

No Kpy scoring, 75-gene analysis, CellChat, CytoSig, spatial analysis, survival/outcome analysis, virtual perturbation, or new inferCNV/CopyKAT/TCfinder classification. Await scientific review before any downstream work.
""",
        encoding="utf-8",
    )


def review_decision(path: Path, relative_path: str) -> tuple[bool, str]:
    if relative_path.startswith("objects/") or path.suffix.lower() == ".h5ad":
        return False, "Large AnnData objects remain only in the complete results directory."
    if relative_path.startswith("figures/") and path.suffix.lower() == ".png":
        return False, "Redundant 300 dpi PNG copy; its full PDF figure is packaged and PNG remains in the complete directory."
    if relative_path.startswith("tables/") and path.name in REVIEW_OMIT_TABLES:
        return False, REVIEW_OMIT_TABLES[path.name]
    return True, "Included in the compact review package."


def build_manifests_and_zip() -> dict:
    exclude_names = {"OUTPUT_MANIFEST.csv", "SHA256SUMS.txt", "UPLOAD_PACKAGE_CONTENTS.tsv"}
    initial_files = sorted(p for p in ROOT.rglob("*") if p.is_file() and p.name not in exclude_names)
    package_rows = []
    for path in initial_files:
        rel = path.relative_to(ROOT).as_posix()
        included, reason = review_decision(path, rel)
        package_rows.append({"relative_path": rel, "included_in_review_zip": "YES" if included else "NO", "reason": reason})
    package_rows.extend([
        {"relative_path": "UPLOAD_PACKAGE_CONTENTS.tsv", "included_in_review_zip": "YES", "reason": "This package inventory."},
        {"relative_path": "OUTPUT_MANIFEST.csv", "included_in_review_zip": "YES", "reason": "Delivery integrity manifest."},
        {"relative_path": "SHA256SUMS.txt", "included_in_review_zip": "YES", "reason": "Delivery integrity manifest."},
    ])
    write_tsv(ROOT / "UPLOAD_PACKAGE_CONTENTS.tsv", package_rows,
              ["relative_path", "included_in_review_zip", "reason"])

    files = sorted(p for p in ROOT.rglob("*") if p.is_file() and p.name not in {"OUTPUT_MANIFEST.csv", "SHA256SUMS.txt"})
    rows = []
    digest_map = {}
    for i, path in enumerate(files, 1):
        rel = path.relative_to(ROOT).as_posix()
        size = path.stat().st_size
        print(f"[hash {i}/{len(files)}] {rel} ({size} bytes)", flush=True)
        digest = sha256_file(path)
        digest_map[rel] = digest
        packaged, reason = review_decision(path, rel)
        rows.append({
            "relative_path": rel,
            "size_bytes": size,
            "sha256": digest,
            "upload_package_included": "YES" if packaged else "NO",
            "package_reason": reason,
            "category": rel.split("/", 1)[0] if "/" in rel else "root_document",
        })

    out_manifest = ROOT / "OUTPUT_MANIFEST.csv"
    with out_manifest.open("w", encoding="utf-8-sig", newline="") as handle:
        fields = ["relative_path", "size_bytes", "sha256", "upload_package_included", "package_reason", "category"]
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
        writer.writerow({
            "relative_path": "OUTPUT_MANIFEST.csv",
            "size_bytes": "SELF_SIZE_NOT_RECORDED",
            "sha256": "SELF_HASH_OMITTED",
            "upload_package_included": "YES",
            "package_reason": "Self-referential manifest row; its digest is listed in SHA256SUMS.txt.",
            "category": "root_document",
        })

    checksum_path = ROOT / "SHA256SUMS.txt"
    sums = [f"{digest}  {rel}" for rel, digest in sorted(digest_map.items())]
    sums.append(f"{sha256_file(out_manifest)}  OUTPUT_MANIFEST.csv")
    checksum_path.write_text("\n".join(sums) + "\n", encoding="utf-8")

    replace_existing = "--replace-existing-zip" in sys.argv[1:]
    if ZIP_PATH.exists() and not replace_existing:
        raise FileExistsError(f"Refusing to overwrite existing review ZIP: {ZIP_PATH}")
    ZIP_PATH.parent.mkdir(parents=True, exist_ok=True)
    tmp_zip = ZIP_PATH.with_name(ZIP_PATH.name + f".tmp_{os.getpid()}")
    if tmp_zip.exists():
        tmp_zip.unlink()
    entries = []
    with zipfile.ZipFile(tmp_zip, "w", compression=zipfile.ZIP_DEFLATED, compresslevel=6, allowZip64=True) as archive:
        for path in sorted(p for p in ROOT.rglob("*") if p.is_file()):
            rel = path.relative_to(ROOT).as_posix()
            include, _ = review_decision(path, rel)
            if not include:
                continue
            archive.write(path, arcname=rel)
            entries.append(rel)
    with zipfile.ZipFile(tmp_zip, "r") as archive:
        bad = archive.testzip()
        names = archive.namelist()
        if bad:
            raise RuntimeError(f"ZIP CRC failure at {bad}")
        if any(name.lower().endswith(".h5ad") for name in names):
            raise RuntimeError("Review ZIP contains a forbidden H5AD")
        if any(name.lower().endswith(".png") for name in names):
            raise RuntimeError("Compact review ZIP unexpectedly contains redundant PNG copies")
        if len([name for name in names if name.lower().endswith(".pdf")]) != 20:
            raise RuntimeError("Compact review ZIP does not contain the complete 20-PDF figure set")
        required_members = {"INPUT_MANIFEST.tsv", "OUTPUT_MANIFEST.csv", "SHA256SUMS.txt", "UPLOAD_PACKAGE_CONTENTS.tsv"}
        if not required_members.issubset(names):
            raise RuntimeError(f"Required manifests missing from review ZIP: {required_members - set(names)}")
    os.replace(tmp_zip, ZIP_PATH)
    return {
        "zip_path": str(ZIP_PATH),
        "zip_size_bytes": ZIP_PATH.stat().st_size,
        "zip_sha256": sha256_file(ZIP_PATH),
        "entry_count": len(entries),
        "figure_pdfs": 20,
        "png_files": 0,
        "h5ad_files": 0,
        "crc_test": "PASS",
    }


def main() -> None:
    if not ROOT.is_dir():
        raise FileNotFoundError(ROOT)
    # The namespaced source fields were restored after a QA finding; do not rerun integration.
    update_audit_text()
    copy_scripts()
    build_input_manifest()
    write_docs()
    # Check the major table and figure contracts before hashing and packaging.
    required = [
        ROOT / "tables" / "MASTER_CELL_METADATA.tsv.gz",
        ROOT / "tables" / "MASTER_PATIENT_CLINICAL_METADATA.tsv",
        ROOT / "tables" / "MASTER_SAMPLE_METADATA.tsv",
        ROOT / "tables" / "ANNOTATION_EVIDENCE.tsv",
        ROOT / "tables" / "MALIGNANCY_CONFLICT_AUDIT.tsv",
        ROOT / "tables" / "FIGURE_MANIFEST.tsv",
        ROOT / "tables" / "TEMPLATE_FIGURE_COMPLETENESS.tsv",
        ROOT / "objects" / "LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad",
    ]
    missing = [str(p) for p in required if not p.is_file()]
    if missing:
        raise FileNotFoundError("Required final outputs missing: " + "; ".join(missing))
    nfig = len(list((ROOT / "figures").glob("*.pdf")))
    if nfig != 20:
        raise RuntimeError(f"Expected 20 formal PDF figures, found {nfig}")
    receipt = build_manifests_and_zip()
    print(json.dumps(receipt, ensure_ascii=False, indent=2), flush=True)


if __name__ == "__main__":
    main()

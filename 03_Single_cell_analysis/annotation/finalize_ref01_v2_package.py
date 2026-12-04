from __future__ import annotations

import hashlib
import json
import os
import zipfile
from pathlib import Path

import pandas as pd

OUT = Path(os.environ["KPY_SC_V2_OUTPUT_ROOT"]).expanduser()
REVIEW_ROOT = Path(os.environ.get("KPY_SC_REVIEW_ROOT", str(OUT.parent))).expanduser()
ZIP_GLOB = "LUAD_SC_REF01_FINAL_252271_V2_*_UPLOAD_PACKAGE.zip"
ARCHIVE_ROOT = "LUAD_SC_REF01_FINAL_252271_V2"


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def main() -> None:
    matches = sorted(REVIEW_ROOT.glob(ZIP_GLOB))
    if len(matches) != 1:
        raise RuntimeError(f"Expected exactly one V2 review ZIP to refresh, found {len(matches)}: {matches}")
    target_zip = matches[0]
    package_files = [OUT / name for name in ["README.md", "METHODS.md", "REVIEW.md", "SOURCE_PACKAGE_PROVENANCE.md", "RUN_LOG.txt", "CONFIG.json", "scripts/build_ref01_v2_analysis_view.py", "scripts/probe_v2_umap_rounding.py", "scripts/finalize_ref01_v2_package.py"]]
    package_files += sorted(p for p in (OUT / "tables").glob("*") if p.name not in {"REVIEW_PACKAGE_CONTENTS.tsv", "V2_FROZEN_UMAP_COORDINATES.tsv.gz"})
    package_files += sorted(p for p in (OUT / "figures").glob("*") if p.name not in {"UMAP_L1_V2_252271.png", "UMAP_L2_V2_252271.png", "UMAP_L3_V2_252271.png"})
    if not all(p.is_file() for p in package_files):
        raise RuntimeError("One or more expected reviewer package files are missing")
    review_contents = pd.DataFrame([{"path": str(p.relative_to(OUT)), "bytes": p.stat().st_size, "sha256": sha256(p)} for p in package_files])
    review_contents.to_csv(OUT / "tables" / "REVIEW_PACKAGE_CONTENTS.tsv", sep="\t", index=False, encoding="utf-8")
    package_files.append(OUT / "tables" / "REVIEW_PACKAGE_CONTENTS.tsv")
    included = {str(p.resolve()) for p in package_files}
    output_rows = []
    for p in sorted(OUT.rglob("*")):
        if p.is_file() and p.name not in {"OUTPUT_MANIFEST.csv", "SHA256SUMS.txt"}:
            output_rows.append({"relative_path": str(p.relative_to(OUT)), "bytes": p.stat().st_size, "sha256": sha256(p), "included_in_review_zip": str(p.resolve()) in included})
    pd.DataFrame(output_rows).to_csv(OUT / "OUTPUT_MANIFEST.csv", index=False, encoding="utf-8")
    with (OUT / "SHA256SUMS.txt").open("w", encoding="utf-8", newline="\n") as f:
        for p in sorted(OUT.rglob("*")):
            if p.is_file() and p.name != "SHA256SUMS.txt":
                f.write(f"{sha256(p)}  {p.relative_to(OUT).as_posix()}\n")

    tmp_zip = target_zip.with_name(target_zip.name + ".tmp")
    if tmp_zip.exists():
        raise RuntimeError(f"Temporary archive already exists; refusing overwrite: {tmp_zip}")
    with zipfile.ZipFile(tmp_zip, "x", compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
        for path in package_files:
            zf.write(path, arcname=Path(ARCHIVE_ROOT) / path.relative_to(OUT))
    with zipfile.ZipFile(tmp_zip) as zf:
        bad = zf.testzip()
        names = zf.namelist()
        if bad is not None:
            tmp_zip.unlink(missing_ok=True)
            raise RuntimeError(f"Temporary review ZIP CRC failure: {bad}")
        forbidden = [n for n in names if n.lower().endswith(".h5ad") or "ANALYSIS_CELL_ANNOTATION_252271" in n or "KEEP_252271_CELL_IDS" in n]
        if forbidden:
            tmp_zip.unlink(missing_ok=True)
            raise RuntimeError(f"Review ZIP contains excluded large source payloads: {forbidden}")
    os.replace(tmp_zip, target_zip)
    print(json.dumps({"status": "PASS", "zip_path": str(target_zip), "zip_bytes": target_zip.stat().st_size, "zip_sha256": sha256(target_zip), "zip_entries": len(package_files), "zip_crc": "PASS", "h5ad_or_full_annotation_in_zip": False}, ensure_ascii=False))


if __name__ == "__main__":
    main()

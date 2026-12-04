"""Create true 90-mm reflowed S3E/S3F figures from frozen coordinate renders and tables.

This script does not run a docking engine or recompute any RMSD. It reads the
existing pose-render PNGs and frozen/recomputed result TSVs, then creates only
new compact-layout deliverables in Agent C's S3E and S3F directories.
"""

from __future__ import annotations

import csv
import hashlib
import math
import re
import textwrap
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.text import Text
from PIL import Image


ROOT = Path(r"external_data/KPY_SUPP_FIGS3_PLK4_VKO_STRUCTURAL_VALIDATION_20261108T133616Z")
E_DIR = ROOT / "05_S3E_NATIVE_REDOCKING"
F_DIR = ROOT / "06_S3F_INHIBITOR_DOCKING"
E_POSES = E_DIR / "S3E_POSE_FILES"
F_POSES = F_DIR / "S3F_POSE_FILES"
SEEDS = (20261105, 20261106, 20261107)
WIDTH_MM = 90.0

E_STEM = E_DIR / "S3E_native_redocking_compact_90mm"
F_STEM = F_DIR / "S3F_inhibitor_docking_compact_90mm"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "font.size": 5.1,
    "axes.linewidth": 0.35,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "svg.fonttype": "none",
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
})


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def required_file(path: Path) -> Path:
    if not path.is_file():
        raise FileNotFoundError(path)
    return path


def mm_box(x: float, y: float, width: float, height: float, fig_height: float) -> list[float]:
    return [x / WIDTH_MM, y / fig_height, width / WIDTH_MM, height / fig_height]


def add_coordinate_image(fig: plt.Figure, path: Path, x: float, y: float,
                         width: float, height: float, fig_height: float) -> None:
    ax = fig.add_axes(mm_box(x, y, width, height, fig_height))
    with Image.open(path) as image:
        ax.imshow(image.convert("RGB"), interpolation="lanczos")
    ax.set_axis_off()


def wrap_caption(text: str, width: int) -> str:
    # Line breaks are layout-only; all caption wording remains unchanged.
    return "\n".join(textwrap.wrap(text, width=width, break_long_words=False,
                                  break_on_hyphens=False))


def text_min_pt(fig: plt.Figure) -> float:
    sizes = [float(item.get_fontsize()) for item in fig.findobj(match=Text)
             if item.get_text().strip()]
    if not sizes:
        raise RuntimeError("No figure text found for minimum-font QA")
    minimum = min(sizes)
    if minimum < 5.0:
        raise RuntimeError(f"Text smaller than 5 pt found: {minimum}")
    return minimum


def media_box_mm(pdf_path: Path) -> tuple[float, float]:
    data = pdf_path.read_bytes()
    match = re.search(rb"/MediaBox\s*\[\s*0(?:\.0+)?\s+0(?:\.0+)?\s+([0-9.]+)\s+([0-9.]+)", data)
    if not match:
        raise RuntimeError(f"Could not read PDF MediaBox: {pdf_path}")
    width_pt, height_pt = (float(match.group(1)), float(match.group(2)))
    return width_pt * 25.4 / 72.0, height_pt * 25.4 / 72.0


def export_and_qa(fig: plt.Figure, stem: Path, fig_height_mm: float,
                  source_hashes: dict[str, str], qa_path: Path, panel_name: str,
                  layout_description: str, qa_notes: list[str]) -> dict:
    paths = {ext: stem.with_suffix(f".{ext}") for ext in ("pdf", "png", "svg", "tiff")}
    preview = stem.with_name(stem.name + "_actual_size_QA.png")
    for output in (*paths.values(), preview, qa_path):
        if output.exists():
            raise FileExistsError(f"Refusing to overwrite existing compact output: {output}")

    minimum_font = text_min_pt(fig)
    # Fixed physical canvas: no tight bounding-box crop or post-export resizing.
    fig.savefig(paths["svg"], format="svg", facecolor="white")
    fig.savefig(paths["pdf"], format="pdf", facecolor="white")
    fig.savefig(paths["png"], format="png", dpi=600, facecolor="white")
    fig.savefig(paths["tiff"], format="tiff", dpi=600, facecolor="white",
                pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(preview, format="png", dpi=96, facecolor="white")
    plt.close(fig)

    pdf_width, pdf_height = media_box_mm(paths["pdf"])
    if abs(pdf_width - WIDTH_MM) > 0.1:
        raise RuntimeError(f"PDF width is {pdf_width:.3f} mm, not 90 mm")
    with Image.open(paths["png"]) as png:
        png_size = png.size
        png_dpi = png.info.get("dpi", ())
    with Image.open(paths["tiff"]) as tiff:
        tiff_size = tiff.size
        tiff_dpi = tuple(round(float(value), 1) for value in tiff.info.get("dpi", ()))
    with Image.open(preview) as qa_png:
        preview_size = qa_png.size
        preview_dpi = qa_png.info.get("dpi", ())
    svg_text = paths["svg"].read_text(encoding="utf-8")
    if len(tiff_dpi) != 2 or any(abs(value - 600.0) > 1.0 for value in tiff_dpi):
        raise RuntimeError(f"TIFF resolution is not 600 dpi: {tiff_dpi}")
    if '<text' not in svg_text or "font-family" not in svg_text:
        raise RuntimeError("SVG does not retain editable text")
    if not paths["pdf"].read_bytes().startswith(b"%PDF-"):
        raise RuntimeError("PDF header validation failed")

    rows = [
        f"# {panel_name} compact 90-mm QA",
        "",
        "Status: PASS — compact reflow exported and checked at its fixed physical canvas.",
        "",
        f"- Layout: {layout_description}",
        f"- Physical page: {pdf_width:.3f} mm wide × {pdf_height:.3f} mm high (PDF MediaBox; target width 90.0 mm).",
        f"- Smallest text element: {minimum_font:.2f} pt; minimum requirement: 5.00 pt.",
        f"- PNG: {png_size[0]} × {png_size[1]} px; embedded resolution: {png_dpi} dpi.",
        f"- TIFF: {tiff_size[0]} × {tiff_size[1]} px; embedded resolution: {tiff_dpi} dpi (600-dpi requirement PASS).",
        f"- Actual-size QA preview: {preview_size[0]} × {preview_size[1]} px at {preview_dpi} dpi (90 mm corresponds to approximately 340 px at 96 dpi).",
        "- PDF signature valid; SVG text remains editable; no crop-to-tight or post-export scaling was applied.",
        "- Coordinate images are the existing pose renders; numeric values and annotation wording are unchanged.",
        *[f"- {note}" for note in qa_notes],
        "",
        "## Export files",
        "",
        *[f"- `{path.name}` — SHA-256 `{sha256(path)}`" for path in paths.values()],
        f"- `{preview.name}` — SHA-256 `{sha256(preview)}`",
        "",
        "## Read-only inputs and SHA-256",
        "",
        *[f"- `{name}` — `{value}`" for name, value in sorted(source_hashes.items())],
        "",
    ]
    qa_path.write_text("\n".join(rows), encoding="utf-8")
    return {
        "pdf_width_mm": pdf_width, "pdf_height_mm": pdf_height,
        "minimum_font_pt": minimum_font, "png_pixels": png_size,
        "tiff_pixels": tiff_size, "tiff_dpi": tiff_dpi,
        "preview_pixels": preview_size,
    }


def render_s3e() -> dict:
    summary_path = required_file(E_DIR / "S3E_seed_summary_recomputed.tsv")
    rows = read_tsv(summary_path)
    summary = {int(row["seed"]): row for row in rows}
    images = {seed: required_file(E_POSES / f"S3E_seed_{seed}_mode1.png") for seed in SEEDS}
    source_hashes = {summary_path.name: sha256(summary_path)}
    source_hashes.update({path.name: sha256(path) for path in images.values()})

    width, height = WIDTH_MM / 25.4, 166.0 / 25.4
    fig = plt.figure(figsize=(width, height), facecolor="white")
    fig.text(0.5, 161.0 / 166.0,
             "S3E | Native-ligand pose recovery in the deposited 9Y9N coordinate model",
             ha="center", va="center", fontsize=6.1, weight="bold")

    row_bottoms = {20261105: 116.0, 20261106: 76.0, 20261107: 36.0}
    for seed in SEEDS:
        row = summary[seed]
        bottom = row_bottoms[seed]
        image_path = images[seed]
        add_coordinate_image(fig, image_path, 4.5, bottom, 45.6, 38.0, 166.0)
        x = 52.5 / WIDTH_MM
        fig.text(x, (bottom + 34.2) / 166.0, f"Seed {seed} | Vina mode 1",
                 ha="left", va="center", fontsize=5.35, weight="bold")
        fig.text(x, (bottom + 28.4) / 166.0, "Mode-1 Vina score (kcal/mol)",
                 ha="left", va="center", fontsize=5.1)
        fig.text(x, (bottom + 24.5) / 166.0,
                 f"{float(row['mode1_vina_score_kcal_mol']):.3f}",
                 ha="left", va="center", fontsize=5.1)
        fig.text(x, (bottom + 19.5) / 166.0, "Symmetry-aware RMSD (Å)",
                 ha="left", va="center", fontsize=5.1)
        fig.text(x, (bottom + 15.6) / 166.0,
                 f"{float(row['mode1_symmetry_aware_RMSD_A']):.3f}",
                 ha="left", va="center", fontsize=5.1)
        fig.text(x, (bottom + 9.6) / 166.0,
                 f"Ranked / saved modes: {row['ranked_modes_in_stdout']} / {row['saved_pose_count']}",
                 ha="left", va="center", fontsize=5.1)
        fig.text(x, (bottom + 4.7) / 166.0,
                 f"≤2.0 Å gate: {'PASS' if row['mode1_gate_le_2A'].lower() == 'true' else 'FAIL'}",
                 ha="left", va="center", fontsize=5.1, color="#18794E", weight="bold")

    s3e_notes = [
        "Grey sticks: deposited A1CTV reference; color: the indicated seed’s saved mode-1 pose. Each seed is rendered separately in the same receptor frame.",
        "9Y9N: 1.81 Å X-ray structure. Activation-loop residues 165–188 are unresolved; construct Asp170 differs from UniProt Thr170 and has no modeled atoms.",
        "Vina scores are stored scoring outputs. This redocking repeatability check does not establish candidate binding, affinity, potency, or wild-type receptor behavior.",
        "35 heavy atoms; 72 connectivity graph mappings (count matches frozen stereo-aware enumeration); no coordinate alignment. All saved modes are reported in the pose-level table.",
    ]
    footer_y = (29.0, 23.0, 17.0, 11.0)
    for note, y in zip(s3e_notes, footer_y):
        fig.text(0.045, y / 166.0, wrap_caption(note, 88), ha="left", va="top",
                 fontsize=5.05, color="#7A3E00" if note.startswith("9Y9N:") else "#303840")

    qa = E_DIR / "S3E_native_redocking_compact_90mm_QA.md"
    result = export_and_qa(
        fig, E_STEM, 166.0, source_hashes, qa, "S3E",
        "three seed rows; each coordinate-rendered pose sits beside its unchanged score/RMSD/mode-count summary",
        ["All three fixed seeds are shown; pose renders derive from the saved coordinate-based PyMOL PNGs.",
         "The existing full-size S3E exports remain untouched."],
    )
    return result


def render_s3f() -> dict:
    results_path = required_file(F_DIR / "S3F_SOURCE_BASED_RESULTS.tsv")
    rows = read_tsv(results_path)
    if any(row["data_authority"] != "FROZEN_SOURCE_TABLES_ONLY" or
           row["independent_recalculation_used_for_conclusion"].lower() != "no" for row in rows):
        raise RuntimeError("S3F compact view requires frozen-source-only result rows")
    source_rows: dict[str, list[dict[str, str]]] = {}
    score_by_seed: dict[str, dict[int, float]] = {}
    for row in rows:
        compound = row["compound"]
        source_rows.setdefault(compound, []).append(row)
        score_by_seed.setdefault(compound, {})[int(row["seed_a"])] = float(row["mode1_score_a_kcal_mol"])
        score_by_seed[compound][int(row["seed_b"])] = float(row["mode1_score_b_kcal_mol"])
    compound_order = ("CFI-400945", "RG-1530")
    cid = {"CFI-400945": "58486178", "RG-1530": "135398512"}
    image_paths: dict[tuple[str, int], Path] = {}
    for compound in compound_order:
        if compound not in source_rows or set(score_by_seed[compound]) != set(SEEDS):
            raise RuntimeError(f"Frozen result source is missing compound/seed values: {compound}")
        tag = "CFI_400945_CID58486178" if compound == "CFI-400945" else "RG_1530_CID135398512"
        for seed in SEEDS:
            image_paths[(compound, seed)] = required_file(
                F_POSES / f"S3F_{tag}_seed_{seed}_mode1.png")

    source_hashes = {results_path.name: sha256(results_path)}
    source_hashes.update({path.name: sha256(path) for path in image_paths.values()})
    width, height = WIDTH_MM / 25.4, 218.0 / 25.4
    fig = plt.figure(figsize=(width, height), facecolor="white")
    fig.text(0.5, 213.0 / 218.0,
             "S3F | Saved inhibitor-docking poses across every fixed seed",
             ha="center", va="center", fontsize=6.1, weight="bold")
    fig.text(24.0 / WIDTH_MM, 205.0 / 218.0, "CFI-400945 (CID 58486178)",
             ha="center", va="center", fontsize=5.45, weight="bold")
    fig.text(66.0 / WIDTH_MM, 205.0 / 218.0, "RG-1530 (CID 135398512)",
             ha="center", va="center", fontsize=5.45, weight="bold")

    row_bottoms = {20261105: 91.0, 20261106: 129.0, 20261107: 167.0}
    for seed in SEEDS:
        bottom = row_bottoms[seed]
        for compound, x in ((compound_order[0], 4.5), (compound_order[1], 46.5)):
            value = score_by_seed[compound][seed]
            fig.text((x + 19.5) / WIDTH_MM, (bottom + 34.0) / 218.0,
                     f"Seed {seed} | mode 1 score {value:.3f}",
                     ha="center", va="center", fontsize=5.0, weight="bold")
            add_coordinate_image(fig, image_paths[(compound, seed)], x, bottom, 39.0, 32.5, 218.0)

    # Compact summary keeps the original table's labels, numbers, and seed order.
    summary_y = {"CFI-400945": 84.0, "RG-1530": 67.0}
    for compound in compound_order:
        items = source_rows[compound]
        first = items[0]
        counts = first["saved_pose_counts_by_seed"]
        pair_values = [float(row["mode1_symmetry_aware_fixed_frame_RMSD_A"])
                       for row in sorted(items, key=lambda row: (int(row["seed_a"]), int(row["seed_b"]))) ]
        y = summary_y[compound]
        x = 4.5 / WIDTH_MM
        fig.text(x, y / 218.0, f"{compound} (CID {cid[compound]})",
                 ha="left", va="center", fontsize=5.25, weight="bold")
        fig.text(x, (y - 3.1) / 218.0,
                 f"Mode-1 score mean ± SD (kcal/mol): {float(first['mode1_score_mean_kcal_mol']):.3f} ± {float(first['mode1_score_sd_kcal_mol']):.3f}",
                 ha="left", va="center", fontsize=5.05)
        fig.text(x, (y - 6.1) / 218.0, f"Saved poses by seed: {counts.replace(';', '; ')}",
                 ha="left", va="center", fontsize=5.05)
        fig.text(x, (y - 9.1) / 218.0,
                 "Mode-1 pair RMSD (05–06 / 05–07 / 06–07 Å): " + " / ".join(f"{value:.3f}" for value in pair_values),
                 ha="left", va="center", fontsize=5.05)
        fig.text(x, (y - 12.1) / 218.0,
                 f"Largest ≤2 Å cluster: {first['largest_complete_link_cluster_seed_count']}/3 seeds",
                 ha="left", va="center", fontsize=5.05)

    s3f_notes = [
        "Every cell shows that compound’s saved mode-1 pose for the indicated seed; grey A1CTV is a site locator. All stored modes and scores are included in the pose-level table.",
        "CFI-400945: all three mode-1 pairs are within 2 Å. RG-1530: seeds 20261105/06 cluster; 20261107 is distinct. No seed or pose was omitted.",
        "All candidate poses are predictions on the deposited 9Y9N model. Vina scores and pose repeatability do not establish binding, affinity, potency, selectivity, or efficacy.",
        "9Y9N is 1.81 Å; activation-loop residues 165–188 are unresolved; construct Asp170 differs from UniProt Thr170 and is not modeled.",
        "REVIEW_REQUIRED: frozen source symmetry values are displayed; independent CFI 20261105–06 symmetry reconciliation failed (identity fixed-frame 0.7700 Å; frozen symmetry-aware 0.0957 Å). Independent symmetry values are excluded from conclusions.",
    ]
    note_ys = (49.0, 42.0, 35.0, 28.0, 21.0)
    for note, y in zip(s3f_notes, note_ys):
        fig.text(0.045, y / 218.0, wrap_caption(note, 90), ha="left", va="top",
                 fontsize=5.0, color="#9B2C2C" if note.startswith("REVIEW_REQUIRED") else
                 ("#7A3E00" if note.startswith("9Y9N is") else "#303840"),
                 weight="bold" if note.startswith("REVIEW_REQUIRED") else "normal")

    qa = F_DIR / "S3F_inhibitor_docking_compact_90mm_QA.md"
    result = export_and_qa(
        fig, F_STEM, 218.0, source_hashes, qa, "S3F",
        "compound × seed reflow: the two compounds occupy separate columns and the three fixed seeds are stacked as rows",
        ["All six existing coordinate-derived mode-1 pose renders are included.",
         "The red REVIEW_REQUIRED symmetry-RMSD reconciliation warning remains prominent and unchanged.",
         "All 117 saved pose scores and frozen source tables remain available in the existing pose-level/source files; this compact panel uses frozen source numeric authority only.",
         "The existing full-size S3F exports and independent mismatch record remain untouched."],
    )
    return result


def main() -> None:
    print("Creating new 90-mm S3E/S3F reflow exports from existing coordinates and source values.", flush=True)
    e_result = render_s3e()
    print(f"S3E compact exports PASS: {e_result}", flush=True)
    f_result = render_s3f()
    print(f"S3F compact exports PASS: {f_result}", flush=True)
    print("COMPLETE: no docking or RMSD recalculation was run; originals were preserved.", flush=True)


if __name__ == "__main__":
    main()

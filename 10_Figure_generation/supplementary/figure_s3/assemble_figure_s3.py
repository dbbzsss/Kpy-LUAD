from __future__ import annotations

import copy
import hashlib
import re
import xml.etree.ElementTree as ET
from pathlib import Path

from PIL import Image
from pypdf import PageObject, PdfReader, PdfWriter, Transformation


WORK = Path(r"external_data/KPY_SUPP_FIGS3_PLK4_VKO_STRUCTURAL_VALIDATION_20261108T133616Z")
PANEL_DIRS = {
    "S3A": WORK / "01_S3A_NETWORK_PERTURBATION",
    "S3B": WORK / "02_S3B_KPY313_ENRICHMENT",
    "S3C": WORK / "03_S3C_HIGH_LOW",
    "S3D": WORK / "04_S3D_FUNCTION_CONTROLS",
    "S3E": WORK / "05_S3E_NATIVE_REDOCKING",
    "S3F": WORK / "06_S3F_INHIBITOR_DOCKING",
}
OUT = WORK / "07_FINAL_FIGURE"
OUT.mkdir(parents=True, exist_ok=True)
MM_TO_PT = 72.0 / 25.4
DPI = 600
PAGE_WIDTH_MM = 183.0
MARGIN_MM = 1.2
GAP_X_MM = 0.6
GAP_Y_MM = 2.4
COL_WIDTH_MM = (PAGE_WIDTH_MM - 2 * MARGIN_MM - GAP_X_MM) / 2

PANEL_PATTERNS = {
    "S3A": "*S3A*network_perturbation",
    "S3B": "*S3B*KPY313_enrichment",
    "S3C": "*S3C*high_low",
    "S3D": "S3D_function_controls",
    "S3E": "*S3E*native_redocking",
    "S3F": "*S3F*inhibitor_docking",
}
COMPACT_PATTERNS = {
    "S3A": "*S3A*network_perturbation_90mm",
    "S3B": "*S3B*KPY313_enrichment_90mm",
    "S3C": "*S3C*high_low_90mm",
    "S3E": "*S3E*native_redocking_compact_90mm",
    "S3F": "*S3F*inhibitor_docking_compact_90mm",
}


def pick(directory: Path, panel: str, suffix: str) -> Path:
    # Dense A/B/C/E/F panels must have separately reflowed single-column
    # exports. Fail closed if one is absent; never silently shrink a master.
    compact = directory / "COMPACT"
    if panel in {"S3A", "S3B", "S3C", "S3E", "S3F"}:
        pattern = COMPACT_PATTERNS[panel] + suffix
        matches = []
        if compact.exists():
            matches.extend(p for p in compact.glob(pattern) if p.is_file())
        # S3E/S3F compact files are stored directly in their panel directories;
        # A/B/C exports are stored under COMPACT. Exact basenames avoid QA previews.
        matches.extend(p for p in directory.glob(pattern) if p.is_file())
        matches = sorted(set(matches))
        if len(matches) == 1:
            return matches[0]
        if len(matches) > 1:
            raise FileNotFoundError(f"Expected one compact {suffix} for {panel} in {compact}; got {[str(p) for p in matches]}")
        raise FileNotFoundError(f"Required compact {suffix} matching {pattern} missing for {panel}")
    matches = sorted(p for p in directory.glob(PANEL_PATTERNS[panel] + suffix) if p.is_file())
    if len(matches) != 1:
        raise FileNotFoundError(f"Expected one {suffix} for {panel} in {directory}; got {[str(p) for p in matches]}")
    return matches[0]


def sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest().upper()


def panel_metrics(panel: str, target_width_mm: float) -> dict:
    pdf_path = pick(PANEL_DIRS[panel], panel, ".pdf")
    png_path = pick(PANEL_DIRS[panel], panel, ".png")
    svg_path = pick(PANEL_DIRS[panel], panel, ".svg")
    reader = PdfReader(str(pdf_path))
    if len(reader.pages) != 1:
        raise ValueError(f"{panel} panel PDF has {len(reader.pages)} pages, expected one")
    page = reader.pages[0]
    width_pt = float(page.mediabox.width)
    height_pt = float(page.mediabox.height)
    scale = target_width_mm * MM_TO_PT / width_pt
    height_mm = height_pt * scale / MM_TO_PT
    png = Image.open(png_path)
    svg_root = ET.parse(svg_path).getroot()
    viewbox = svg_root.attrib.get("viewBox")
    if not viewbox:
        raise ValueError(f"{panel} SVG has no viewBox: {svg_path}")
    return {
        "panel": panel,
        "pdf": pdf_path,
        "png": png_path,
        "svg": svg_path,
        "pdf_width_pt": width_pt,
        "pdf_height_pt": height_pt,
        "png_size": png.size,
        "svg_viewbox": viewbox,
        "scale": scale,
        "width_mm": target_width_mm,
        "height_mm": height_mm,
    }


def svg_prefix_ids(root: ET.Element, prefix: str) -> None:
    id_map: dict[str, str] = {}
    for elem in root.iter():
        old_id = elem.attrib.get("id")
        if old_id:
            id_map[old_id] = prefix + old_id
    for elem in root.iter():
        for key, value in list(elem.attrib.items()):
            if key == "id" and value in id_map:
                elem.attrib[key] = id_map[value]
                continue
            for old, new in id_map.items():
                value = value.replace(f"url(#{old})", f"url(#{new})")
                if value == f"#{old}" and key.endswith("href"):
                    value = f"#{new}"
            elem.attrib[key] = value
        if elem.text:
            for old, new in id_map.items():
                elem.text = elem.text.replace(f"url(#{old})", f"url(#{new})")


def create_svg(metrics: dict[str, dict], page_height_mm: float, boxes: dict[str, tuple[float, float, float, float]]) -> None:
    ns = "http://www.w3.org/2000/svg"
    ET.register_namespace("", ns)
    root = ET.Element(
        f"{{{ns}}}svg",
        {
            "width": f"{PAGE_WIDTH_MM}mm",
            "height": f"{page_height_mm:.3f}mm",
            "viewBox": f"0 0 {PAGE_WIDTH_MM:.3f} {page_height_mm:.3f}",
            "version": "1.1",
        },
    )
    ET.SubElement(root, f"{{{ns}}}rect", {"x": "0", "y": "0", "width": str(PAGE_WIDTH_MM), "height": f"{page_height_mm:.3f}", "fill": "white"})
    for idx, panel in enumerate(("S3A", "S3B", "S3C", "S3D", "S3E", "S3F")):
        info = metrics[panel]
        x, y, width_mm, height_mm = boxes[panel]
        source_root = ET.parse(info["svg"]).getroot()
        svg_prefix_ids(source_root, f"{panel.lower()}_")
        nested = ET.SubElement(
            root,
            f"{{{ns}}}svg",
            {
                "x": f"{x:.3f}mm",
                "y": f"{y:.3f}mm",
                "width": f"{width_mm:.3f}mm",
                "height": f"{height_mm:.3f}mm",
                "viewBox": info["svg_viewbox"],
                "preserveAspectRatio": "xMidYMid meet",
                "overflow": "hidden",
            },
        )
        for child in list(source_root):
            nested.append(copy.deepcopy(child))
    ET.ElementTree(root).write(OUT / "FIGURE_S3_FINAL.svg", encoding="utf-8", xml_declaration=True)


def main() -> None:
    # A–F are placed in a regular two-column × three-row layout. Dense panels
    # must have explicitly reflowed 90-mm exports before they enter a column.
    metrics = {
        "S3A": panel_metrics("S3A", COL_WIDTH_MM),
        "S3B": panel_metrics("S3B", COL_WIDTH_MM),
        "S3C": panel_metrics("S3C", COL_WIDTH_MM),
        "S3D": panel_metrics("S3D", COL_WIDTH_MM),
        "S3E": panel_metrics("S3E", COL_WIDTH_MM),
        "S3F": panel_metrics("S3F", COL_WIDTH_MM),
    }
    row_heights = [
        max(metrics["S3A"]["height_mm"], metrics["S3B"]["height_mm"]),
        max(metrics["S3C"]["height_mm"], metrics["S3D"]["height_mm"]),
        max(metrics["S3E"]["height_mm"], metrics["S3F"]["height_mm"]),
    ]
    page_height = 2 * MARGIN_MM + sum(row_heights) + 2 * GAP_Y_MM

    boxes: dict[str, tuple[float, float, float, float]] = {}
    x_left = MARGIN_MM
    x_right = MARGIN_MM + COL_WIDTH_MM + GAP_X_MM
    rows = (("S3A", "S3B"), ("S3C", "S3D"), ("S3E", "S3F"))
    y_top = MARGIN_MM
    for row_idx, (left_panel, right_panel) in enumerate(rows):
        row_h = row_heights[row_idx]
        for panel, x in ((left_panel, x_left), (right_panel, x_right)):
            h = metrics[panel]["height_mm"]
            boxes[panel] = (x, y_top + (row_h - h) / 2, COL_WIDTH_MM, h)
        y_top += row_h + GAP_Y_MM

    page = PageObject.create_blank_page(width=PAGE_WIDTH_MM * MM_TO_PT, height=page_height * MM_TO_PT)
    writer = PdfWriter()
    for panel in ("S3A", "S3B", "S3C", "S3D", "S3E", "S3F"):
        info = metrics[panel]
        src = PdfReader(str(info["pdf"])).pages[0]
        x_mm, top_mm, width_mm, height_mm = boxes[panel]
        x_pt = x_mm * MM_TO_PT
        y_pt = (page_height - top_mm - height_mm) * MM_TO_PT
        ctm = Transformation(ctm=(info["scale"], 0, 0, info["scale"], x_pt, y_pt))
        page.merge_transformed_page(src, ctm)
    writer.add_page(page)
    with (OUT / "FIGURE_S3_FINAL.pdf").open("wb") as f:
        writer.write(f)

    create_svg(metrics, page_height, boxes)

    canvas_w_px = round(PAGE_WIDTH_MM / 25.4 * DPI)
    canvas_h_px = round(page_height / 25.4 * DPI)
    canvas = Image.new("RGB", (canvas_w_px, canvas_h_px), "white")
    for panel in ("S3A", "S3B", "S3C", "S3D", "S3E", "S3F"):
        info = metrics[panel]
        x_mm, top_mm, width_mm, height_mm = boxes[panel]
        target = (round(width_mm / 25.4 * DPI), round(height_mm / 25.4 * DPI))
        image = Image.open(info["png"]).convert("RGB").resize(target, Image.Resampling.LANCZOS)
        canvas.paste(image, (round(x_mm / 25.4 * DPI), round(top_mm / 25.4 * DPI)))
    canvas.save(OUT / "FIGURE_S3_FINAL.png", dpi=(DPI, DPI), optimize=True)
    canvas.save(OUT / "FIGURE_S3_FINAL.tiff", dpi=(DPI, DPI), compression="tiff_lzw")
    canvas.thumbnail((1800, 2600), Image.Resampling.LANCZOS)
    canvas.save(OUT / "FIGURE_S3_PREVIEW.png", optimize=True)

    # Traceable assembly ledger: exact source panel file, hash, native size,
    # placed physical size and final coordinates.
    ledger = ["panel\tinput_pdf\tinput_pdf_sha256\tinput_png\tinput_svg\tplaced_x_mm\tplaced_y_top_mm\tplaced_width_mm\tplaced_height_mm\tlinear_scale"]
    for panel in ("S3A", "S3B", "S3C", "S3D", "S3E", "S3F"):
        info = metrics[panel]
        x, y, w, h = boxes[panel]
        ledger.append(f"{panel}\t{info['pdf']}\t{sha256(info['pdf'])}\t{info['png']}\t{info['svg']}\t{x:.3f}\t{y:.3f}\t{w:.3f}\t{h:.3f}\t{info['scale']:.6f}")
    (OUT / "PANEL_SOURCE_MANIFEST.tsv").write_text("\n".join(ledger) + "\n", encoding="utf-8")
    layout = [
        "# Figure S3 composite layout",
        "",
        f"- Canvas: {PAGE_WIDTH_MM:.1f} mm wide × {page_height:.1f} mm tall.",
        "- Three rows × two columns: S3A/S3B; S3C/S3D; S3E/S3F.",
        "- Dense panels use explicitly reflowed 90-mm COMPACT exports; source masters remain alongside them.",
        "- PDF is assembled from panel PDF pages; SVG embeds panel SVG content; PNG/TIFF are 600-dpi raster composite.",
        "- Each source PDF is scaled only to its assigned physical width, preserving aspect ratio.",
        "",
        "## Placement (mm; y measured from top)",
        "",
        "| Panel | x | y | width | height |",
        "|---|---:|---:|---:|---:|",
    ]
    for panel in ("S3A", "S3B", "S3C", "S3D", "S3E", "S3F"):
        x, y, w, h = boxes[panel]
        layout.append(f"| {panel} | {x:.3f} | {y:.3f} | {w:.3f} | {h:.3f} |")
    (OUT / "LAYOUT_NOTES.md").write_text("\n".join(layout) + "\n", encoding="utf-8")

    print(f"Page: {PAGE_WIDTH_MM:.1f} x {page_height:.1f} mm; raster: {canvas_w_px} x {canvas_h_px}px at {DPI} dpi")
    for panel, box in boxes.items():
        print(panel, box)


if __name__ == "__main__":
    main()

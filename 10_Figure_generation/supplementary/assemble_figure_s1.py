"""Assemble the frozen S1A-S1C vector panels into a single Figure S1."""

from __future__ import annotations

import base64
from pathlib import Path

import fitz
from PIL import Image


ROOT = Path(r"external_data/KPY_SUPP_FIGS1_SPATIAL_METABOLIC_EXTENSION_20261108T041533Z")
OUT = ROOT / "04_FINAL_FIGURE"
OUT.mkdir(parents=True, exist_ok=True)
PANELS = [
    ("S1A", ROOT / "01_S1A_SPATIAL_DISTANCE" / "FIGURE_S1A_SIGNED_SPATIAL_DISTANCE"),
    ("S1B", ROOT / "02_S1B_SCFEA_SPATIAL" / "FIGURE_S1B_SCFEA_spatial_flux"),
    ("S1C", ROOT / "03_S1C_FLUX_DISTANCE" / "FIGURE_S1C_flux_by_tumor_boundary_distance"),
]
TARGET_WIDTH_MM = 183.0
GAP_MM = 3.0
PT_PER_MM = 72.0 / 25.4
TARGET_WIDTH_PT = TARGET_WIDTH_MM * PT_PER_MM
GAP_PT = GAP_MM * PT_PER_MM


def main() -> None:
    panels = []
    for label, stem in PANELS:
        pdf_path = stem.with_suffix(".pdf")
        svg_path = stem.with_suffix(".svg")
        if not pdf_path.is_file() or not svg_path.is_file():
            raise FileNotFoundError(f"Missing vector panel for {label}: {pdf_path} / {svg_path}")
        source = fitz.open(pdf_path)
        if source.page_count != 1:
            raise ValueError(f"{label} must be a single-page PDF")
        rect = source[0].rect
        panel_height_pt = TARGET_WIDTH_PT * rect.height / rect.width
        panels.append((label, stem, source, rect, panel_height_pt))

    total_height_pt = sum(p[4] for p in panels) + GAP_PT * (len(panels) - 1)
    doc = fitz.open()
    page = doc.new_page(width=TARGET_WIDTH_PT, height=total_height_pt)
    page.draw_rect(page.rect, color=None, fill=(1, 1, 1), overlay=True)
    y = 0.0
    for label, stem, source, rect, panel_height_pt in panels:
        target = fitz.Rect(0, y, TARGET_WIDTH_PT, y + panel_height_pt)
        page.show_pdf_page(target, source, 0, keep_proportion=True, overlay=True)
        y += panel_height_pt + GAP_PT
    page.set_rotation(0)
    doc.set_metadata({
        "title": "KPY-LUAD Supplementary Figure S1: spatial metabolic heterogeneity",
        "author": "KPY-LUAD project",
        "subject": "Frozen S1A-S1C panels; descriptive spatial analyses",
        "keywords": "LUAD, spatial transcriptomics, scFEA, signed distance",
    })
    pdf_out = OUT / "FIGURE_S1_FINAL.pdf"
    doc.save(pdf_out, garbage=4, deflate=True)
    doc.close()

    # Keep the SVG vector-native by embedding each original SVG as an SVG image.
    svg_parts = [
        '<?xml version="1.0" encoding="UTF-8"?>',
        f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" width="{TARGET_WIDTH_MM:.3f}mm" height="{total_height_pt / PT_PER_MM:.3f}mm" viewBox="0 0 {TARGET_WIDTH_PT:.6f} {total_height_pt:.6f}">',
        '<title>KPY-LUAD Supplementary Figure S1</title>',
        '<desc>Panels S1A signed spatial distance, S1B scFEA-predicted M4/M5 spatial flux, and S1C distance profiles.</desc>',
    ]
    y = 0.0
    for label, stem, source, rect, panel_height_pt in panels:
        svg_bytes = stem.with_suffix(".svg").read_bytes()
        encoded = base64.b64encode(svg_bytes).decode("ascii")
        svg_parts.append(
            f'<image x="0" y="{y:.6f}" width="{TARGET_WIDTH_PT:.6f}" height="{panel_height_pt:.6f}" '
            f'preserveAspectRatio="none" href="data:image/svg+xml;base64,{encoded}" '
            f'xlink:href="data:image/svg+xml;base64,{encoded}" aria-label="{label}" />'
        )
        y += panel_height_pt + GAP_PT
    svg_parts.append("</svg>")
    (OUT / "FIGURE_S1_FINAL.svg").write_text("\n".join(svg_parts), encoding="utf-8")

    # Render the vector PDF at print resolution; save both delivery raster and compact preview.
    render_doc = fitz.open(pdf_out)
    render_page = render_doc[0]
    pix = render_page.get_pixmap(matrix=fitz.Matrix(600 / 72, 600 / 72), alpha=False)
    png_out = OUT / "FIGURE_S1_FINAL.png"
    pix.save(png_out)
    image = Image.open(png_out).convert("RGB")
    image.save(png_out, format="PNG", dpi=(600, 600), compress_level=6)
    image = Image.open(png_out).convert("RGB")
    image.save(OUT / "FIGURE_S1_FINAL.tiff", format="TIFF", dpi=(600, 600), compression="tiff_lzw")
    preview_pix = render_page.get_pixmap(matrix=fitz.Matrix(180 / 72, 180 / 72), alpha=False)
    preview_pix.save(OUT / "FIGURE_S1_PREVIEW.png")
    render_doc.close()
    for _, _, source, _, _ in panels:
        source.close()

    # Minimal structural checks on the assembled deliverables.
    final_pdf = fitz.open(pdf_out)
    final_page = final_pdf[0]
    text = final_page.get_text()
    expected = ["Signed spatial distance to tumor boundary", "pyruvate production", "acetyl-CoA", "Signed distance to tumor boundary"]
    missing = [s for s in expected if s not in text]
    if missing:
        raise AssertionError(f"Vector PDF text check failed; missing expected strings: {missing}")
    if abs(final_page.rect.width - TARGET_WIDTH_PT) > 0.1:
        raise AssertionError("Final PDF page width is not 183 mm")
    final_pdf.close()
    print(f"FIGURE_S1_ASSEMBLED width_mm={TARGET_WIDTH_MM:.1f} height_mm={total_height_pt / PT_PER_MM:.2f} png_px={pix.width}x{pix.height} pdf_text=PASS")


if __name__ == "__main__":
    main()

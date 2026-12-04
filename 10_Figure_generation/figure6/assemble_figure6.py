from pathlib import Path
import csv, hashlib, io, math

import fitz
import numpy as np
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
ASSET = ROOT / '01_INPUTS' / 'FROZEN_ASSETS'
FIG = ROOT / '02_FIGURE'
REV = ROOT / '04_REVIEW'
MM = 72 / 25.4
PAGE_W = 183.0
DPI = 300
PREVIEW_DPI = 120
DARK = (0.14, 0.18, 0.21)
GREY = (0.34, 0.39, 0.42)
WHITE = (1, 1, 1)


def mm(value):
    return value * MM


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest().upper()


def rect_px(rect, page_w, page_h, image_w, image_h):
    x0, y0, x1, y1 = rect
    return (
        max(0, int(math.floor(x0 / page_w * image_w))),
        max(0, int(math.floor(y0 / page_h * image_h))),
        min(image_w, int(math.ceil(x1 / page_w * image_w))),
        min(image_h, int(math.ceil(y1 / page_h * image_h))),
    )


def split_three_tiles(strip, square_anchor='center'):
    arr = np.asarray(strip.convert('RGB'))
    mask = np.min(arr, axis=2) < 245
    occupancy = mask.sum(axis=0)
    active = np.flatnonzero(occupancy > max(2, int(arr.shape[0] * 0.025)))
    if not len(active):
        raise RuntimeError('No representative image content found')
    runs = []
    start = prev = int(active[0])
    for value in active[1:]:
        value = int(value)
        if value - prev > 8:
            runs.append((start, prev + 1))
            start = value
        prev = value
    runs.append((start, prev + 1))
    if len(runs) != 3:
        raise RuntimeError(f'Expected three representative images, found {len(runs)}: {runs}')
    tiles = [strip.crop((x0, 0, x1, strip.height)) for x0, x1 in runs]
    # Put every representative image in the same square frame. Colony wells are
    # center-cropped; microscopy fields are right-anchored so their scale bars
    # at the lower-right remain visible. No image is stretched.
    square_tiles = []
    for tile in tiles:
        side = min(tile.width, tile.height)
        if square_anchor == 'right':
            left = tile.width - side
        else:
            left = (tile.width - side) // 2
        top = (tile.height - side) // 2
        square_tiles.append(tile.crop((left, top, left + side, top + side)))
    return square_tiles, runs


def trim_charts_to_common_vertical_content(charts, margin_px=8):
    """Remove only the shared white top/bottom margin from all three charts."""
    y_bounds = []
    for chart in charts:
        arr = np.asarray(chart.convert('RGB'))
        ink = np.min(arr, axis=2) < 245
        rows = np.flatnonzero(ink.sum(axis=1) > 2)
        if not len(rows):
            raise RuntimeError('No chart content detected while trimming white margins')
        y_bounds.append((int(rows[0]), int(rows[-1]) + 1))
    common_top = max(0, min(bound[0] for bound in y_bounds) - margin_px)
    common_bottom = min(charts[0].height,
                        max(bound[1] for bound in y_bounds) + margin_px)
    if common_bottom <= common_top:
        raise RuntimeError('Invalid common chart crop bounds')
    return [chart.crop((0, common_top, chart.width, common_bottom)) for chart in charts], (common_top, common_bottom)


def build_in_page(out_pdf):
    source_path = ASSET / 'FIG6IN_combined_600dpi.png'
    source = Image.open(source_path).convert('RGB')
    source_w, source_h = source.size
    source_page_w = 510.2362060546875
    source_page_h = 187.08660888671875
    groups = [
        {
            'image': (20.7977371216, 16.7244110107, 153.8570861816, 43.6535339355),
            'chart': (51.2781677246, 56.6929168701, 123.5249786377, 184.2519683838),
            'letters': ('I', 'J'), 'title': 'Colony formation',
            'image_subtitle': 'Representative wells', 'chart_subtitle': 'Colony count',
        },
        {
            'image': (181.8976440430, 16.7244110107, 328.3385925293, 43.6535339355),
            'chart': (212.7019348145, 56.6929168701, 297.5343017578, 184.2519683838),
            'letters': ('K', 'L'), 'title': 'Cell migration',
            'image_subtitle': 'Representative fields', 'chart_subtitle': 'Migrated cells',
        },
        {
            'image': (349.6141967773, 16.7244110107, 496.0551452637, 43.6535339355),
            'chart': (386.2225341797, 56.6929168701, 459.4467468262, 184.2519683838),
            'letters': ('M', 'N'), 'title': 'Cell invasion',
            'image_subtitle': 'Representative fields', 'chart_subtitle': 'Invaded cells',
        },
    ]

    margin = 3.0
    column_gap = 2.0
    column_w = (PAGE_W - 2 * margin - 2 * column_gap) / 3
    image_header = 13.0
    image_inner_margin = 4.0
    image_gap = 0.5
    image_vertical_gap = 0.5
    between_rows = 2.0
    chart_header = 10.0
    chart_frame_h = 48.0
    bottom = 3.0

    prepared = []
    image_row_h = 0.0
    for group in groups:
        image_rect = rect_px(group['image'], source_page_w, source_page_h, source_w, source_h)
        chart_rect = rect_px(group['chart'], source_page_w, source_page_h, source_w, source_h)
        strip = source.crop(image_rect)
        anchor = 'center' if group['letters'][0] == 'I' else 'right'
        tiles, tile_runs = split_three_tiles(strip, square_anchor=anchor)
        chart = source.crop(chart_rect)  # keep the complete frozen chart crop
        tile_w = (column_w - 2 * image_inner_margin - image_gap) / 2
        tile_h = tile_w
        image_row_h = max(image_row_h, 2 * tile_h + image_vertical_gap)
        prepared.append((group, image_rect, chart_rect, tiles, tile_runs, chart, tile_w))

    trimmed_charts, common_chart_y_px = trim_charts_to_common_vertical_content(
        [item[5] for item in prepared])
    prepared = [item[:5] + (trimmed_charts[i],) + item[6:]
                for i, item in enumerate(prepared)]

    page_h = image_header + image_row_h + between_rows + chart_header + chart_frame_h + bottom
    doc = fitz.open()
    page = doc.new_page(width=mm(PAGE_W), height=mm(page_h))
    page.draw_rect(page.rect, color=None, fill=WHITE, overlay=False)
    layout_rows = []

    for index, (group, image_rect, chart_rect, tiles, tile_runs, chart, tile_w) in enumerate(prepared):
        x = margin + index * (column_w + column_gap)
        y = 0.0
        first_letter, second_letter = group['letters']
        page.insert_text(fitz.Point(mm(x + 0.5), mm(y + 5.3)), first_letter,
                         fontname='tibo', fontsize=11.0, color=DARK)
        page.insert_text(fitz.Point(mm(x + 8.0), mm(y + 5.1)), group['title'],
                         fontname='hebo', fontsize=7.2, color=DARK)
        page.insert_text(fitz.Point(mm(x + 8.0), mm(y + 9.2)), group['image_subtitle'],
                         fontname='hebo', fontsize=6.2, color=GREY)

        grid_w = 2 * tile_w + image_gap
        grid_x = x + (column_w - grid_w) / 2
        image_positions = [
            (grid_x, image_header),
            (grid_x + tile_w + image_gap, image_header),
            (x + (column_w - tile_w) / 2, image_header + tile_h + image_vertical_gap),
        ]
        for tile_index, tile in enumerate(tiles):
            tile_x, image_y = image_positions[tile_index]
            buffer = io.BytesIO()
            tile.save(buffer, format='PNG', compress_level=6)
            page.insert_image(fitz.Rect(mm(tile_x), mm(image_y), mm(tile_x + tile_w), mm(image_y + tile_h)),
                              stream=buffer.getvalue())

        chart_title_y = image_header + image_row_h + between_rows
        page.insert_text(fitz.Point(mm(x + 0.5), mm(chart_title_y + 5.3)), second_letter,
                         fontname='tibo', fontsize=11.0, color=DARK)
        page.insert_text(fitz.Point(mm(x + 8.0), mm(chart_title_y + 5.1)), group['title'],
                         fontname='hebo', fontsize=7.2, color=DARK)
        page.insert_text(fitz.Point(mm(x + 8.0), mm(chart_title_y + 9.2)), group['chart_subtitle'],
                         fontname='hebo', fontsize=6.2, color=GREY)

        chart_y = chart_title_y + chart_header
        scale = min(mm(column_w) / chart.width, mm(chart_frame_h) / chart.height)
        chart_w_mm = chart.width * scale / MM
        chart_h_mm = chart.height * scale / MM
        chart_x = x + (column_w - chart_w_mm) / 2
        chart_top = chart_y + (chart_frame_h - chart_h_mm) / 2
        buffer = io.BytesIO()
        chart.save(buffer, format='PNG', compress_level=6)
        page.insert_image(fitz.Rect(mm(chart_x), mm(chart_top), mm(chart_x + chart_w_mm),
                                    mm(chart_top + chart_h_mm)), stream=buffer.getvalue())

        layout_rows.append({
            'pair': first_letter + '-' + second_letter,
            'title': group['title'],
            'image_subtitle': group['image_subtitle'],
            'chart_subtitle': group['chart_subtitle'],
            'column_x_mm': round(x, 3),
            'column_w_mm': round(column_w, 3),
            'image_row_h_mm': round(image_row_h, 3),
            'image_tile_w_mm': round(tile_w, 3),
            'image_tile_h_mm': round(tile_w, 3),
            'image_display_y_mm': round(image_header, 3),
            'image_bottom_row_y_mm': round(image_header + tile_w + image_vertical_gap, 3),
            'image_grid_pattern': 'two tiles aligned in top row; third tile centered below; source order preserved',
            'image_layout': 'three equal square thumbnails in 2+1 grid; no stretching',
            'image_crop_policy': 'center square crop for colony wells; right-anchored square crop for migration/invasion fields',
            'image_source_crop_px': str(image_rect),
            'image_tile_runs_px': str(tile_runs),
            'chart_source_crop_px': str(chart_rect),
            'chart_full_raster_preserved': 'YES; only common exterior white top/bottom margins cropped',
            'chart_common_vertical_crop_px': str(common_chart_y_px),
            'chart_row_frame_h_mm': round(chart_frame_h, 3),
            'chart_display_w_mm': round(chart_w_mm, 3),
            'chart_display_h_mm': round(chart_h_mm, 3),
        })

    source.close()
    doc.save(out_pdf, garbage=4, deflate=True, clean=True)
    doc.close()
    return page_h, layout_rows


def fit_image_clip(page, source_path, source_doc, x, y, w, h, label, subtitle, rows):
    source_page = source_doc[0]
    images = source_page.get_images(full=True)
    if not images:
        raise RuntimeError(f'No embedded image in {source_path.name}')
    clip = source_page.get_image_rects(images[0][0])[0]
    header = 12.0
    inner_h = h - header
    scale = min(mm(w) / clip.width, mm(inner_h) / clip.height)
    img_w = clip.width * scale
    img_h = clip.height * scale
    img_x = mm(x) + (mm(w) - img_w) / 2
    img_y = mm(y + header) + (mm(inner_h) - img_h) / 2
    page.insert_text(fitz.Point(mm(x), mm(y + 5.4)), label, fontname='tibo', fontsize=10.5, color=DARK)
    page.insert_text(fitz.Point(mm(x + 8.0), mm(y + 5.3)), subtitle,
                     fontname='hebo', fontsize=7.0, color=GREY)
    page.show_pdf_page(fitz.Rect(img_x, img_y, img_x + img_w, img_y + img_h),
                       source_doc, 0, clip=clip, keep_proportion=True, overlay=True)
    rows.append({'section': label, 'source_sha256': sha(source_path),
                 'x_mm': round(x, 3), 'y_mm': round(y, 3), 'frame_w_mm': w,
                 'frame_h_mm': h, 'placed_w_mm': round(img_w / MM, 3),
                 'placed_h_mm': round(img_h / MM, 3)})


def main():
    FIG.mkdir(exist_ok=True)
    REV.mkdir(exist_ok=True)
    input_ae = ASSET / 'Figure6_relayout_R2_page1_A-E.pdf'
    input_f = ASSET / 'FIG6F_R3.pdf'
    input_g = ASSET / 'FIG6G_rev.pdf'
    input_h = ASSET / 'FIG6H_rev.pdf'

    in_pdf = FIG / 'Figure6_R11_I-N_balanced.pdf'
    in_h, in_rows = build_in_page(in_pdf)
    doc_ae = fitz.open(input_ae)
    doc_f = fitz.open(input_f)
    doc_g = fitz.open(input_g)
    doc_h = fitz.open(input_h)
    doc_in = fitz.open(in_pdf)

    a_h = doc_ae[0].rect.height / MM
    f_w = 135.0
    f_h = f_w * doc_f[0].rect.height / doc_f[0].rect.width
    gh_h = 75.0
    gh_w = (PAGE_W - 2 * 1.5 - 2.0) / 2
    in_w = doc_in[0].rect.width / MM
    in_h = doc_in[0].rect.height / MM
    gutter = 2.0
    margin = 2.0
    page_h = margin * 2 + a_h + f_h + gh_h + in_h + gutter * 3

    composite = fitz.open()
    page = composite.new_page(width=mm(PAGE_W), height=mm(page_h))
    page.draw_rect(page.rect, color=None, fill=WHITE, overlay=False)
    rows = []
    y = margin
    page.show_pdf_page(fitz.Rect(0, mm(y), mm(PAGE_W), mm(y + a_h)), doc_ae, 0,
                        keep_proportion=True, overlay=True)
    rows.append({'section': 'A-E', 'source_sha256': sha(input_ae), 'x_mm': 0,
                 'y_mm': round(y, 3), 'width_mm': PAGE_W, 'height_mm': round(a_h, 3)})
    y += a_h + gutter
    x_f = (PAGE_W - f_w) / 2
    page.show_pdf_page(fitz.Rect(mm(x_f), mm(y), mm(x_f + f_w), mm(y + f_h)), doc_f, 0,
                        keep_proportion=True, overlay=True)
    rows.append({'section': 'F', 'source_sha256': sha(input_f), 'x_mm': round(x_f, 3),
                 'y_mm': round(y, 3), 'width_mm': f_w, 'height_mm': round(f_h, 3)})
    y += f_h + gutter
    x_g = 1.5
    x_h = x_g + gh_w + 2.0
    fit_image_clip(page, input_g, doc_g, x_g, y, gh_w, gh_h, 'G', 'PLK4 protein level', rows)
    fit_image_clip(page, input_h, doc_h, x_h, y, gh_w, gh_h, 'H', 'Cell viability (OD450)', rows)
    y += gh_h + gutter
    x_in = (PAGE_W - in_w) / 2
    page.show_pdf_page(fitz.Rect(mm(x_in), mm(y), mm(x_in + in_w), mm(y + in_h)), doc_in, 0,
                        keep_proportion=True, overlay=True)
    rows.append({'section': 'I-N', 'source_sha256': sha(in_pdf), 'x_mm': round(x_in, 3),
                 'y_mm': round(y, 3), 'width_mm': round(in_w, 3), 'height_mm': round(in_h, 3)})

    stem = 'Figure6_composite_R11_one_page'
    pdf = FIG / (stem + '.pdf')
    composite.set_metadata({'title': 'Figure 6 A-N one-page balanced layout R11', 'author': 'Codex'})
    composite.save(pdf, garbage=4, deflate=True, clean=True)
    (FIG / (stem + '.svg')).write_text(page.get_svg_image(text_as_path=False), encoding='utf-8')
    pix = page.get_pixmap(matrix=fitz.Matrix(DPI / 72, DPI / 72), alpha=False, colorspace=fitz.csRGB)
    image = Image.frombytes('RGB', (pix.width, pix.height), pix.samples)
    image.save(FIG / (stem + '_300dpi.png'), dpi=(DPI, DPI))
    image.save(FIG / (stem + '_300dpi.tiff'), compression='tiff_lzw', dpi=(DPI, DPI))
    preview = page.get_pixmap(matrix=fitz.Matrix(PREVIEW_DPI / 72, PREVIEW_DPI / 72),
                              alpha=False, colorspace=fitz.csRGB)
    preview.save(FIG / (stem + '_preview.png'))

    with (REV / 'PANEL_LAYOUT.tsv').open('w', encoding='utf-8', newline='') as stream:
        columns = sorted({key for row in rows for key in row})
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t', extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)
    with (REV / 'IN_PANEL_SIZE_AND_SUBTITLE_LAYOUT.tsv').open('w', encoding='utf-8', newline='') as stream:
        columns = list(in_rows[0])
        writer = csv.DictWriter(stream, fieldnames=columns, delimiter='\t')
        writer.writeheader()
        writer.writerows(in_rows)

    for source_doc in [doc_ae, doc_f, doc_g, doc_h, doc_in, composite]:
        source_doc.close()
    print('PAGE_COUNT', 1, 'SIZE_MM', PAGE_W, round(page_h, 2),
          'PNG', image.size, 'IN_N_SECTION', round(in_h, 2))


if __name__ == '__main__':
    main()

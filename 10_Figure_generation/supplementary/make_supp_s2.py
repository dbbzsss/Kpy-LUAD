from __future__ import annotations

import argparse
import hashlib
import json
import math
import zipfile
from pathlib import Path

import anndata as ad
import h5py
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import numpy as np
import pandas as pd
from scipy import sparse


PALETTE = {
    'T/NK': '#356A91', 'Myeloid': '#D56B4C', 'Epithelial': '#5B9367',
    'B/Plasma': '#8B6AA9', 'Mast': '#D59A36', 'Endothelial': '#4E9694',
    'Fibroblast': '#9A6C59', 'Other': '#93999F', 'Pericyte/SMC': '#B98536',
    'ILC': '#6879B6', 'Erythroid': '#B96587',
}
MALIGNANCY_COLORS = {
    'Malignant epithelial': '#BE5960', 'Normal epithelial': '#4E839D',
    'Other': '#90969A',
}
METHOD_COLUMNS = {
    'inferCNVpy': ('inferCNV_call_normalized', {'MALIGNANT'}, {'NONMALIGNANT'}),
    'CopyKAT': ('CopyKAT_binary_normalized', {'MALIGNANT'}, {'NONMALIGNANT'}),
    'TCfinder': ('TCfinder_binary_normalized', {'MALIGNANT'}, {'NONMALIGNANT'}),
    'scMalignantFinder': ('scMF_prediction', {'Malignant'}, {'Normal'}),
}
L1_ORDER = ['T/NK', 'Myeloid', 'Epithelial', 'B/Plasma', 'Mast', 'Endothelial',
            'Fibroblast', 'Pericyte/SMC', 'ILC', 'Erythroid', 'Other']
DOT_ORDER = ['Epithelial', 'T/NK', 'Myeloid', 'B/Plasma', 'Mast',
             'Fibroblast', 'Endothelial', 'Pericyte/SMC']
INK = '#25343D'
MUTED = '#65747C'
GRID = '#E4E9EB'


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open('rb') as fh:
        for block in iter(lambda: fh.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def tidy(ax, grid=False):
    ax.spines['top'].set_visible(False)
    ax.spines['right'].set_visible(False)
    ax.spines['left'].set_color('#AAB4B9')
    ax.spines['bottom'].set_color('#AAB4B9')
    ax.tick_params(colors=MUTED, labelsize=6.2, length=2, width=.55, pad=2)
    if grid:
        ax.grid(axis='y', color=GRID, linewidth=.55, zorder=0)
        ax.set_axisbelow(True)


def panel_label(ax, letter):
    ax.text(-.095, 1.095, letter, transform=ax.transAxes, ha='left', va='top',
            fontsize=11, fontweight='bold', color=INK, clip_on=False)


def read_table(root: Path, rel: str) -> pd.DataFrame:
    p = root / rel
    return pd.read_csv(p, sep='\t', compression='infer', low_memory=False)


def write_tsv(df: pd.DataFrame, path: Path, compress=False):
    path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(path, sep='\t', index=False, compression='gzip' if compress else None)


def map_dot_group(level1: str) -> str | None:
    if level1 in {'T', 'NK'}:
        return 'T/NK'
    if level1 in {'B', 'Plasma'}:
        return 'B/Plasma'
    if level1 in DOT_ORDER:
        return level1
    return None


def extract_marker_matrix(h5_path: Path, ann: pd.DataFrame,
                          marker_source: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame, dict]:
    markers = marker_source[['cell_type_level1_unified', 'marker_gene']].drop_duplicates().copy()
    markers['display_group'] = markers.cell_type_level1_unified.map(map_dot_group)
    markers = markers[markers.display_group.isin(DOT_ORDER)]
    marker_order = []
    for group in DOT_ORDER:
        marker_order.extend(markers.loc[markers.display_group.eq(group), 'marker_gene'].drop_duplicates().tolist())
    marker_order = list(dict.fromkeys(marker_order))

    adata = ad.read_h5ad(h5_path, backed='r')
    try:
        obs_names = pd.Index(adata.obs_names.astype(str))
        if not obs_names.is_unique:
            raise ValueError('H5AD obs_names are not unique')
        row_index = pd.Series(np.arange(len(obs_names), dtype=np.int64), index=obs_names)
        missing_ids = int((~ann.global_cell_id.isin(row_index.index)).sum())
        if missing_ids:
            raise ValueError(f'{missing_ids} V2 cells are absent from the fixed H5AD')
        var_names = pd.Index(adata.var_names.astype(str))
        if not var_names.is_unique:
            raise ValueError('H5AD var_names are not unique; exact-symbol extraction is ambiguous')
        var_map = {g: i for i, g in enumerate(var_names)}
        matched_markers = [g for g in marker_order if g in var_map]
        missing_markers = [g for g in marker_order if g not in var_map]
        if len(matched_markers) < 10:
            raise ValueError(f'Only {len(matched_markers)} canonical markers map exactly to H5AD var_names')
        gene_indices = np.array([var_map[g] for g in matched_markers], dtype=np.int64)
        sort_order = np.argsort(gene_indices)
        sorted_gene_indices = gene_indices[sort_order]
        inverse_order = np.argsort(sort_order)
        cat_by_id = ann.set_index('global_cell_id').L1_final_display.to_dict()
        wanted_ids = set(ann.global_cell_id)
        id_to_category = {cid: cat_by_id[cid] for cid in wanted_ids}

        sum_by_group = {g: np.zeros(len(matched_markers), dtype=np.float64) for g in DOT_ORDER}
        detect_by_group = {g: np.zeros(len(matched_markers), dtype=np.int64) for g in DOT_ORDER}
        n_by_group = {g: 0 for g in DOT_ORDER}
        marker_col_map = np.full(adata.n_vars, -1, dtype=np.int32)
        for out_j, source_j in enumerate(gene_indices):
            marker_col_map[source_j] = out_j
        block_size = 8192
        with h5py.File(h5_path, 'r') as hf:
            xg = hf['X']
            if not isinstance(xg, h5py.Group) or xg.attrs.get('encoding-type') != 'csr_matrix':
                raise ValueError('Frozen H5AD X is not a recognized CSR matrix; exact marker extraction stopped')
            for start in range(0, len(obs_names), block_size):
                end = min(start + block_size, len(obs_names))
                ids = obs_names[start:end].astype(str)
                local_groups = np.array([id_to_category.get(cid, '') for cid in ids], dtype=object)
                ptr = np.asarray(xg['indptr'][start:end+1], dtype=np.int64)
                nnz_start, nnz_end = int(ptr[0]), int(ptr[-1])
                if nnz_end <= nnz_start:
                    continue
                local_ptr = ptr - nnz_start
                col_idx = np.asarray(xg['indices'][nnz_start:nnz_end], dtype=np.int32)
                data = np.asarray(xg['data'][nnz_start:nnz_end], dtype=np.float32)
                row_idx = np.repeat(np.arange(end-start, dtype=np.int32), np.diff(local_ptr))
                marker_idx = marker_col_map[col_idx]
                keep = marker_idx >= 0
                if not np.any(keep):
                    continue
                block = sparse.coo_matrix((data[keep], (row_idx[keep], marker_idx[keep])),
                                          shape=(end-start, len(matched_markers)), dtype=np.float32).tocsr()
                block.sum_duplicates()
                for group in DOT_ORDER:
                    mask = local_groups == group
                    if not np.any(mask):
                        continue
                    sub = block[mask, :]
                    n_by_group[group] += int(sub.shape[0])
                    sum_by_group[group] += np.asarray(sub.sum(axis=0)).ravel()
                    detect_by_group[group] += np.asarray(sub.getnnz(axis=0)).ravel()

        rows = []
        for group in DOT_ORDER:
            n = n_by_group[group]
            if not n:
                continue
            means = sum_by_group[group] / n
            fractions = detect_by_group[group] / n
            for j, gene in enumerate(matched_markers):
                rows.append({'cell_type_L1_display': group, 'gene_symbol': gene,
                             'mean_log1p_expression': float(means[j]),
                             'fraction_cells_detected': float(fractions[j]),
                             'n_cells': n, 'expression_source': 'frozen integrated H5AD X; read-only'})
        long = pd.DataFrame(rows)
        gene_group = markers.drop_duplicates('marker_gene').set_index('marker_gene').display_group.to_dict()
        long['marker_lineage_group'] = long.gene_symbol.map(gene_group)
        long['marker_order'] = long.gene_symbol.map({g: i for i, g in enumerate(matched_markers)})
        long['group_order'] = long.cell_type_L1_display.map({g: i for i, g in enumerate(DOT_ORDER)})
        long = long.sort_values(['group_order', 'marker_order', 'cell_type_L1_display']).reset_index(drop=True)
        qa = {'h5ad_cells': int(adata.n_obs), 'h5ad_features': int(adata.n_vars),
              'v2_cells_matched': len(ann), 'marker_candidates': len(marker_order),
              'marker_symbols_exactly_matched': len(matched_markers),
              'marker_symbols_missing': missing_markers,
              'marker_cell_groups': n_by_group, 'matrix': 'X', 'backed_read_only': True}
        return long, markers, qa
    finally:
        adata.file.close()


def plot_umap(ax, dat, label_col, order, palette, sizes=0.22):
    # Draw smaller classes first to retain their visible points.
    counts = dat[label_col].value_counts().to_dict()
    draw_order = sorted([x for x in order if x in counts], key=lambda x: counts[x])
    for label in draw_order:
        q = dat[dat[label_col].eq(label)]
        ax.scatter(q.umap_1, q.umap_2, s=sizes, c=palette[label], linewidths=0,
                   alpha=.82, rasterized=True, label=label)
    ax.set_aspect('equal', adjustable='datalim')
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)


def plot_figure(umap: pd.DataFrame, markers: pd.DataFrame, cnv_patient: pd.DataFrame,
                algo_summary: pd.DataFrame, counts: dict, output: Path):
    plt.rcParams.update({
        'font.family': 'DejaVu Sans', 'font.size': 7.2, 'text.color': INK,
        'axes.labelcolor': INK, 'axes.edgecolor': '#AAB4B9',
        'xtick.color': MUTED, 'ytick.color': MUTED,
        'svg.fonttype': 'none', 'pdf.fonttype': 42,
        'figure.facecolor': 'white', 'axes.facecolor': 'white',
        'savefig.facecolor': 'white', 'savefig.bbox': 'tight',
    })
    fig = plt.figure(figsize=(7.48, 9.45), constrained_layout=False)
    gs = fig.add_gridspec(3, 2, left=.09, right=.965, top=.94, bottom=.055,
                          hspace=.52, wspace=.32, height_ratios=[1.25, 1.00, .92])
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    cgs = gs[1, :].subgridspec(1, 2, width_ratios=[30, 1.5], wspace=.025)
    ax_c = fig.add_subplot(cgs[0, 0])
    ckeys = cgs[0, 1].subgridspec(2, 1, height_ratios=[.85, 2.2], hspace=.08)
    ax_c_size = fig.add_subplot(ckeys[0, 0])
    ax_c_color = fig.add_subplot(ckeys[1, 0])
    ax_d = fig.add_subplot(gs[2, 0])
    ax_e = fig.add_subplot(gs[2, 1])

    fig.text(.09, .975, 'Supplementary Figure 2 | Single-cell atlas and malignancy evidence',
             fontsize=10.5, fontweight='bold', color=INK, ha='left', va='top')

    panel_label(ax_a, 'A')
    ax_a.set_title('Joint reference atlas', loc='left', fontsize=8.2, fontweight='bold', pad=3)
    plot_umap(ax_a, umap, 'L1_final_display', L1_ORDER, PALETTE, sizes=.14)
    # Figure A uses a compact two-row key below the embedding.
    handles = [Patch(facecolor=PALETTE[k], edgecolor='none', label=k)
               for k in L1_ORDER if k in set(umap.L1_final_display)]
    ax_a.legend(handles=handles, loc='upper center', bbox_to_anchor=(.52, -.055),
                ncol=4, frameon=False, fontsize=5.6, handlelength=.8,
                handletextpad=.35, columnspacing=.65, borderaxespad=0.)

    panel_label(ax_b, 'B')
    ep = umap[umap.cell_type_L1.eq('Epithelial')].copy()
    ep_order = ['Other', 'Normal epithelial', 'Malignant epithelial']
    ax_b.set_title('Epithelial malignancy classification', loc='left', fontsize=8.2,
                   fontweight='bold', pad=3)
    plot_umap(ax_b, ep, 'malignancy_final', ep_order, MALIGNANCY_COLORS, sizes=.34)
    legend_b = [Patch(facecolor=MALIGNANCY_COLORS[k], edgecolor='none',
                      label=f"{k.replace(' epithelial','')} (n={counts['malignancy'][k]:,})")
                for k in ['Malignant epithelial', 'Normal epithelial', 'Other']]
    ax_b.legend(handles=legend_b, loc='upper center', bbox_to_anchor=(.5, -.055),
                ncol=1, frameon=False, fontsize=5.8, handlelength=.8,
                handletextpad=.4, borderaxespad=0.)
    ax_b.text(.99, .02, 'Frozen UMAP; epithelial cells only', transform=ax_b.transAxes,
              ha='right', va='bottom', fontsize=5.5, color=MUTED)

    panel_label(ax_c, 'C')
    ax_c.set_title('Canonical lineage markers', loc='left', fontsize=8.2,
                   fontweight='bold', pad=3)
    gene_order = markers[['gene_symbol', 'marker_lineage_group', 'marker_order']].drop_duplicates()
    gene_order = gene_order.sort_values('marker_order')
    genes = gene_order.gene_symbol.tolist()
    groups = [g for g in DOT_ORDER if g in set(markers.cell_type_L1_display)]
    xmap = {g: i for i, g in enumerate(genes)}
    ymap = {g: i for i, g in enumerate(groups)}
    vals = markers[markers.cell_type_L1_display.isin(groups)].copy()
    vmax = max(float(vals.mean_log1p_expression.quantile(.99)), .25)
    sc = ax_c.scatter(vals.gene_symbol.map(xmap), vals.cell_type_L1_display.map(ymap),
                      s=6 + 60 * np.sqrt(vals.fraction_cells_detected.clip(0, 1)),
                      c=vals.mean_log1p_expression.clip(0, vmax), cmap='viridis',
                      norm=Normalize(0, vmax), edgecolors='white', linewidths=.18,
                      rasterized=False)
    ax_c.set_xlim(-.65, len(genes)-.35)
    ax_c.set_ylim(len(groups)-.45, -.55)
    ax_c.set_xticks(range(len(genes)), genes, rotation=58, ha='right', fontsize=5.4)
    ax_c.set_yticks(range(len(groups)), groups, fontsize=6.1)
    ax_c.tick_params(axis='both', length=0, pad=2)
    for pos in range(1, len(genes)):
        if gene_order.iloc[pos].marker_lineage_group != gene_order.iloc[pos-1].marker_lineage_group:
            ax_c.axvline(pos-.5, color='#CFD6D9', linewidth=.65, zorder=0)
    ax_c.spines[:].set_visible(False)
    cbar = fig.colorbar(sc, cax=ax_c_color)
    cbar.set_label('Mean log1p expression', fontsize=5.6, labelpad=3)
    cbar.ax.tick_params(labelsize=5.3, length=1.5, pad=1)
    ax_c_size.set_axis_off()
    ax_c_size.set_xlim(0, 1); ax_c_size.set_ylim(0, 1)
    ax_c_size.text(.5, .95, 'Detected', ha='center', va='top', fontsize=5.2,
                   color=INK, fontweight='medium')
    for y, f in zip([.69, .41, .13], [.25, .5, .75]):
        ax_c_size.scatter([.32], [y], s=6 + 60*np.sqrt(f), color='#75838A',
                          edgecolors='white', linewidths=.2)
        ax_c_size.text(.62, y, f'{int(f*100)}%', ha='left', va='center',
                       fontsize=4.9, color=MUTED)

    panel_label(ax_d, 'D')
    ax_d.set_title('Pre-existing CNV scores', loc='left', fontsize=8.2,
                   fontweight='bold', pad=3)
    dsets = ['GSE189357', 'GSE171145', 'KAP241022']
    if not cnv_patient.empty:
        groups_cnv = [cnv_patient.loc[cnv_patient.source_dataset.eq(d),
                                      'patient_median_cnv_score'].dropna().to_numpy(float)
                      for d in dsets]
        xvals = [i for i, x in enumerate(groups_cnv) if len(x)]
        data = [groups_cnv[i] for i in xvals]
        if data:
            bp = ax_d.boxplot(data, positions=xvals, widths=.45, showfliers=False,
                              patch_artist=True, medianprops={'color':'white','linewidth':1.2},
                              whiskerprops={'color':'#8B969B','linewidth':.7},
                              capprops={'color':'#8B969B','linewidth':.7})
            for patch, i in zip(bp['boxes'], xvals):
                patch.set_facecolor({'GSE189357':'#5B9367','GSE171145':'#4E9694','KAP241022':'#D8DDE0'}[dsets[i]])
                patch.set_edgecolor('#526168'); patch.set_linewidth(.65); patch.set_alpha(.78)
            rng = np.random.default_rng(20261107)
            for i in xvals:
                y = groups_cnv[i]
                jitter = rng.uniform(-.10, .10, len(y))
                ax_d.scatter(np.full(len(y), i)+jitter, y, s=13, color=INK,
                             alpha=.8, linewidths=0, zorder=3)
        n_by_dataset = {d:len(cnv_patient.loc[cnv_patient.source_dataset.eq(d), 'global_patient_id'].unique())
                        for d in dsets}
        tick_labels = [f'GSE189357\n(n={n_by_dataset["GSE189357"]})',
                       f'GSE171145\n(n={n_by_dataset["GSE171145"]})',
                       'KAP241022\n(no score)']
        ax_d.set_xticks(range(3), tick_labels, fontsize=5.4, rotation=0)
        ax_d.set_xlim(-.55, 2.55)
        ax_d.set_ylabel('Patient median score', fontsize=6.2)
        tidy(ax_d, grid=True)
    else:
        ax_d.text(.5, .52, 'Not traceable in frozen inputs', transform=ax_d.transAxes,
                  ha='center', va='center', fontsize=7, color=MUTED)
        ax_d.set_axis_off()

    panel_label(ax_e, 'E')
    ax_e.set_title('Existing algorithm calls by cohort', loc='left', fontsize=8.2,
                   fontweight='bold', pad=3)
    method_order = ['inferCNVpy', 'CopyKAT', 'TCfinder', 'scMalignantFinder']
    dataset_order = ['GSE189357', 'GSE171145', 'KAP241022']
    mat = np.full((len(method_order), len(dataset_order)), np.nan)
    labels = {}
    for i, method in enumerate(method_order):
        for j, ds in enumerate(dataset_order):
            row = algo_summary[(algo_summary.algorithm.eq(method)) &
                               (algo_summary.source_dataset.eq(ds))]
            if len(row) and int(row.iloc[0].n_valid_calls) > 0:
                r = row.iloc[0]
                mat[i, j] = r.malignant_call_fraction
                labels[(i, j)] = f"{r.malignant_call_fraction:.0%}\nn={int(r.n_valid_calls):,}"
    masked = np.ma.masked_invalid(mat)
    cmap = plt.get_cmap('YlOrRd').copy(); cmap.set_bad('#ECEFF0')
    im = ax_e.imshow(masked, aspect='auto', vmin=0, vmax=1, cmap=cmap,
                     interpolation='nearest')
    ax_e.set_xticks(range(3), ['GSE189357', 'GSE171145', 'KAP241022'], fontsize=5.4)
    ax_e.set_yticks(range(4), method_order, fontsize=5.7)
    ax_e.tick_params(length=0, pad=2)
    for i in range(4):
        for j in range(3):
            if (i, j) in labels:
                color = '#FFFFFF' if mat[i, j] >= .62 else '#26333A'
                ax_e.text(j, i, labels[(i, j)], ha='center', va='center',
                          fontsize=5.15, color=color, fontweight='medium')
            else:
                ax_e.text(j, i, 'NA', ha='center', va='center', fontsize=5.3, color=MUTED)
    for sp in ax_e.spines.values(): sp.set_visible(False)
    cb = fig.colorbar(im, ax=ax_e, fraction=.045, pad=.025, aspect=24)
    cb.set_label('Malignant calls among valid calls', fontsize=5.5, labelpad=3)
    cb.set_ticks([0, .5, 1], labels=['0', '0.5', '1'])
    cb.ax.tick_params(labelsize=5.1, length=1.5, pad=1)

    fig.text(.09, .018,
             'All labels and coordinates are frozen; no re-integration, reclassification, or Kpy re-scoring.',
             fontsize=5.6, color=MUTED, ha='left', va='bottom')
    output.mkdir(parents=True, exist_ok=True)
    for ext, dpi in [('png', 300), ('pdf', None), ('svg', None), ('tiff', 600)]:
        path = output / f'Figure_S2A-E.{ext}'
        kwargs = {'bbox_inches': 'tight'}
        if dpi:
            kwargs['dpi'] = dpi
        if ext == 'tiff':
            kwargs['pil_kwargs'] = {'compression': 'tiff_lzw'}
        fig.savefig(path, **kwargs)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description='Render frozen-input Supplementary Figure S2A-E')
    parser.add_argument('--reference-root', required=True, type=Path)
    parser.add_argument('--figure2-v17-zip', required=True, type=Path)
    parser.add_argument('--output-dir', required=True, type=Path)
    parser.add_argument('--render-existing', action='store_true',
                        help='Re-render only from the already created frozen plotting tables in output-dir')
    args = parser.parse_args()
    root = args.reference_root
    out = args.output_dir
    dirs = {name: out / name for name in ['01_inputs', '02_results', '03_figure', '04_code', '05_review']}
    for p in dirs.values(): p.mkdir(parents=True, exist_ok=True)

    if args.render_existing:
        plotdata = pd.read_csv(dirs['01_inputs']/'FIGURE_S2_PLOTTING_DATA.tsv.gz', sep='\t', compression='gzip')
        marker_values = pd.read_csv(dirs['02_results']/'CANONICAL_MARKER_DOTPLOT_VALUES.tsv', sep='\t')
        cnv_patient = pd.read_csv(dirs['02_results']/'CNV_SCORE_PATIENT_MEDIANS.tsv', sep='\t')
        algo_summary = pd.read_csv(dirs['02_results']/'MALIGNANCY_ALGORITHM_CALL_SUMMARY.tsv', sep='\t')
        ep = plotdata[plotdata.cell_type_L1.eq('Epithelial')]
        counts = {'malignancy':ep.malignancy_final.value_counts().to_dict(),
                  'by_dataset':plotdata.groupby('source_dataset').size().to_dict()}
        plot_figure(plotdata, marker_values, cnv_patient, algo_summary, counts, dirs['03_figure'])
        print('Rendered Figure S2 from previously verified frozen-input tables only.')
        return

    rel = {
        'h5ad': Path('integration/objects/LUAD_SC_FULL3_INTEGRATED_REFERENCE_v1.0.h5ad'),
        'v2_ann': Path('ref01v2/inputs/v2_source_package_files/REF01_V2_ANALYSIS_CELL_ANNOTATION_252271.tsv.gz'),
        'umap': Path('ref01v2/tables/V2_FROZEN_UMAP_COORDINATES.tsv.gz'),
        'cnv': Path('integration/tables/FROZEN_CNV_SCORE_CELL_VALUES.tsv.gz'),
        'marker_evidence': Path('integration/tables/CANONICAL_MARKER_HEATMAP_VALUES.tsv'),
        'r3_ann': Path('integration/annotation_review_R3_final/tables/FINAL_CELL_ANNOTATION.tsv.gz'),
    }
    paths = {k: root / v for k, v in rel.items()}
    for key, path in paths.items():
        if not path.exists():
            raise FileNotFoundError(f'Required frozen input missing: {rel[key]}')
    if not args.figure2_v17_zip.exists():
        raise FileNotFoundError('Figure 2 v17 reference ZIP does not exist')

    ann = read_table(root, str(rel['v2_ann']))
    coords = read_table(root, str(rel['umap']))
    r3 = read_table(root, str(rel['r3_ann']))
    cnv = read_table(root, str(rel['cnv']))
    marker_evidence = read_table(root, str(rel['marker_evidence']))

    required_ann = {'global_cell_id','source_dataset','global_patient_id','global_sample_id',
                    'cell_type_L1','L1_final_display','L2_final_display','L3_final_display'}
    required_r3 = {'global_cell_id','malignancy_final','malignant_vote_count','valid_algorithm_count',
                   'inferCNV_call_normalized','CopyKAT_binary_normalized',
                   'TCfinder_binary_normalized','scMF_prediction'}
    if not required_ann.issubset(ann.columns):
        raise ValueError(f'V2 annotation table missing fields: {sorted(required_ann-set(ann.columns))}')
    if not required_r3.issubset(r3.columns):
        raise ValueError(f'R3 malignancy table missing fields: {sorted(required_r3-set(r3.columns))}')
    if ann.global_cell_id.duplicated().any() or coords.global_cell_id.duplicated().any():
        raise ValueError('Duplicate cell IDs in frozen annotation or UMAP coordinates')
    if len(ann) != 252271:
        raise ValueError(f'Expected frozen V2 annotation size 252271; found {len(ann)}')
    if len(coords) != len(ann) or set(coords.global_cell_id) != set(ann.global_cell_id):
        raise ValueError('Frozen UMAP ID set does not exactly match V2 annotation ID set')
    if not {'umap_1','umap_2'}.issubset(coords.columns):
        raise ValueError('Frozen UMAP coordinates missing umap_1/umap_2')

    v2_ids = set(ann.global_cell_id)
    r3v2 = r3[r3.global_cell_id.isin(v2_ids)].copy()
    if r3v2.global_cell_id.duplicated().any() or len(r3v2) != len(ann):
        raise ValueError('R3 four-method annotation does not map one-to-one to all V2 cell IDs')
    compare = ann[['global_cell_id','malignancy_final','malignant_vote_count','valid_algorithm_count']].merge(
        r3v2[['global_cell_id','malignancy_final','malignant_vote_count','valid_algorithm_count']],
        on='global_cell_id', suffixes=('_v2','_r3'), validate='one_to_one')
    mismatch = {}
    for col in ['malignancy_final','malignant_vote_count','valid_algorithm_count']:
        mismatch[col] = int((compare[f'{col}_v2'].fillna('<NA>').astype(str) !=
                             compare[f'{col}_r3'].fillna('<NA>').astype(str)).sum())
    if any(mismatch.values()):
        raise ValueError(f'V2 row-level algorithm fields disagree with R3 audit: {mismatch}')

    # Use frozen V2 annotations plus the exact-ID-matched completed four-method result.
    plotdata = ann[['global_cell_id','source_dataset','global_patient_id','global_sample_id',
                    'source_sample_id','sample_id_status','cell_type_L1','L1_final_display',
                    'L2_final_display','L3_final_display']].merge(
        r3v2[['global_cell_id','malignancy_final','malignant_vote_count','valid_algorithm_count',
              'inferCNV_call_normalized','CopyKAT_binary_normalized','TCfinder_binary_normalized',
              'scMF_prediction']], on='global_cell_id', validate='one_to_one')
    plotdata = plotdata.merge(coords, on='global_cell_id', validate='one_to_one')
    write_tsv(plotdata, dirs['01_inputs']/'S2_FROZEN_UMAP_ANNOTATION_PLOTTING_DATA.tsv.gz', compress=True)

    # Cohort and source-ID audits; no sample IDs are fabricated.
    source_summary = plotdata.groupby('source_dataset', dropna=False).agg(
        n_cells=('global_cell_id','size'), n_patients_or_donors=('global_patient_id','nunique'),
        n_global_samples=('global_sample_id','nunique'),
        rows_without_global_sample=('global_sample_id',lambda s: int(s.isna().sum()))).reset_index()
    sample_status = plotdata.groupby(['source_dataset','sample_id_status'], dropna=False).size().rename('n_cells').reset_index()
    write_tsv(source_summary, dirs['02_results']/'CELL_SOURCE_COUNTS.tsv')
    write_tsv(sample_status, dirs['02_results']/'SAMPLE_ID_STATUS_AUDIT.tsv')
    composition = plotdata.groupby(['source_dataset','L1_final_display'], observed=True).size().rename('n_cells').reset_index()
    source_n = composition.groupby('source_dataset').n_cells.transform('sum')
    composition['fraction_within_dataset'] = composition.n_cells / source_n
    write_tsv(composition, dirs['02_results']/'CELL_COMPOSITION_BY_DATASET.tsv')

    ep = plotdata[plotdata.cell_type_L1.eq('Epithelial')].copy()
    malignancy_counts = ep.malignancy_final.value_counts(dropna=False).rename_axis('malignancy_final').reset_index(name='n_cells')
    write_tsv(malignancy_counts, dirs['02_results']/'EPITHELIAL_MALIGNANCY_COUNTS.tsv')
    malignancy_by_dataset = ep.groupby(['source_dataset','malignancy_final'], dropna=False).size().rename('n_cells').reset_index()
    malignancy_by_dataset = malignancy_by_dataset.merge(ep.groupby('source_dataset').size().rename('n_epithelial').reset_index(), on='source_dataset')
    malignancy_by_dataset['fraction_within_epithelial'] = malignancy_by_dataset.n_cells / malignancy_by_dataset.n_epithelial
    write_tsv(malignancy_by_dataset, dirs['02_results']/'EPITHELIAL_MALIGNANCY_BY_DATASET.tsv')
    rows = []
    label_fields = [
        ('malignancy_final', ep['malignancy_final'], 'four-method completed result'),
        ('malignancy_display_scope', ann.loc[ann.cell_type_L1.eq('Epithelial'), 'malignancy_display_scope'],
         'V2 display-scope field; not substituted for four-method result'),
    ]
    for field, series, label in label_fields:
        for value, n in series.fillna('<NA>').value_counts(dropna=False).items():
            rows.append({'field':field,'label':value,'n_cells':int(n),'interpretation':label})
    write_tsv(pd.DataFrame(rows), dirs['02_results']/'MALIGNANCY_LABEL_SOURCE_RECONCILIATION.tsv')

    # Four-method calls: use only explicit binary calls; undefined/no-call remains outside the denominator.
    algo_rows = []
    for ds in ['GSE189357','GSE171145','KAP241022']:
        q = ep[ep.source_dataset.eq(ds)]
        for method, (column, positive, negative) in METHOD_COLUMNS.items():
            values = q[column].astype('string').str.strip()
            n_pos = int(values.isin(positive).sum())
            n_neg = int(values.isin(negative).sum())
            n_valid = n_pos + n_neg
            algo_rows.append({'algorithm':method,'source_dataset':ds,
                              'n_epithelial_cells':len(q),'n_malignant_calls':n_pos,
                              'n_nonmalignant_calls':n_neg,'n_valid_calls':n_valid,
                              'n_missing_or_uncertain':len(q)-n_valid,
                              'malignant_call_fraction':n_pos/n_valid if n_valid else np.nan,
                              'call_definition':'existing normalized call; no algorithm rerun'})
    algo_summary = pd.DataFrame(algo_rows)
    write_tsv(algo_summary, dirs['02_results']/'MALIGNANCY_ALGORITHM_CALL_SUMMARY.tsv')
    write_tsv(ep[['global_cell_id','source_dataset','global_patient_id','malignancy_final',
                  'malignant_vote_count','valid_algorithm_count'] + [v[0] for v in METHOD_COLUMNS.values()]],
              dirs['01_inputs']/'MALIGNANCY_ALGORITHM_CALLS_CELL_LEVEL.tsv.gz', compress=True)

    # Existing CNV values are eligible for panel D only after exact match against source-specific H5AD obs fields.
    required_cnv = {'global_cell_id','global_patient_id','source_dataset','cnv_score_existing_frozen'}
    if not required_cnv.issubset(cnv.columns):
        raise ValueError('Existing CNV table missing required provenance fields')
    if cnv.global_cell_id.duplicated().any():
        raise ValueError('Existing CNV table has duplicate global_cell_id')
    cnv_v2 = cnv[cnv.global_cell_id.isin(v2_ids)].copy()
    cnv_v2 = cnv_v2.merge(ann[['global_cell_id','cell_type_L1']], on='global_cell_id', how='left', validate='one_to_one')
    cnv_v2 = cnv_v2[cnv_v2.cell_type_L1.eq('Epithelial')].copy()
    cnv_nonnull = cnv_v2.dropna(subset=['cnv_score_existing_frozen']).copy()
    # Verify score lineage to source-specific frozen H5AD observation fields.
    score_match = {'checked':0,'matched':0,'mismatched':0,'unavailable_source_field':0}
    verified_score_ids = set()
    adata = ad.read_h5ad(paths['h5ad'], backed='r')
    try:
        obs_names = pd.Index(adata.obs_names.astype(str))
        obs_map = pd.Series(np.arange(len(obs_names), dtype=np.int64), index=obs_names)
        score_cells = cnv_nonnull.global_cell_id.tolist()
        bad_ids = [cid for cid in score_cells if cid not in obs_map.index]
        if bad_ids:
            raise ValueError(f'{len(bad_ids)} non-null CNV IDs are missing from H5AD')
        ids_idx = np.array([obs_map[cid] for cid in score_cells], dtype=np.int64)
        obsmeta = adata.obs
        for ds, sub in cnv_nonnull.groupby('source_dataset'):
            col = f'source__{ds}__cnv_score'
            if col not in obsmeta.columns:
                score_match['unavailable_source_field'] += len(sub)
                continue
            idx = np.array([obs_map[cid] for cid in sub.global_cell_id], dtype=np.int64)
            source_vals = pd.to_numeric(obsmeta.iloc[idx][col], errors='coerce').to_numpy(float)
            table_vals = sub.cnv_score_existing_frozen.to_numpy(float)
            ok = np.isfinite(source_vals) & np.isclose(source_vals, table_vals, rtol=0, atol=1e-12)
            score_match['checked'] += len(sub)
            score_match['matched'] += int(ok.sum())
            score_match['mismatched'] += int((~ok).sum())
            verified_score_ids.update(sub.loc[ok, 'global_cell_id'].tolist())
    finally:
        adata.file.close()
    cnv_plot = cnv_nonnull[cnv_nonnull.global_cell_id.isin(verified_score_ids)].copy()
    if score_match['checked'] and score_match['mismatched'] == 0 and score_match['unavailable_source_field'] == 0:
        cnv_status = 'VERIFIED_AGAINST_SOURCE_SPECIFIC_FROZEN_H5AD_COLUMNS'
    elif score_match['checked'] and score_match['mismatched'] == 0:
        cnv_status = 'PARTIALLY_VERIFIED; UNVERIFIED-SOURCE SCORES EXCLUDED'
    else:
        cnv_status = 'NOT_TRACEABLE_OR_VALUE_MISMATCH; PANEL_D_UNAVAILABLE'
        cnv_plot = cnv_plot.iloc[0:0].copy()
    if score_match['checked'] and score_match['mismatched'] == 0:
        cnv_patient = cnv_plot.groupby(['source_dataset','global_patient_id']).agg(
            patient_median_cnv_score=('cnv_score_existing_frozen','median'),
            n_cells_with_existing_score=('global_cell_id','size')).reset_index()
        cnv_patient['scope_note'] = 'descriptive existing score only; not an independent validation or new CNV inference'
    else:
        cnv_patient = pd.DataFrame(columns=['source_dataset','global_patient_id','patient_median_cnv_score','n_cells_with_existing_score','scope_note'])
    write_tsv(cnv_plot[['global_cell_id','global_patient_id','source_dataset','cnv_score_existing_frozen']],
              dirs['01_inputs']/'EXISTING_CNV_SCORED_CELLS.tsv.gz', compress=True)
    write_tsv(cnv_patient, dirs['02_results']/'CNV_SCORE_PATIENT_MEDIANS.tsv')

    marker_values, marker_map, marker_qa = extract_marker_matrix(paths['h5ad'], ann, marker_evidence)
    write_tsv(marker_values, dirs['02_results']/'CANONICAL_MARKER_DOTPLOT_VALUES.tsv')
    write_tsv(marker_map, dirs['02_results']/'CANONICAL_MARKER_MAP.tsv')

    # Plotting table is compact and exact-ID traceable.
    counts = {
        'malignancy': ep.malignancy_final.value_counts().to_dict(),
        'by_dataset': plotdata.groupby('source_dataset').size().to_dict(),
    }
    plot_figure(plotdata, marker_values, cnv_patient, algo_summary, counts, dirs['03_figure'])

    # Inputs and provenance; v17 is used only for graphic conventions, never score data.
    provenance_rows = []
    for key, p in paths.items():
        if key == 'h5ad':
            h5_sha = '6667e4abc84d4523bb055f7304470962df0a98b2f23439b016a091859c069247'
            prov = 'Frozen reference; SHA-256 previously verified PASS in REF01-V2 QA; reopened read-only.'
            digest = h5_sha
        else:
            prov = 'Read-only fixed input; SHA-256 computed in this run.'
            digest = sha256_file(p)
        provenance_rows.append({'asset':key,'logical_path':str(rel[key]).replace('\\','/'),
                                'bytes':p.stat().st_size,'sha256':digest,'provenance':prov})
    provenance_rows.append({'asset':'figure2_v17_reference','logical_path':'provided Figure 2 v17 visual/code reference ZIP',
                            'bytes':args.figure2_v17_zip.stat().st_size,'sha256':sha256_file(args.figure2_v17_zip),
                            'provenance':'Visual style and code reference only; no AUCell scores imported.'})
    write_tsv(pd.DataFrame(provenance_rows), dirs['01_inputs']/'SOURCE_MANIFEST.tsv')

    # Save compact figure inputs and per-source information for reviewer traceability.
    write_tsv(plotdata[['global_cell_id','source_dataset','global_patient_id','global_sample_id',
                        'cell_type_L1','L1_final_display','L2_final_display','L3_final_display',
                        'malignancy_final','malignant_vote_count','valid_algorithm_count',
                        'umap_1','umap_2']],
              dirs['01_inputs']/'FIGURE_S2_PLOTTING_DATA.tsv.gz', compress=True)

    qa = {
        'status': 'PASS_WITH_EXPLICIT_SCOPE_LIMITATIONS',
        'v2_annotation_rows':len(ann), 'v2_unique_cell_ids':int(ann.global_cell_id.nunique()),
        'umap_rows':len(coords), 'umap_id_set_exact':True,
        'r3_malignancy_rows_matched_to_v2':len(r3v2), 'r3_id_map_one_to_one':True,
        'r3_v2_field_mismatches':mismatch,
        'malignancy_final_counts_in_v2_subset':{str(k):int(v) for k,v in ep.malignancy_final.value_counts().items()},
        'v2_display_scope_counts_within_epithelial_rows':{str(k):int(v) for k,v in ann.loc[ann.cell_type_L1.eq('Epithelial'),'malignancy_display_scope'].fillna('<NA>').value_counts().items()},
        'cnv_provenance_status':cnv_status, 'cnv_score_value_comparison':score_match,
        'cnv_nonnull_cells_v2':len(cnv_nonnull),'cnv_patient_medians':len(cnv_patient),
        'marker_extraction':marker_qa,
        'patient_source_summary':source_summary.to_dict('records'),
        'no_kpy_score_recomputed':True, 'no_malignancy_algorithm_rerun':True,
        'no_integration_or_umap_recomputed':True, 'h5ad_writeback':False,
        'figure2_v17_scores_used':False,
    }
    (dirs['05_review']/'QA_REPORT.json').write_text(json.dumps(qa,ensure_ascii=False,indent=2),encoding='utf-8')
    (dirs['05_review']/'METHODS_AND_SCOPE.md').write_text(
        '# Figure S2 methods and scope\n\n'
        'This is a descriptive rendering of the frozen REF01-V2 analysis view. Panel A uses the frozen V2 L1 display labels and exact frozen UMAP coordinates. Panel B uses the completed four-method `malignancy_final` field from the R3 final annotation table, joined one-to-one by `global_cell_id` to the V2 retained-cell universe; the field values and vote counts were checked against the corresponding fields carried in the V2 row-level table. The separate V2 `malignancy_display_scope` field has a different distribution and is retained separately rather than treated as equivalent. No classifier was rerun and no label was changed.\n\n'
        'Panel C extracts only the pre-existing canonical marker genes from the normalized/log1p H5AD `X` matrix in read-only backed mode. Means and detection fractions are descriptive pooled summaries across the fixed V2 cells; no differential expression or new cell typing was performed. T and NK, and B and plasma, are combined only for the compact marker display to match the broad V2 L1 view.\n\n'
        'Panel D shows patient-level medians of pre-existing CNV scores only if every plotted cell score matches its source-specific frozen H5AD observation field. It is descriptive and is not independent validation. Cohorts without a traceable score are shown as unavailable. Panel E shows each existing algorithm\'s malignant-call fraction among its explicit valid calls within V2 epithelial cells; missing, undefined, or uncertain calls are excluded and reported in the accompanying table. This is not a new majority-vote computation.\n\n'
        'Figure 2 v17 was used only as a visual reference. Its AUCell scores were not used. No Kpy scores, clustering, integration, UMAP, malignancy calls, patient labels, or clinical outcomes were recomputed. The reference H5AD was never modified.\n', encoding='utf-8')

    # Run QA summary and result tables.
    lines = [
        'KPY_SUPP_FIGS2_SINGLE_CELL_CHARACTERIZATION_R1',
        f"V2 cells: {len(ann):,}; unique IDs: {ann.global_cell_id.nunique():,}",
        f"Cohorts: {plotdata.source_dataset.value_counts().to_dict()}",
        f"V2-retained epithelial cells: {len(ep):,}",
        f"Four-method final labels: {counts['malignancy']}",
        f"V2-to-R3 mismatch counts: {mismatch}",
        f"CNV status: {cnv_status}; value check: {score_match}",
        f"Marker exact matches: {marker_qa['marker_symbols_exactly_matched']}/{marker_qa['marker_candidates']}",
        'No scores or classifiers were recomputed; H5AD read-only; no writeback.',
    ]
    (dirs['05_review']/'RUN_SUMMARY.txt').write_text('\n'.join(lines)+'\n',encoding='utf-8')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, LinearSegmentedColormap

ROOT = Path(__file__).resolve().parents[1]
OUTDIR = ROOT / '03_figure'
RESDIR = ROOT / '02_results'
OUTDIR.mkdir(parents=True, exist_ok=True)

MAIN10 = [
    'T cell', 'Macrophage', 'NK cell', 'B cell', 'Plasma cell',
    'Mast cell', 'Monocyte', 'Fibroblast/CAF', 'Endothelial', 'Other myeloid'
]

FORCED_CANDIDATES = [
    'MIF-CD74_CXCR4', 'MIF-CD74_CXCR2', 'MIF-CD44_CD74',
    'MDK-NCL', 'MDK-LRP1'
]
OPTIONAL_CANDIDATES = ['SPP1-CD44']


def load_tables():
    high = pd.read_csv(RESDIR / 'liana_high_interactions.tsv.gz', sep='\t')
    low = pd.read_csv(RESDIR / 'liana_low_interactions.tsv.gz', sep='\t')
    h = high[['ligand','receptor','receptor_complex','target','lr_probs','cellchat_pvals','lrs_to_keep']].rename(
        columns={'lr_probs':'lr_high','cellchat_pvals':'p_high','lrs_to_keep':'keep_high'}
    )
    l = low[['ligand','receptor','receptor_complex','target','lr_probs','cellchat_pvals','lrs_to_keep']].rename(
        columns={'lr_probs':'lr_low','cellchat_pvals':'p_low','lrs_to_keep':'keep_low'}
    )
    df = h.merge(l, on=['ligand','receptor','receptor_complex','target'], how='inner')
    df = df[df['target'].isin(MAIN10)].copy()
    df['interaction_label'] = df['ligand'].astype(str) + '-' + df['receptor_complex'].astype(str)
    df['delta'] = df['lr_high'] - df['lr_low']
    df['mean_lr'] = (df['lr_high'] + df['lr_low']) / 2.0
    df['abs_delta'] = df['delta'].abs()
    # Use interactions kept by LIANA in both groups and significant in at least one group.
    df = df[df['keep_high'].fillna(False) & df['keep_low'].fillna(False)].copy()
    df = df[(df['p_high'] < 0.05) | (df['p_low'] < 0.05)].copy()
    return df


def pick_main_rows(df, n_pos=8, n_neg=6, mean_thr=0.01):
    agg = (df.groupby('interaction_label', as_index=False)
             .agg(max_delta=('delta','max'),
                  min_delta=('delta','min'),
                  max_abs_delta=('abs_delta','max'),
                  max_mean=('mean_lr','max')))
    agg = agg[agg['max_mean'] >= mean_thr].copy()

    pos = agg[agg['max_delta'] > 0].sort_values(['max_delta','max_mean'], ascending=[False, False]).head(n_pos)
    neg = agg[agg['min_delta'] < 0].sort_values(['min_delta','max_mean'], ascending=[True, False]).head(n_neg)
    labels = pos['interaction_label'].tolist() + neg['interaction_label'].tolist()
    # preserve order, deduplicate
    labels = list(dict.fromkeys(labels))
    return labels, agg


def pick_candidate_rows(df):
    available = set(df['interaction_label'])
    labels = [x for x in FORCED_CANDIDATES if x in available]
    # only keep optional SPP1 if there is measurable support
    for opt in OPTIONAL_CANDIDATES:
        sub = df[df['interaction_label'] == opt]
        if not sub.empty and sub['mean_lr'].max() >= 0.001:
            labels.append(opt)
    return labels


def build_plot_df(df, labels):
    sub = df[df['interaction_label'].isin(labels)].copy()
    all_rows = pd.MultiIndex.from_product([labels, MAIN10], names=['interaction_label','target']).to_frame(index=False)
    sub = all_rows.merge(sub, on=['interaction_label','target'], how='left')
    sub['mean_lr'] = sub['mean_lr'].fillna(0)
    sub['delta'] = sub['delta'].fillna(0)
    sub['lr_high'] = sub['lr_high'].fillna(0)
    sub['lr_low'] = sub['lr_low'].fillna(0)
    return sub


def sort_main_labels(sub):
    summary = (sub.groupby('interaction_label', as_index=False)
                 .agg(max_delta=('delta','max'), min_delta=('delta','min'), max_abs_delta=('abs_delta','max') if 'abs_delta' in sub.columns else ('delta', lambda s: s.abs().max()),
                      mean_signal=('mean_lr','max')))
    pos = summary[summary['max_delta'] > 0].sort_values(['max_delta','mean_signal'], ascending=[False, False])
    neg = summary[summary['min_delta'] < 0].sort_values(['min_delta','mean_signal'], ascending=[True, False])
    return pos['interaction_label'].tolist() + neg['interaction_label'].tolist()


def bubble_plot(plot_df, title, outfile_stem, y_order=None, annotate=False):
    if y_order is None:
        y_order = list(dict.fromkeys(plot_df['interaction_label'].tolist()))
    plot_df = plot_df.copy()
    plot_df['target'] = pd.Categorical(plot_df['target'], categories=MAIN10, ordered=True)
    plot_df['interaction_label'] = pd.Categorical(plot_df['interaction_label'], categories=y_order, ordered=True)
    plot_df = plot_df.sort_values(['interaction_label','target'])

    x_labels = MAIN10
    y_labels = y_order
    x_map = {k:i for i,k in enumerate(x_labels)}
    y_map = {k:i for i,k in enumerate(y_labels)}
    xs = plot_df['target'].map(x_map).to_numpy()
    ys = plot_df['interaction_label'].map(y_map).to_numpy()

    size_raw = plot_df['mean_lr'].to_numpy(dtype=float)
    color_raw = plot_df['delta'].to_numpy(dtype=float)
    # size scaling
    if np.nanmax(size_raw) > 0:
        sizes = 30 + 950 * (size_raw / np.nanmax(size_raw))
    else:
        sizes = np.repeat(30.0, len(size_raw))

    # Diverging palette centered at zero.
    vmax = np.nanmax(np.abs(color_raw))
    if not np.isfinite(vmax) or vmax <= 0:
        vmax = 1e-6
    norm = TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)
    cmap = LinearSegmentedColormap.from_list('blue_white_red', ['#2166AC', '#F7F7F7', '#B2182B'], N=256)

    fig_w = max(8.8, 0.72 * len(x_labels) + 2.2)
    fig_h = max(5.2, 0.42 * len(y_labels) + 2.4)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    sc = ax.scatter(xs, ys, s=sizes, c=color_raw, cmap=cmap, norm=norm,
                    edgecolors='black', linewidths=0.35)

    ax.set_xlim(-0.5, len(x_labels)-0.5)
    ax.set_ylim(-0.5, len(y_labels)-0.5)
    ax.set_xticks(range(len(x_labels)))
    ax.set_xticklabels(x_labels, rotation=40, ha='right', fontsize=9)
    ax.set_yticks(range(len(y_labels)))
    ax.set_yticklabels(y_labels, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel('Receiver cell type', fontsize=10)
    ax.set_ylabel('Ligand–receptor pair', fontsize=10)
    ax.set_title(title, fontsize=12, weight='bold', pad=12)
    ax.set_axisbelow(True)
    ax.grid(True, linestyle='--', linewidth=0.4, alpha=0.45)

    if annotate:
        for _, r in plot_df.iterrows():
            if r['mean_lr'] <= 0:
                continue
            x = x_map[str(r['target'])]
            y = y_map[str(r['interaction_label'])]
            ax.text(x, y, f"{r['delta']:.3f}", ha='center', va='center', fontsize=6)

    cbar = fig.colorbar(sc, ax=ax, fraction=0.045, pad=0.03)
    cbar.set_label('High − Low LIANA lr_probs', fontsize=9)
    cbar.ax.tick_params(labelsize=8)

    # manual size legend
    legend_vals = np.quantile(size_raw[size_raw > 0], [0.35, 0.65, 0.9]) if np.any(size_raw > 0) else np.array([0.1,0.2,0.3])
    legend_vals = np.unique(np.round(legend_vals, 3))
    handles = []
    labels = []
    for v in legend_vals:
        s = 30 + 950 * (v / np.nanmax(size_raw)) if np.nanmax(size_raw) > 0 else 30
        handles.append(ax.scatter([], [], s=s, facecolors='none', edgecolors='black', linewidths=0.5))
        labels.append(f'{v:.3f}')
    fig.legend(handles, labels, title='Mean lr_probs ((High+Low)/2)', scatterpoints=1,
               frameon=True, fontsize=8, title_fontsize=8, loc='lower center',
               bbox_to_anchor=(0.5, -0.01), ncol=len(labels), borderaxespad=0.0)

    fig.tight_layout(rect=[0, 0.06, 1, 1])
    png = OUTDIR / f'{outfile_stem}.png'
    pdf = OUTDIR / f'{outfile_stem}.pdf'
    svg = OUTDIR / f'{outfile_stem}.svg'
    fig.savefig(png, dpi=300, bbox_inches='tight', facecolor='white')
    fig.savefig(pdf, bbox_inches='tight', facecolor='white')
    fig.savefig(svg, bbox_inches='tight', facecolor='white')
    plt.close(fig)
    return png, pdf, svg


def main():
    df = load_tables()
    # Main differential version
    main_labels, agg = pick_main_rows(df, n_pos=8, n_neg=6, mean_thr=0.01)
    main_df = build_plot_df(df, main_labels)
    main_df['abs_delta'] = main_df['delta'].abs()
    main_order = sort_main_labels(main_df)
    main_df['row_direction'] = np.where(main_df['interaction_label'].astype(str).isin(main_order[:8]), 'High>Low', 'Low>High')
    main_df.to_csv(RESDIR / 'figure3b_main_plotting_data.tsv', sep='\t', index=False)
    agg.to_csv(RESDIR / 'figure3b_interaction_label_ranking.tsv', sep='\t', index=False)
    bubble_plot(
        main_df,
        title='Figure 3B. Top differential ligand–receptor interactions\nHigh- vs Low-upKpy malignant cells (main 10 receiver groups)',
        outfile_stem='Figure3B_LIANA_top_differential',
        y_order=main_order,
        annotate=False,
    )

    # Candidate-focused version for downstream Figure 3C choice
    cand_labels = pick_candidate_rows(df)
    cand_df = build_plot_df(df, cand_labels)
    cand_df['abs_delta'] = cand_df['delta'].abs()
    # order by strongest positive differential among candidate axes
    cand_order = (cand_df.groupby('interaction_label', as_index=False)
                    .agg(max_delta=('delta','max'), max_mean=('mean_lr','max'))
                    .sort_values(['max_delta','max_mean'], ascending=[False, False])['interaction_label'].tolist())
    cand_df.to_csv(RESDIR / 'figure3b_candidate_plotting_data.tsv', sep='\t', index=False)
    bubble_plot(
        cand_df,
        title='Figure 3B candidate-focused view\nMIF / MDK (±SPP1) ligand–receptor axes across receiver cells',
        outfile_stem='Figure3B_LIANA_candidate_axes',
        y_order=cand_order,
        annotate=False,
    )

    # Write concise summary for quick review.
    summary_lines = []
    summary_lines.append('Figure 3B main differential rows:')
    for lab in main_order:
        sub = main_df[main_df['interaction_label'] == lab]
        row = sub.loc[sub['delta'].abs().idxmax()]
        summary_lines.append(f"- {lab}: strongest receiver={row['target']}, High={row['lr_high']:.4f}, Low={row['lr_low']:.4f}, delta={row['delta']:.4f}")
    summary_lines.append('')
    summary_lines.append('Figure 3B candidate-focused rows:')
    for lab in cand_order:
        sub = cand_df[cand_df['interaction_label'] == lab]
        row = sub.loc[sub['delta'].abs().idxmax()]
        summary_lines.append(f"- {lab}: strongest receiver={row['target']}, High={row['lr_high']:.4f}, Low={row['lr_low']:.4f}, delta={row['delta']:.4f}")
    (ROOT / '05_review' / 'FIGURE3B_SUMMARY.txt').write_text('\n'.join(summary_lines), encoding='utf-8')
    print('\n'.join(summary_lines))

if __name__ == '__main__':
    main()

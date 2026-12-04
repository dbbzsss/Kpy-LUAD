from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib import gridspec

ROOT = Path(__file__).resolve().parents[1]
base = ROOT / '02_results'
out = ROOT

plot_df = pd.read_csv(base/'FIGURE3G_PLOTTING_DATA.tsv', sep='\t')
comp = pd.read_csv(base/'PROGENY_PAIRED_HIGH_LOW_COMPARISON.tsv', sep='\t')

row_order = ['VEGF','Hypoxia','MAPK','EGFR','JAK-STAT','TNFa','NFkB','p53','WNT','Trail','PI3K','Estrogen','TGFb','Androgen']
label_map = {
    'VEGF':'VEGF', 'Hypoxia':'Hypoxia', 'MAPK':'MAPK', 'EGFR':'EGFR', 'JAK-STAT':'JAK–STAT',
    'TNFa':'TNF-α', 'NFkB':'NF-κB', 'p53':'p53', 'WNT':'WNT', 'Trail':'TRAIL',
    'PI3K':'PI3K', 'Estrogen':'Estrogen', 'TGFb':'TGF-β', 'Androgen':'Androgen'
}
comp['sig'] = comp['significance'].fillna('')
comp = comp.set_index('pathway').loc[row_order].reset_index()
comp['row_label'] = comp['pathway'].map(label_map) + comp['sig'].apply(lambda x: f' {x}' if x else '')
row_labels = comp['row_label'].tolist()

heat = plot_df.pivot(index='pathway', columns='group', values='z_activity').reindex(index=row_order, columns=['Low-upKpy','High-upKpy'])
fig_table = heat.reset_index().merge(comp[['pathway','delta_high_minus_low_mean','paired_wilcoxon_fdr_bh','effective_response_genes']], on='pathway', how='left')
fig_table.to_csv(out/'02_results'/'Figure3G_compact_plot_data.tsv', sep='\t', index=False)

max_abs = float(np.nanmax(np.abs(heat.values)))
vlim = max(0.4, np.ceil(max_abs/0.05)*0.05)

fig = plt.figure(figsize=(7.15, 4.85), dpi=300)
gs = gridspec.GridSpec(1, 3, width_ratios=[3.45, 1.35, 0.18],
                       left=0.17, right=0.975, bottom=0.16, top=0.90, wspace=0.25)

ax = fig.add_subplot(gs[0,0])
cmap = colors.LinearSegmentedColormap.from_list('custom_div', ['#3569b0','#f5f5f5','#cc2f3f'])
im = ax.imshow(heat.values, aspect='auto', cmap=cmap, vmin=-vlim, vmax=vlim, origin='upper')
for i in range(heat.shape[0]+1):
    ax.axhline(i-0.5, color='white', lw=0.75)
for j in range(heat.shape[1]+1):
    ax.axvline(j-0.5, color='white', lw=0.75)
ax.set_xticks([0,1])
ax.set_xticklabels(['Low-upKpy','High-upKpy'], fontsize=10)
ax.set_yticks(np.arange(len(row_order)))
ax.set_yticklabels(row_labels, fontsize=9.5)
ax.tick_params(length=0)
for s in ax.spines.values():
    s.set_visible(False)
ax.set_title('PROGENy pathway activity', fontsize=12, fontweight='bold', pad=10)

ax2 = fig.add_subplot(gs[0,1])
y = np.arange(len(row_order))
delta = comp['delta_high_minus_low_mean'].to_numpy()
colors_bar = np.where(delta >= 0, '#c95f51', '#5b84c4')
ax2.barh(y, delta, color=colors_bar, height=0.64)
ax2.axvline(0, color='#555555', lw=0.8)
ax2.set_ylim(len(row_order)-0.5, -0.5)
ax2.set_yticks(y)
ax2.set_yticklabels([])
ax2.tick_params(axis='y', left=False)
xmin = min(-0.45, np.floor(delta.min()/0.1)*0.1)
xmax = max(1.1, np.ceil(delta.max()/0.1)*0.1)
ax2.set_xlim(xmin, xmax)
ax2.set_xlabel('Δ High−Low', fontsize=9)
ax2.tick_params(axis='x', labelsize=8)
for s in ['top','right','left']:
    ax2.spines[s].set_visible(False)
ax2.spines['bottom'].set_color('#888888')
ax2.set_title('Paired mean\ndifference', fontsize=10, pad=8)
for yi, d, fdr, sig in zip(y, delta, comp['paired_wilcoxon_fdr_bh'], comp['sig']):
    if sig:
        x = d + (0.03 if d >= 0 else -0.03)
        ha = 'left' if d >= 0 else 'right'
        txt = f'{fdr:.2g}' if fdr < 0.001 else f'{fdr:.4f}'.rstrip('0').rstrip('.')
        ax2.text(x, yi, f'FDR={txt}', va='center', ha=ha, fontsize=7.2, color='#333333')

cax = fig.add_subplot(gs[0,2])
cb = fig.colorbar(im, cax=cax)
cb.set_label('z activity', fontsize=9)
cb.ax.tick_params(labelsize=8)
for s in cax.spines.values():
    s.set_visible(False)

fig.text(0.17, 0.06,
         'Asterisks indicate BH-adjusted paired Wilcoxon significance across 14 pathways.',
         fontsize=8.2, ha='left', color='#333333')

for ext in ['png','pdf','svg']:
    fig.savefig(out/'03_figure'/f'Figure3G_PROGENy_heatmap_compact.{ext}', bbox_inches='tight')

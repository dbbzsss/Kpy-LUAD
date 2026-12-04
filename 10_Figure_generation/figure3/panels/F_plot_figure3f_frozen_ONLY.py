#!/usr/bin/env python3
"""Plot-only Figure 3F from frozen R1 TF statistics. Does not recompute ULM or select TFs.
Requires pandas, numpy, matplotlib. Execute: python 04_code/plot_figure3f_frozen_ONLY.py
"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.cm import ScalarMappable

root=Path(__file__).resolve().parents[1]
dat=pd.read_csv(root/'02_results/Figure3F_dotplot_data.tsv',sep='\t')
tfs=pd.read_csv(root/'02_results/selected_TFs_and_selection_evidence.tsv',sep='\t')['TF'].tolist()
# Original plot has nine frozen L3 states in numerical order.
dat=dat.sort_values('state_order')
states=(dat[['analysis_id','state_order','state_plot_label','module']]
          .drop_duplicates('analysis_id').sort_values('state_order'))
state_ids=states['analysis_id'].tolist()
stat_map={v:i for i,v in enumerate(state_ids)}
tf_map={v:i for i,v in enumerate(tfs)}
plot=dat[dat['TF'].isin(tf_map) & dat['analysis_id'].isin(stat_map)].copy()
assert plot['TF'].nunique()==len(tfs)==20 and plot['analysis_id'].nunique()==9
plot['x']=plot['analysis_id'].map(stat_map)
plot['y']=plot['TF'].map(tf_map)
score=plot['display_activity'].to_numpy()
size=plot['dot_size_concordant_targets'].clip(lower=0).fillna(0).to_numpy()
fig,ax=plt.subplots(figsize=(10.6,5.3),dpi=300)
fig.subplots_adjust(left=.11,right=.87,top=.88,bottom=.19)
lim=max(4, float(np.nanmax(np.abs(score))))
norm=TwoSlopeNorm(vmin=-lim,vcenter=0,vmax=lim)
sc=ax.scatter(plot['x'],plot['y'],s=7+size*5.0,c=score,cmap='RdBu_r',norm=norm,alpha=.92,edgecolors='none')
for split in [2.5,5.5]:ax.axvline(split,c='#8190A2',lw=.9)
ax.set_xticks(range(9));ax.set_xticklabels(states['state_plot_label'].tolist(),rotation=34,ha='right',fontsize=8.2)
ax.set_yticks(range(len(tfs)));ax.set_yticklabels(tfs,fontsize=8.5)
ax.set_ylim(len(tfs)-.5,-.5);ax.set_xlim(-.5,8.5);ax.grid(color='#E9EDF2',linewidth=.55)
ax.set_axisbelow(True);ax.tick_params(length=0)
for s in ax.spines.values():s.set_visible(False)
cb=fig.colorbar(sc,ax=ax,fraction=.03,pad=.035);cb.set_label('ULM activity statistic',fontsize=9)
# Text belongs in figure legend, not in-figure title.
ax.text(1,1.03,'MIF · macrophages',ha='center',transform=ax.get_xaxis_transform(),fontsize=9,weight='bold')
ax.text(4,1.03,'MIF · dendritic cells',ha='center',transform=ax.get_xaxis_transform(),fontsize=9,weight='bold')
ax.text(7,1.03,'MDK · fibroblasts',ha='center',transform=ax.get_xaxis_transform(),fontsize=9,weight='bold')
for n in [10,30,60]: ax.scatter([],[],s=7+n*5.0,c='#ABB7C5',label=f'{n} targets')
ax.legend(title='Direction-concordant DE regulon targets',loc='lower left',bbox_to_anchor=(1.06,.11),frameon=False,fontsize=7,title_fontsize=7)
out=root/'03_figure';out.mkdir(exist_ok=True)
for ext in ['png','pdf','svg']:
    fig.savefig(out/f'Figure3F_frozen_results_compact.{ext}',dpi=320,bbox_inches='tight',pad_inches=.06)
print('Wrote plot-only 3F figure, without changing ULM statistics')

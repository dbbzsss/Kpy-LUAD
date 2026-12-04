#!/usr/bin/env python3
"""Regenerate data-faithful Figure 3A and 3C from packaged original TSVs.
Usage: python 04_code/plot_figure3A_3C.py
No invented model values or refitted statistical tests.
"""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.lines import Line2D
from matplotlib import gridspec

ROOT=Path(__file__).resolve().parents[1]
IN=ROOT/'01_inputs'
OUT=ROOT/'03_figure'
OUT.mkdir(parents=True, exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42,'ps.fonttype':42,'savefig.facecolor':'white'})
coral='#C65356'; blue='#2F76B5'; dark='#24344A'; gray='#8894A3'; slate='#E8ECF0';

def save(fig, stem):
    for ext in ('png','pdf','svg'):
        fig.savefig(OUT/f'{stem}.{ext}', dpi=350, bbox_inches='tight', pad_inches=0.07)
    plt.close(fig)

# --------------------- A: network-level comparison -----------------------
a=pd.read_csv(IN/'network_receiver_high_low_comparison.tsv',sep='\t')
assert a.shape[0]==15 and a.target.nunique()==15
assert np.allclose(a['count_delta_high_minus_low'],a['count_High-upKpy']-a['count_Low-upKpy'])
assert np.allclose(a['weight_delta_high_minus_low'],a['weight_High-upKpy']-a['weight_Low-upKpy'])
a=a.sort_values('weight_High-upKpy',ascending=False).reset_index(drop=True)
Y=np.arange(len(a))
fig=plt.figure(figsize=(9.25,5.25))
gs=fig.add_gridspec(1,2,width_ratios=[1,1.14],left=0.29,right=0.985,top=0.745,bottom=0.175,wspace=.13)
ax1=fig.add_subplot(gs[0,0]); ax2=fig.add_subplot(gs[0,1],sharey=ax1)

for ax in (ax1,ax2):
    ax.set_ylim(len(a)-.5,-.5)
    for yy in Y[::2]:
        ax.axhspan(yy-.5, yy+.5, facecolor='#F5F7F9',zorder=0)
    ax.set_yticks(Y)
    ax.grid(axis='x',color='#E6E8EB',linewidth=.65,zorder=0)
    ax.tick_params(axis='both',length=0, labelsize=9, pad=6)
    for s in ax.spines.values(): s.set_visible(False)

for ax,hcol,lcol in [(ax1,'count_High-upKpy','count_Low-upKpy'),(ax2,'weight_High-upKpy','weight_Low-upKpy')]:
    h=a[hcol].to_numpy();l=a[lcol].to_numpy()
    equal=np.isclose(h,l)
    yl=Y.astype(float)-np.where(equal,.10,0.)
    yh=Y.astype(float)+np.where(equal,.10,0.)
    for i in Y:
        ax.plot([l[i],h[i]],[yl[i],yh[i]],color='#AAB3BF',lw=2.1,zorder=2)
    ax.scatter(l,yl,color=blue,s=43,edgecolor='white',linewidth=.55,zorder=4)
    ax.scatter(h,yh,color=coral,s=43,edgecolor='white',linewidth=.55,zorder=5)
ax1.set_yticklabels(a.target, fontsize=9,ha='right',color=dark)
ax2.tick_params(labelleft=False)
for txt in ax1.get_yticklabels():
    if txt.get_text() in ('Macrophage','Dendritic cell','Fibroblast/CAF'):
        txt.set_fontweight('bold')
ax1.set_xlim(0,35); ax1.set_xticks([0,10,20,30])
ax2.set_xlim(0,0.60); ax2.set_xticks([0,.15,.30,.45,.60])
ax1.set_title('Retained interactions',fontsize=11.5,color=dark,loc='left',fontweight='bold',pad=10)
ax2.set_title('Aggregate communication weight',fontsize=11.5,color=dark,loc='left',fontweight='bold',pad=10)
ax1.set_xlabel('Number of interactions',fontsize=9.2,labelpad=8)
ax2.set_xlabel('Summed CellChat probability',fontsize=9.2,labelpad=8)
fig.text(.027,.96,'A',fontsize=20,fontweight='bold',ha='left',va='top',color=dark)
fig.text(.082,.957,'Outgoing signaling from upKpy-stratified malignant cells',fontsize=13,fontweight='bold',va='top',color=dark)
fig.text(.082,.897,'Identical receiver groups and axes for both sender states',fontsize=9.2,va='top',color='#637389')
handles=[Line2D([0],[0],marker='o',ls='None',markersize=7.5,color=coral,label='High-upKpy'),
         Line2D([0],[0],marker='o',ls='None',markersize=7.5,color=blue,label='Low-upKpy')]
fig.legend(handles=handles,loc='upper right',bbox_to_anchor=(.975,.905),frameon=False,ncol=2,fontsize=9,handletextpad=.3,columnspacing=1.3)
fig.text(.29,.055,'Pooled CellChat estimates across three cohorts; descriptive, not patient-level group tests.',
         color='#5F6B79',fontsize=8.4,ha='left')
save(fig,'Figure3A_revised_network_dumbbell')

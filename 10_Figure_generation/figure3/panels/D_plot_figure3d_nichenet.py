#!/usr/bin/env python3
"""Reproducible Figure 3D redraw closely matching the previously approved concept.

Inputs are exact tables from KPY_FIG3E_NICHENET_R2_L3_HIERARCHY_20261026T005903Z.
No illustrated/mock expression or target weights are used.

Interpretation:
 - Prior weight w(ligand,target) is NicheNet ligand-target weight; it is not a
   receptor-specific estimate and does not depend on receiver cell state.
 - Display color level = w(ligand,target) / highest w among displayed genes for
   that ligand * target transcript detection fraction in that receiver state.
 - A black dot means gene was in that L3 state's upregulated DEG set AND was
   detected in >= 10% of its cells. This does not imply causal induction.
 - Light background means no recorded weight or transcript detection.

This purpose-built visual index is not the native NicheNet regulatory potential,
not an inferred CellChat communication probability, and not a statistical test.
"""
from pathlib import Path
import argparse
import hashlib
import shutil

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import patches, colors

HERE = Path(__file__).resolve().parents[1]
SOURCE = HERE / '01_inputs'
RESULTS = HERE / '02_results'
FIGS = HERE / '03_figure'
for path in [RESULTS, FIGS]:
    path.mkdir(exist_ok=True, parents=True)

STATES = [
    ('MAC_01', 'SPP1/TREM2\nTAM', 'MIF', 'TAM'),
    ('MAC_04', 'SELENOP/FOLR2\nMac', 'MIF', 'TAM'),
    ('MAC_05', 'APOE/GPNMB\nTAM', 'MIF', 'TAM'),
    ('DC_03',  'GZMB/LILRA4\npDC', 'MIF', 'DC'),
    ('DC_04',  'LAMP3/CCR7\nDC', 'MIF', 'DC'),
    ('DC_01',  'CCL17\ncDC2', 'MIF', 'DC'),
    ('CAF_01', 'COL11A1/CTHRC1\nCAF', 'MDK', 'CAF'),
    ('CAF_06', 'HAS1/SERPINE1\nFib', 'MDK', 'CAF'),
    ('CAF_03', 'PI16/OGN\nFib', 'MDK', 'CAF'),
]

# Only genes found in R2's selected-target pool. Group headers are display
# organization, not a new GO enrichment analysis.
GENE_GROUPS = [
    ('Immune /\ninflammatory', ['CXCL8', 'IL1B', 'IL6', 'FOS'], '#FBE3E7', '#A63D51'),
    ('Migration /\nremodeling', ['VEGFA', 'MMP2', 'MMP9', 'CD44'], '#FCEBD9', '#B57633'),
    ('ECM /\nadhesion', ['MMP13', 'MMP1', 'PLAU', 'VCAN'], '#E0F1F0', '#2A8175'),
    ('Signaling /\nstress', ['CCND1', 'CDKN1B', 'TPCN1', 'EGR1', 'JUN', 'BCL2L1', 'MYC', 'ANGPTL4'], '#E9E7F8', '#6250A5'),
    ('Other pDC\nselected targets', ['TRIM39', 'KCNK10', 'FUZ', 'ID1'], '#F0F0F0', '#626872'),
]

all_targets = [g for _, gs, _, _ in GENE_GROUPS for g in gs]
assert len(all_targets) == len(set(all_targets))

prior = pd.read_csv(SOURCE / 'l3_nichenet_ligand_target_all.tsv.gz', sep='\t')
state_data = pd.read_csv(SOURCE / 'l3_figure3e_plot_data.tsv.gz', sep='\t')
column_metadata = pd.read_csv(SOURCE / 'l3_figure_column_label_map.tsv', sep='\t')

# all selected genes must occur in R2 target registry
assert set(all_targets).issubset(set(state_data['target'])), 'A displayed target is missing from R2 plot_data'
assert {s[0] for s in STATES}.issubset(set(state_data.analysis_id))

# Prior weight is invariant across L3 states for given ligand + target.
dev = prior.groupby(['ligand', 'target'])['regulatory_potential'].agg(['min','max'])
assert np.allclose(dev['min'].to_numpy(), dev['max'].to_numpy(), rtol=0, atol=1e-12)
prior_dict = prior.groupby(['ligand','target'])['regulatory_potential'].first().to_dict()
lookup = state_data.set_index(['analysis_id', 'target'])

vmax = {}
for lig in ['MIF', 'MDK']:
    vals = [prior_dict[(lig,g)] for g in all_targets if (lig,g) in prior_dict]
    vmax[lig] = float(max(vals))

nrows, ncols = len(all_targets), len(STATES)
indices = []
valmat = np.full((nrows,ncols), np.nan, dtype=float)
raw_weights = np.full((nrows,ncols), np.nan, dtype=float)
fractions = np.full((nrows,ncols), np.nan, dtype=float)
dotmat = np.zeros((nrows,ncols), dtype=bool)

for j, (aid, lab, ligand, group) in enumerate(STATES):
    for i, gene in enumerate(all_targets):
        if (aid,gene) not in lookup.index:
            raise RuntimeError(f'Missing receiver gene {aid} / {gene} in R2')
        row = lookup.loc[(aid,gene)]
        f = float(row['fraction_detected']) if pd.notna(row['fraction_detected']) else 0.0
        w = prior_dict.get((ligand,gene),np.nan)
        signal = (float(w) / vmax[ligand] * f) if pd.notna(w) and f>0 else np.nan
        valmat[i,j] = signal
        raw_weights[i,j] = w
        fractions[i,j] = f
        up = bool(row['target_in_state_up_DE_geneset'])
        dot = bool(up and f >= .10 and pd.notna(w))
        dotmat[i,j] = dot
        indices.append(dict(
            gene=gene, receiver_L3=column_metadata.set_index('analysis_id').loc[aid,'L3_final_display'],
            analysis_id=aid, axis_label=f'{ligand} -> {group}', ligand=ligand,
            NicheNet_prior_weight=w, receiver_detection_fraction=f,
            relative_expression_weighted_support=signal,
            is_state_up_DE=up, dot_shown=dot,
        ))

pd.DataFrame(indices).to_csv(RESULTS/'Figure3D_concept_matched_values.tsv',sep='\t',index=False)
pd.DataFrame(valmat,index=all_targets,columns=[s[0] for s in STATES]).to_csv(RESULTS/'Figure3D_display_matrix.tsv',sep='\t')

# Actual figure: three grouped bands, real frozen L3 subcolumns, target genes,
# functional category bars and black supported-target markers; no illustrations.
fig = plt.figure(figsize=(16.2, 10.1), dpi=240, facecolor='white')

# Layout based on fixed axes positions for reproducible SVG/PDF geometry.
mx, my, mw, mh = 0.255, 0.165, 0.665, 0.642
ax = fig.add_axes([mx, my, mw, mh])
ax.set_xlim(-.5, ncols-.5)
ax.set_ylim(nrows-.5, -.5)
ax.axis('off')

# Context stripes and cells: differences arise only from real R2 weights/expression.
for j,(aid,lab,lig,grp) in enumerate(STATES):
    bg = '#FEF3F2' if lig=='MIF' else '#ECF4FC'
    for i,g in enumerate(all_targets):
        y,x = i-.5,j-.5
        signal = valmat[i,j]
        if np.isfinite(signal):
            # The hue identifies ligand; saturation encodes an expression-weighted
            # form of the same ligand-target prior, not a separate NicheNet run.
            cmap = plt.cm.Reds if lig=='MIF' else plt.cm.Blues
            shade = cmap(0.15 + .80 * max(0,min(1,signal))**0.68)
        else:
            shade = bg
        ax.add_patch(patches.Rectangle((x,y),1,1,fc=shade,ec='white',lw=1.15,zorder=1))
        if dotmat[i,j]:
            ax.scatter([j],[i], s=22, color='#2B3038', zorder=4)

# Strong group dividers
for x in [2.5,5.5]:
    ax.plot([x,x],[-.5,nrows-.5],c='white',lw=7,zorder=5)
for end in [4,8,12,20]:
    ax.plot([-.5,ncols-.5],[end-.5,end-.5],c='white',lw=8,zorder=5)
ax.add_patch(patches.Rectangle((-.5,-.5),ncols,nrows,fill=False,ec='#CAD2DA',lw=.9,zorder=6))

# Category background bars at left, gene names in a separate uncluttered column.
category_ax = fig.add_axes([0.015,my,0.138,mh])
category_ax.set_xlim(0,1); category_ax.set_ylim(nrows-.5,-.5); category_ax.axis('off')
gene_ax = fig.add_axes([0.158,my,0.087,mh])
gene_ax.set_xlim(0,1); gene_ax.set_ylim(nrows-.5,-.5); gene_ax.axis('off')
start=0
for title, genes, bg, fg in GENE_GROUPS:
    length=len(genes)
    category_ax.add_patch(patches.FancyBboxPatch((.025,start-.42),.96,length-.16,
                       boxstyle='round,pad=0.005,rounding_size=0.035',fc=bg,ec='none'))
    category_ax.text(.11,start+(length-1)/2,title,ha='left',va='center',fontsize=12.6,
                     fontweight='bold',color=fg,linespacing=1.15)
    for y,gene in enumerate(genes,start=start):
        gene_ax.text(.98,y,gene,ha='right',va='center',fontsize=11.9,
                     color='#233041',fontweight='medium')
    start+=length

# Title and protocol subtitle
fig.text(.015,.975,'Figure 3D  |  Ligand-associated targets in frozen L3 receiver populations',
         ha='left',va='top',fontsize=19.4,fontweight='bold',color='#16263C')
fig.text(.015,.937,'MIF-associated myeloid programs and MDK-associated fibroblast programs',
         ha='left',va='top',fontsize=12,color='#53657A')

# Two-stage header, reproducing concept image layout without invented subpopulations
header = fig.add_axes([mx,0.820,mw,0.085])
header.set_xlim(-.5,ncols-.5);header.set_ylim(0,1);header.axis('off')
bands = [
    (0,3,'MIF  →  SPP1/TREM2-associated macrophages','MIF → Macrophage','#F7DDDE','#AA4055'),
    (3,6,'MIF  →  dendritic cell states','MIF → DC','#F7DFE9','#AA4055'),
    (6,9,'MDK  →  COL11A1/CTHRC1-associated fibroblasts','MDK → Fibroblast','#DCECFB','#2268AD'),
]
for a,b,long,title,bg,fg in bands:
    header.add_patch(patches.FancyBboxPatch((a-.47,.45),(b-a)-.06,.50,
                     boxstyle='round,pad=0.005,rounding_size=.065',fc=bg,ec='none'))
    header.text((a+b-1)/2,.72,title,ha='center',va='center',fontsize=12.9,fontweight='bold',color=fg)
for j,(aid,label,lig,group) in enumerate(STATES):
    header.text(j,.185,label,ha='center',va='center',fontsize=10.1,linespacing=1.02,color='#26364B')

# Receptor interpretation (not ligand-specific NicheNet inference)
subheader = fig.add_axes([mx,0.900,mw,0.022])
subheader.set_xlim(-.5,ncols-.5);subheader.set_ylim(0,1);subheader.axis('off')
subheader.text(1,.55,'3D candidate LR context: MIF–CD74/CD44',ha='center',va='center',fontsize=9.3,color='#824653')
subheader.text(4,.55,'3D candidate LR context: MIF–CD74/CXCR4',ha='center',va='center',fontsize=9.3,color='#824653')
subheader.text(7,.55,'3D candidate LR context: MDK–LRP1',ha='center',va='center',fontsize=9.3,color='#3B6B98')

# Legends, restrained design. Two scales rather than comparing absolute MIF/MDK weights.
from matplotlib.colors import Normalize
from matplotlib.colorbar import ColorbarBase
legend_ax1 = fig.add_axes([.43,.102,.175,.018]);
legend_ax2 = fig.add_axes([.715,.102,.175,.018]);
red_cm = colors.LinearSegmentedColormap.from_list('mifR',['#FEF3F2','#FBADA1','#BA2840'])
blue_cm = colors.LinearSegmentedColormap.from_list('mdkB',['#ECF4FC','#99C4EE','#155A9E'])
for cax,cmap in [(legend_ax1,red_cm),(legend_ax2,blue_cm)]:
    cb=ColorbarBase(cax,cmap=cmap,norm=Normalize(0,1),orientation='horizontal',ticks=[0,.5,1])
    cb.ax.tick_params(labelsize=8,length=2,pad=2)
    cb.outline.set_visible(False)
fig.text(.355,.111,'MIF',fontsize=10.7,color='#A64053',fontweight='bold',va='center')
fig.text(.655,.111,'MDK',fontsize=10.7,color='#2268AD',fontweight='bold',va='center')
fig.text(.32,.068,'Color depth: NicheNet prior × receiver target-detection fraction, normalized within ligand for display',
         fontsize=8.9,color='#3B495B')
fig.text(.025,.067,'●  L3 state-up-DE target (detected ≥10%)',fontsize=9.4,color='#252A32')
fig.text(.025,.039,'Pale background = no R2-reported ligand–target weight or no detection. No novel NicheNet analysis or causal claim.',
         fontsize=8.6,color='#586678')

# export
for ext in ['png','pdf','svg']:
    fig.savefig(FIGS/f'Figure3D_concept_matched_real_R2.{ext}',bbox_inches='tight',facecolor='white',dpi=300)
plt.close(fig)
print('Saved Figure 3D concept-matched figure (PNG/PDF/SVG)')
print('data matrix shape',valmat.shape,'dots',int(dotmat.sum()))
print('per-group dots',[int(dotmat[:,a:b].sum()) for a,b, *_ in bands])

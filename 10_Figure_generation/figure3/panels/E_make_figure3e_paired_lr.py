#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Figure 3E: patient-matched L3 LR expression support, 1-panel bubble matrix.

Inputs:
- CELLCHAT_LOG1P_NORM_EXPR.mtx.gz: 17226 genes x 34500 cells, log1p(CP10K)
- CELLCHAT_FEATURES.tsv: gene order
- CELLCHAT_CELL_METADATA.tsv.gz: cell order, patient ID, frozen L3, sender stratum

Scientific interpretation: a donor-matched, expression-based *potential* for LR
communication, not CellChat `computeCommunProb` or observed signaling flux.

Usage:
  python E_make_figure3e_paired_lr.py --input-dir PATH_TO_THREE_INPUTS --outdir PATH_TO_OUTPUT

Requires: numpy scipy pandas matplotlib
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import pandas as pd
import scipy.io
from scipy import sparse
from scipy.stats import wilcoxon
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.cm import ScalarMappable
from matplotlib.patches import FancyBboxPatch, Rectangle
from matplotlib.lines import Line2D

# Predefined, evidence-based shortlist from frozen L3 labels, before computing contrasts.
# No reassignment, re-clustering or rewriting of frozen labels.
COLUMNS = [
    ('Myeloid', 'SPP1+ TREM2+\nTAM', 'SPP1+ TREM2+ tumor-associated macrophages'),
    ('Myeloid', 'FABP4+ MARCO+\nAM', 'FABP4+ MARCO+ alveolar macrophages'),
    ('Myeloid', 'FCN1+ S100A9+\nmono', 'FCN1+ S100A9+ inflammatory monocytes'),
    ('Myeloid', 'NR4A3+ CREM+\nmono', 'NR4A3+ CREM+ activated monocytes'),
    ('Myeloid', 'CLEC10A+\ncDC2', 'CLEC10A+ cDC2-like cells'),
    ('Myeloid', 'GZMB+ LILRA4+\npDC', 'GZMB+ LILRA4+ plasmacytoid dendritic cells'),
    ('T / NK', 'FOXP3+ IL2RA+\nTreg', 'FOXP3+ IL2RA+ regulatory T cells'),
    ('T / NK', 'GZMK+ CD8A+\nCD8 T', 'GZMK+ CD8A+ cytotoxic-memory CD8 T cells'),
    ('T / NK', 'FGFBP2+ FCGR3A+\nNK', 'FGFBP2+ FCGR3A+ mature cytotoxic NK cells'),
    ('B / Plasma', 'MS4A1+ BANK1+\nB', 'MS4A1+ BANK1+ conventional B cells'),
    ('B / Plasma', 'MZB1+ XBP1+\nplasma', 'MZB1+ XBP1+ plasma cells'),
    ('Fibroblast / CAF', 'COL11A1+ CTHRC1+\nCAF', 'COL11A1+ CTHRC1+ matrix-remodeling CAF-like cells'),
    ('Fibroblast / CAF', 'COL10A1+ POSTN+\nCAF', 'COL10A1+ POSTN+ activated matrix-producing fibroblasts'),
    ('Fibroblast / CAF', 'PI16+ OGN+\nfibroblast', 'PI16+ OGN+ adventitial fibroblasts'),
    ('Fibroblast / CAF', 'GPC3+ TCF21+\nfibroblast', 'GPC3+ TCF21+ alveolar-like fibroblasts'),
    ('Endothelial', 'ESM1+ DLL4+\nendo', 'ESM1+ DLL4+ angiogenic endothelial cells'),
    ('Endothelial', 'ACKR1+ NR2F2+\nendo', 'ACKR1+ NR2F2+ venous endothelial cells'),
]
PAIRS = [
    ('MIF : CD74+CD44', 'MIF', ('CD74', 'CD44')),
    ('MIF : CD74+CXCR4', 'MIF', ('CD74', 'CXCR4')),
    ('MDK : LRP1', 'MDK', ('LRP1',)),
    ('MDK : NCL*', 'MDK', ('NCL',)),
]
BG = {'Myeloid': '#F7E7DC', 'T / NK':'#EAF2FA', 'B / Plasma':'#EFEAF8',
      'Fibroblast / CAF':'#EAF3EA', 'Endothelial':'#F7EFDF'}


def sha256(path):
    h=hashlib.sha256()
    with open(path,'rb') as f:
        for chunk in iter(lambda:f.read(16*1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def main():
    p=argparse.ArgumentParser()
    p.add_argument('--input-dir',default='/mnt/data')
    p.add_argument('--outdir',default=str(Path(__file__).resolve().parents[1]))
    p.add_argument('--min-sender',type=int,default=10,help='minimum High AND Low malignant cells per patient')
    p.add_argument('--min-receiver',type=int,default=5,help='minimum receiver L3 cells per patient')
    p.add_argument('--min-patients',type=int,default=5,help='minimum matched patients per L3')
    a=p.parse_args()
    ip=Path(a.input_dir)
    out=Path(a.outdir)
    for sub in ('02_results','03_figure','05_review'): (out/sub).mkdir(parents=True,exist_ok=True)
    paths={
      'matrix':ip/'CELLCHAT_LOG1P_NORM_EXPR.mtx.gz',
      'features':ip/'CELLCHAT_FEATURES.tsv',
      'metadata':ip/'CELLCHAT_CELL_METADATA.tsv.gz'}
    for name,path in paths.items():
        if not path.exists():raise FileNotFoundError(f'{name}: {path}')
    md=pd.read_csv(paths['metadata'],sep='\t',low_memory=False)
    genes=pd.read_csv(paths['features'],sep='\t')['gene_symbol'].astype(str).to_list()
    mat=scipy.io.mmread(str(paths['matrix'])).tocsr()
    if mat.shape!=(len(genes),len(md)):raise ValueError(f'Gene/cell alignment mismatch matrix={mat.shape} genes={len(genes)} cells={len(md)}')
    if not md.cell_id.is_unique:raise ValueError('Duplicated cell IDs')
    if not sparse.issparse(mat):raise ValueError('Expected sparse expression matrix')
    required={g for _,l,rs in PAIRS for g in (l,)+rs}
    missing=required-set(genes)
    if missing:raise ValueError(f'Genes not measured: {missing}')
    gidx={g:genes.index(g) for g in required}
    # small, contiguous gene x cell dense working matrix (7 x 34500)
    expr={g:np.asarray(mat[gidx[g],:].toarray()).ravel().astype(float) for g in sorted(required)}
    del mat

    # Index by original cell position, never re-order expression matrix independently of metadata.
    high=md.sender_stratum.eq('High-upKpy').to_numpy()
    low=md.sender_stratum.eq('Low-upKpy').to_numpy()
    receiver=md.sender_stratum.eq('NOT_MALIGNANT_SENDER').to_numpy()
    if (high&low).any() or (high&receiver).any() or (low&receiver).any():
        raise ValueError('Sender/receiver strata overlap')
    names=md.patient_id.astype(str).to_numpy()
    l3=md.frozen_L3.astype(str).to_numpy()
    donors=sorted(pd.unique(names))
    sender_rows=[]
    for donor in donors:
        for grp,sel in [('High-upKpy',high),('Low-upKpy',low)]:
            where=np.flatnonzero(sel & (names==donor))
            row={'patient_id':donor,'sender':grp,'n_cells':int(len(where))}
            for lig in ('MIF','MDK'):
                row[lig+'_mean']=float(expr[lig][where].mean()) if len(where) else np.nan
            sender_rows.append(row)
    sender_tab=pd.DataFrame(sender_rows)
    sender_tab.to_csv(out/'02_results'/'sender_patient_means.tsv',sep='\t',index=False)
    sender_pivot=sender_tab.pivot(index='patient_id',columns='sender',values='n_cells')
    valid_sender=set(sender_pivot.index[(sender_pivot['High-upKpy']>=a.min_sender)&(sender_pivot['Low-upKpy']>=a.min_sender)])
    slookup={(r.patient_id,r.sender):r for r in sender_tab.itertuples(index=False)}
    
    patient_rows=[]
    audit=[]
    for group,short,exact in COLUMNS:
        cell_idx=np.flatnonzero(receiver & (l3==exact))
        if not len(cell_idx):raise ValueError(f'Frozen L3 label absent: {exact}')
        available_donors=[]
        for donor in donors:
            ix=cell_idx[names[cell_idx]==donor]
            if donor not in valid_sender or len(ix)<a.min_receiver:
                continue
            available_donors.append(donor)
            for label,lig,receptors in PAIRS:
                if len(receptors)==2:
                    # Same-cell coexpression: geometric mean is 0 unless both receptor genes are expressed.
                    receptor_per_cell=np.sqrt(expr[receptors[0]][ix]*expr[receptors[1]][ix])
                    copos=np.mean((expr[receptors[0]][ix]>0)&(expr[receptors[1]][ix]>0))
                else:
                    receptor_per_cell=expr[receptors[0]][ix]
                    copos=np.mean(expr[receptors[0]][ix]>0)
                receiver_expr=float(np.mean(receptor_per_cell))
                for sender in ['High-upKpy','Low-upKpy']:
                    srow=slookup[(donor,sender)]
                    ligand_expr=float(getattr(srow,lig+'_mean'))
                    patient_rows.append({'patient_id':donor,'cohort':donor.split('::')[0],
                      'L1':group,'L3':exact,'short_label':short,'LR_axis':label,
                      'sender':sender,'n_sender':int(srow.n_cells), 'n_receiver':int(len(ix)),
                      'ligand_mean':ligand_expr,'receptor_complex_mean':receiver_expr,
                      'receptor_complete_positive_pct':float(copos*100),
                      'support_score':ligand_expr*receiver_expr})
        audit.append({'L1':group,'L3':exact,'short_label':short,'n_receiver_all':int(len(cell_idx)),
                      'n_patients_receiver_all':int(len(set(names[cell_idx]))),
                      'n_paired_patients_min_receiver':len(available_donors)})
    details=pd.DataFrame(patient_rows)
    details.to_csv(out/'02_results'/'patient_L3_LR_support.tsv.gz',sep='\t',index=False,compression='gzip')
    adf=pd.DataFrame(audit)
    adf.to_csv(out/'02_results'/'L3_receiver_coverage.tsv',sep='\t',index=False)
    
    results=[]
    for (exact,axis),sub in details.groupby(['L3','LR_axis'],sort=False):
        pv=sub.pivot(index='patient_id',columns='sender',values='support_score').dropna()
        highvals=pv['High-upKpy'].to_numpy(float)
        lowvals=pv['Low-upKpy'].to_numpy(float)
        n=len(pv)
        mh=float(highvals.mean()) if n else np.nan
        ml=float(lowvals.mean()) if n else np.nan
        delta=mh-ml
        log2ratio=float(np.log2((mh+0.01)/(ml+0.01))) if n else np.nan
        if n>=a.min_patients and np.any(np.abs(highvals-lowvals)>1e-12):
            try:pval=float(wilcoxon(highvals,lowvals,zero_method='wilcox',alternative='two-sided').pvalue)
            except ValueError:pval=np.nan
        else:pval=np.nan
        meta_row=next(z for z in COLUMNS if z[2]==exact)
        results.append({'L1':meta_row[0],'short_label':meta_row[1].replace('\n',' '),
                        'L3':exact,'LR_axis':axis,'n_paired_patients':int(n),
                        'mean_high':mh,'mean_low':ml,'average_support':(mh+ml)/2,
                        'delta_high_minus_low':delta,'log2_high_low':log2ratio,
                        'n_H_greater_L':int(np.sum(highvals>lowvals)),
                        'n_H_less_L':int(np.sum(highvals<lowvals)),
                        'wilcoxon_p_exploratory':pval})
    result=pd.DataFrame(results)
    # BH FDR only across tests actually done, never mark significance in main graphic.
    order=np.where(result.wilcoxon_p_exploratory.notna())[0]
    result['BH_q_exploratory']=np.nan
    if len(order):
        ps=result.iloc[order].wilcoxon_p_exploratory.to_numpy()
        ranks=np.argsort(ps)
        adj=np.minimum.accumulate((ps[ranks]*len(ps)/np.arange(1,len(ps)+1))[::-1])[::-1]
        q=np.empty_like(adj);q[ranks]=np.minimum(adj,1)
        result.loc[order,'BH_q_exploratory']=q
    result.to_csv(out/'02_results'/'Figure3E_L3_axis_summary.tsv',sep='\t',index=False)

    # -------------------- Publication figure: one bubble-matrix panel --------------------
    plt.rcParams.update({'font.family':'DejaVu Sans','pdf.fonttype':42,
                         'ps.fonttype':42,'svg.fonttype':'none','font.size':9})
    ncol=len(COLUMNS); nrow=len(PAIRS)
    fig=plt.figure(figsize=(18.1,4.0),dpi=240,facecolor='white')
    ax=fig.add_axes([.019,.235,.974,.665])
    ax.set_xlim(-2.51,ncol-.48)
    ax.set_ylim(-.57,nrow+.78)
    ax.axis('off')
    ax.set_facecolor('white')
    fig.text(.023,.965,'D',fontsize=17,fontweight='bold',ha='left',va='top',color='#172A3C')
    fig.text(.051,.965,'Candidate ligand–receptor signaling across refined L3 receiver populations',
             fontsize=13.3,fontweight='bold',ha='left',va='top',color='#172A3C')
    
    starts={};curr=None
    for i,(g,short,lab) in enumerate(COLUMNS):
        if g!=curr:
            if curr is not None:starts[curr][1]=i-1
            starts[g]=[i,None];curr=g
    starts[curr][1]=ncol-1
    for g,(st,en) in starts.items():
        ax.add_patch(FancyBboxPatch((st-.46,nrow+.38),en-st+.92,.30,
          boxstyle='round,pad=0.012,rounding_size=0.06',facecolor=BG[g],edgecolor='none'))
        ax.text((st+en)/2,nrow+.53,g,fontsize=10,fontweight='bold',ha='center',va='center')
    # Readable faithful abbreviated labels; exact frozen labels exported with full results.
    short_labels=[
       'SPP1/TREM2\nTAM','FABP4/MARCO\nAM','FCN1/S100A9\nmono','NR4A3/CREM\nmono',
       'CLEC10A\ncDC2','GZMB/LILRA4\npDC',
       'FOXP3\nTreg','GZMK\nCD8 T','FGFBP2\nNK',
       'MS4A1\nB cell','MZB1\nplasma',
       'COL11A1\nCAF','POSTN\nCAF','PI16\nfibro','GPC3\nfibro',
       'ESM1\nendo','ACKR1\nendo']
    for i,lab in enumerate(short_labels):
        ax.text(i,nrow+.035,lab,fontsize=7.75,ha='center',va='center',linespacing=1.05,color='#25394B')
    # Fine grid with group separators
    for j in range(nrow+1):
        ax.plot([-.48,ncol-.49],[j-.5,j-.5],lw=.6,color='#DBE2E9',zorder=0)
    for i in range(ncol+1):
        ax.plot([i-.5,i-.5],[-.5,nrow-.5],lw=.5,color='#E2E7EC',zorder=0)
    for g,(st,en) in starts.items():
        ax.plot([st-.5,st-.5],[-.51,nrow-.5],lw=1.08,color='#BBC5D0',zorder=0)
    # left family ribbons
    for start,color,family in [(0,'#F8DEE2','MIF'),(2,'#DDEBF9','MDK')]:
        top=nrow-1-start
        mid=top-.5
        ax.add_patch(FancyBboxPatch((-2.35,mid-.49),.43,1.95,
          boxstyle='round,pad=0.015,rounding_size=0.06',facecolor=color,edgecolor='none'))
        ax.text(-2.135,mid+.48,family,ha='center',va='center',rotation=90,
                fontsize=11.7,fontweight='bold',color='#A74553' if family=='MIF' else '#3D72AE')
    axis_short=['CD74 + CD44','CD74 + CXCR4','LRP1','NCL*']
    for j,short in enumerate(axis_short):
        ax.text(-.57,nrow-1-j,short,ha='right',va='center',fontsize=10.2,fontweight='medium',color='#273A4C')
    # Dot area reflects average of donor-level H and L support, normalized WITHIN LR axis only.
    # Color reflects the donor-matched High-vs-Low log2 ratio.
    vals=result.loc[result.n_paired_patients>=a.min_patients,'log2_high_low'].dropna().to_numpy()
    vabs=max(.25,float(np.quantile(np.abs(vals),.98))*1.07) if len(vals) else .25
    vabs=float(np.ceil(vabs*20)/20)
    cmap=plt.get_cmap('RdBu_r')
    norm=TwoSlopeNorm(vmin=-vabs,vcenter=0,vmax=vabs)
    for j,(axisname,lig,rc) in enumerate(PAIRS):
        sub=result[result.LR_axis.eq(axisname)].set_index('L3')
        eligible=sub[sub.n_paired_patients>=a.min_patients]
        rowmax=float(eligible.average_support.max()) if len(eligible) else 1.0
        for i,(_,_,full_l3) in enumerate(COLUMNS):
            if full_l3 not in sub.index: continue
            r=sub.loc[full_l3]
            if r.n_paired_patients<a.min_patients or not np.isfinite(r.average_support) or r.average_support<=0:
                continue
            relative=float(r.average_support/rowmax) if rowmax>0 else 0
            area=14+335*(relative**1.22)
            col=cmap(norm(float(np.clip(r.log2_high_low,-vabs,vabs))))
            ax.scatter(i,nrow-1-j,s=area,c=[col],edgecolors='white',linewidths=.55,zorder=3)
    # Legend immediately below the single panel.
    fig.text(.035,.13,'Bubble area = mean signaling support (normalized within each ligand–receptor axis)',
             fontsize=8.6,color='#344C61',ha='left',va='center')
    fig.text(.035,.079,'Color = log2(High-upKpy / Low-upKpy)  ·  matched patients  ·  * MDK–NCL exploratory',
             fontsize=8.5,color='#344C61',ha='left',va='center')
    scale_ax=fig.add_axes([.60,.065,.115,.09]);scale_ax.set_xlim(0,4);scale_ax.set_ylim(0,1);scale_ax.axis('off')
    for k,z in enumerate([.25,.5,1.0]):
        x=.65+k*1.35
        scale_ax.scatter(x,.61,s=14+335*z**1.22,facecolor='#879BAD',edgecolor='white',lw=.65)
        scale_ax.text(x,.04,['25%','50%','100%'][k],ha='center',va='bottom',fontsize=7.4,color='#344C61')
    cax=fig.add_axes([.754,.09,.216,.044])
    cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),cax=cax,orientation='horizontal')
    cb.ax.tick_params(labelsize=7.1,length=2,pad=1)
    cb.set_label('log2(High / Low)',fontsize=7.9,labelpad=1)
    fbase=out/'03_figure'/'Figure3E_L3_paired_LR_bubble'
    for fmt in ('png','pdf','svg'):
        fig.savefig(str(fbase)+'.'+fmt,dpi=300,bbox_inches='tight',facecolor='white')
    plt.close(fig)
    summary={'matrix_shape_genes_cells':[len(genes),len(md)],'n_patients':len(donors),
             'n_sender_valid':len(valid_sender),'sender_high_cells':int(high.sum()),
             'sender_low_cells':int(low.sum()),'receiver_cells':int(receiver.sum()),
             'selected_L3':len(COLUMNS),'LR_axes':len(PAIRS),
             'n_cells_by_cohort':md.dataset.value_counts().to_dict(),
             'n_scored_tests':int(result.wilcoxon_p_exploratory.notna().sum()),
             'n_q_lt_005':int((result.BH_q_exploratory<.05).sum()),
             'input_sha256':{k:sha256(v) for k,v in paths.items()},
             'notes':['Frozen L3 labels, no reannotation','Receptor complexes require coexpression in same receiver cell',
                      'Matched donor High/Low sender stratification','Paired support score is NOT CellChat probability',
                      'NCL membrane availability not validated']}
    (out/'05_review'/'QA.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(summary,indent=2))
    print('OUTPUT',fbase)
    return

if __name__=='__main__':main()

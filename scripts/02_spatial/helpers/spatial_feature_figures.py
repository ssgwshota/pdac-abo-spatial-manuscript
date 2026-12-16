"""Physical-space RNA maps and saved-UMAP features; preserve source inference pages."""
from pathlib import Path
import json, hashlib, textwrap
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import Normalize, LinearSegmentedColormap, to_rgba
from matplotlib.collections import PolyCollection
from matplotlib.patches import Patch, Rectangle
from pypdf import PdfReader, PdfWriter

ROOT=Path(__file__).resolve().parents[3]; L=ROOT/'outputs/spatial_feature_redesign_20260913'
D=L/'plot_data'; G=L/'geometry'; S=L/'spatial_context'
O=ROOT/'output/pdf/ST_feature_redesign_20260913'; O.mkdir(parents=True,exist_ok=True)
TMP=ROOT/'tmp/pdfs/ST_feature_redesign_20260913'; TMP.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'pdf.fonttype':42,'savefig.dpi':200})
COLORS={'B':'#2475af','T':'#dc6547','Myeloid':'#bf9b37','Stromal':'#6eae84','Endothelial':'#9275bd','Epithelial':'#bd5b9e','Neural':'#647681'}
NICHE={'N1 T/Other':'#e3865c','N2 Epithelial/CAF':'#b75794','N3 Other/CAF':'#72a995','N4 B/T':'#5088ba','Unassigned':'#dddddf'}
BG='#dedee1'; ZERO='#bed9e5'; CMAP=LinearSegmentedColormap.from_list('rna',['#77bec5','#359896','#177b7a','#13575e','#082f45'])
LIMITS=pd.read_csv(D/'GENE_DISPLAY_LIMITS.tsv',sep='\t').set_index(['panel','gene'])
BOUNDS=pd.read_csv(S/'ROI_BOUNDS.tsv',sep='\t'); CROPS=pd.read_csv(G/'CROP_DEFINITIONS.tsv',sep='\t')
REPS=pd.read_csv(G/'REPRESENTATIVE_SELECTION.tsv',sep='\t')
COHORT=pd.read_csv(D/'CORE_ATLAS_COHORT.tsv',sep='\t')
CANDIDATES=pd.read_csv(ROOT/'outputs/roi_corrected_reanalysis_20260913/candidate_followup/CANDIDATE_MANIFEST.tsv',sep='\t').gene.tolist()
NICHEDATA=pd.read_csv(ROOT/'outputs/roi_corrected_reanalysis_20260913/results/R08F/02_niche_classification/05_all_cell_niche_assignments.tsv.gz',sep='\t',usecols=['panel_source','patient_id','core_id','seurat_cell_id','radius_um','niche_cluster'])
NICHEDATA=NICHEDATA[NICHEDATA.patient_id.eq('PATIENT_11') & NICHEDATA.radius_um.eq(50)]
NICHE_COORD_CHECK=pd.read_csv(ROOT/'output/pdf/Figure4_radial_niche_ROI_corrected_v1_0/source_data/FIGURE4F_PATIENT_11_PLOTTED_CELLS.tsv',sep='\t')
page_log=[]; map_log=[]; sources=[]; niche_log=[]; current_file=''; current_page=0

def page(title,subtitle,nrows=2,ncols=3,size=(14,10)):
    f,axs=plt.subplots(nrows,ncols,figsize=size,squeeze=False)
    f.subplots_adjust(left=.035,right=.95,bottom=.10,top=.86,wspace=.26,hspace=.30)
    f.text(.035,.955,title,fontsize=18,weight='bold',color='#183849',va='top')
    f.text(.035,.914,subtitle,fontsize=9,va='top',color='#47575f')
    return f,axs

def save(pdf,f,section,footer='',display_footer=None):
    global current_page
    current_page+=1
    f.text(.035,.052,footer or 'Cell centroids in source micrometers; no smoothing. Gray: non-target cells. Pale blue: target cells with zero detected counts.',fontsize=8,color='#4d5660')
    f.text(.035,.028,display_footer or 'log1p(raw counts), fixed gene/panel limits; not TMM/patient scores. Gray: non-target. Pale blue: detected 0. Descriptive RNA localization.',fontsize=8,color='#4d5660')
    f.text(.96,.028,str(current_page),fontsize=8,ha='right')
    pdf.savefig(f);plt.close(f)
    page_log.append(dict(file=current_file,page=current_page,section=section))
    print(current_file,current_page,section,flush=True)

def bounds(d):
    lo=d[['x_um','y_um']].min().to_numpy();hi=d[['x_um','y_um']].max().to_numpy()
    pad=max(10,float(max(hi-lo))*.025)
    return [lo[0]-pad,hi[0]+pad,lo[1]-pad,hi[1]+pad]

def setup(ax,d,title,lim=None,umap=False):
    ax.set_title(title,pad=7,loc='left')
    ax.set_xticks([]);ax.set_yticks([])
    for sp in ax.spines.values():sp.set_visible(False)
    if umap:
        ax.set_xlabel('Saved UMAP 1',fontsize=7);ax.set_ylabel('UMAP 2',fontsize=7)
        return
    lim=lim or bounds(d);x0,x1,y0,y1=lim
    ax.set_xlim(x0,x1);ax.set_ylim(y1,y0);ax.set_aspect('equal')
    width=x1-x0; candidates=[10,20,50,100,200,500,1000]
    bar=max([v for v in candidates if v<width*.24] or [10])
    x=x0+.04*width;y=y1-.05*(y1-y0)
    ax.plot([x,x+bar],[y,y],color='#202e39',lw=2)
    ax.text(x+bar/2,y-.025*(y1-y0),f'{bar} µm',ha='center',va='bottom',fontsize=6.5)

def coords(d,umap=False):
    return d[['source_umap_1','source_umap_2'] if umap else ['x_um','y_um']].to_numpy()

def mask(d,target):
    if target=='All':return np.ones(len(d),dtype=bool)
    if target=='PDACC':return d.annotation_final.eq('PDAC_classical').to_numpy()
    if target=='Macrophage':return d.annotation_final.astype(str).str.contains('Macro',case=False).to_numpy()
    if target=='T inside':return (d.annotation_final_lineage.eq('T') & d.inside_TLS).to_numpy()
    if target=='Treg':return d.annotation_final.eq('Treg').to_numpy()
    return d.annotation_final_lineage.eq(target).to_numpy()

def polygons(cropid):
    v=pd.read_csv(G/f'{cropid}_CELL_POLYGONS.tsv.gz',sep='\t')
    ids=[]; polys=[]
    for cid,a in v.groupby('cell_id',sort=False):ids.append(cid);polys.append(a[['vertex_x','vertex_y']].to_numpy())
    return ids,polys

def paint(ax,d,colors,poly=None,umap=False,order=None):
    if poly is not None:
        ids,verts=poly;ix=d.index.get_indexer(ids);assert (ix>=0).all()
        ax.add_collection(PolyCollection(verts,facecolors=np.asarray(colors)[ix],edgecolors='none',rasterized=True))
    else:
        xy=coords(d,umap);order=np.arange(len(d)) if order is None else order
        ax.scatter(xy[order,0],xy[order,1],s=.35 if umap else 1.15,c=np.asarray(colors)[order],linewidths=0,rasterized=True)

def categorical(ax,d,kind='lineage',title=None,lim=None,poly=None,umap=False,legend=True):
    if kind=='lineage':
        labels=d.annotation_final_lineage.astype(str);pal=COLORS;title=title or 'Cell lineages'
    elif kind=='TLS':
        labels=np.where(d.inside_TLS,d.source_stage.astype(str),'Outside selected TLS')
        pal={'EARLY':'#d79344','IMMATURE':'#765dad','MATURE':'#267779','Outside selected TLS':BG};title=title or 'Corrected TLS membership'
    else:
        labels=d.niche_display.fillna('Unassigned');pal=NICHE;title=title or 'Composition niches (50 µm)'
    colors=[to_rgba(pal.get(x,BG)) for x in labels]
    paint(ax,d,colors,poly,umap);setup(ax,d,title,lim,umap)
    # Reserve the identical colorbar gutter even for categorical maps: same physical magnification.
    gutter=ax.figure.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,1),cmap=CMAP),ax=ax,fraction=.034,pad=.012,shrink=.62)
    gutter.ax.set_visible(False)
    if legend:
        present=set(labels)
        ax.legend(handles=[Patch(color=c,label=k) for k,c in pal.items() if k in present],fontsize=6,loc='upper left',bbox_to_anchor=(0,-.025),ncol=3,frameon=False,handlelength=.8,columnspacing=.7)

def feature(ax,d,panel,gene,target='All',lim=None,poly=None,umap=False,title=None):
    setup(ax,d,title or f'{gene} | {target}',lim,umap)
    if 'raw__'+gene not in d:
        ax.text(.5,.5,f'{gene}\nNot measured in {panel}',ha='center',va='center',transform=ax.transAxes,color='#777777',fontsize=12)
        return
    v=d['raw__'+gene].to_numpy();t=mask(d,target);cap=float(LIMITS.loc[(panel,gene),'log1p_cap'])
    col=np.tile(to_rgba(BG),(len(d),1));col[t]=to_rgba(ZERO)
    positive=t & (v>0);col[positive]=CMAP(np.log1p(v[positive])/cap)
    # Non-target -> zero -> increasing signal makes sparse detected cells visible without smoothing.
    order=np.r_[np.flatnonzero(~t),np.flatnonzero(t & (v==0)),np.flatnonzero(positive)[np.argsort(v[positive],kind='stable')]]
    paint(ax,d,col,poly,umap,order)
    cb=ax.figure.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,cap),cmap=CMAP),ax=ax,fraction=.034,pad=.012,shrink=.62,ticks=[0,cap])
    cb.ax.set_yticklabels(['0',f'{cap:.2f}']);cb.ax.tick_params(labelsize=6,length=2)
    cb.set_label('log1p counts',fontsize=6,labelpad=1)
    n=int(t.sum());npos=int(positive.sum())
    ax.text(.02,.99,f'{npos:,}/{n:,} detected ({npos/n:.1%})' if n else 'No target cells',transform=ax.transAxes,va='top',fontsize=6.5,color='#24394b',bbox={'facecolor':'white','alpha':.8,'edgecolor':'none','pad':1})
    map_log.append(dict(file=current_file,page=current_page+1,panel=panel,gene=gene,target=target,cells_in_view=len(d),target_cells=n,detected_target_cells=npos,raw_count_cap=int(LIMITS.loc[(panel,gene),'raw_count_cap']),patients=';'.join(sorted(d.patient_id.astype(str).unique())),cores=';'.join(sorted(d.verified_core_id.astype(str).unique())),coordinate='saved_UMAP' if umap else 'source_micrometers',geometry='source_cell_polygons' if poly else 'centroids'))

def depth(ax,d,lim=None):
    xy=coords(d);v=np.log1p(d.source_library_counts.to_numpy())
    sc=ax.scatter(xy[:,0],xy[:,1],c=v,cmap='cividis',vmin=0,vmax=10,s=1.15,linewidths=0,rasterized=True)
    setup(ax,d,'Technical context | total counts',lim)
    cb=ax.figure.colorbar(sc,ax=ax,fraction=.034,pad=.012,shrink=.62,ticks=[0,5,10]);cb.ax.tick_params(labelsize=6)
    cb.set_label('log1p(total counts)',fontsize=6)

def crop_cells(d,r):
    return d[d.verified_core_id.eq(r.core_id)&d.x_um.between(r.xmin,r.xmax)&d.y_um.between(r.ymin,r.ymax)]

def roi_boxes(ax,panel,patient):
    for r in BOUNDS[BOUNDS.source_panel.eq(panel)&BOUNDS.source_patient.eq(patient)].itertuples():
        c='#d79344' if r.source_stage=='EARLY' else '#765dad'
        ax.add_patch(Rectangle((r.xmin-30,r.ymin-30),r.xmax-r.xmin+60,r.ymax-r.ymin+60,fill=False,lw=1.2,ec=c))
        ax.text(r.xmin-30,r.ymin-60,r.source_stage,fontsize=6,color=c)

def figure3(pdf,data,panel):
    d=data[data.patient_id.eq('PATIENT_11') & data.core_has_TLS];lim=bounds(d)
    f,a=page(f'Figure 3 | TLS structure in physical space | {panel}',f'PATIENT_11 | PATIENT_11_TLS | {len(d):,} retained cells | Same field and orientation in all maps; rectangles are view boxes, not TLS contours.')
    categorical(a[0,0],d,lim=lim);roi_boxes(a[0,0],panel,'PATIENT_11')
    categorical(a[0,1],d,'TLS',lim=lim)
    for ax,gene in zip([a[0,2],*a[1]],['MS4A1','CD3E','CXCL13','CCL19']):feature(ax,d,panel,gene,lim=lim)
    save(pdf,f,f'F3 {panel} core overview')
    f,a=page(f'Figure 3 | Early and immature TLS, source cell boundaries | {panel}','PATIENT_11 | Original segmentation polygons colored by cell-assigned RNA; no transcript-dot reconstruction or H&E overlay.',2,5,(18,10))
    for row,stage in enumerate(['EARLY','IMMATURE']):
        r=CROPS[CROPS.crop_id.eq(f'F3_{panel}_{stage}')].iloc[0];c=crop_cells(d,r);p=polygons(r.crop_id);lim=[r.xmin,r.xmax,r.ymin,r.ymax]
        categorical(a[row,0],c,title=f'{stage} | lineages',lim=lim,poly=p)
        for ax,gene in zip(a[row,1:],['MS4A1','CD3E','CXCL13','CCL19']):feature(ax,c,panel,gene,lim=lim,poly=p)
        f.text(.035,.88 if row==0 else .478,str(r.roi_id),fontsize=8)
    save(pdf,f,f'F3 {panel} original polygon zooms',footer='ROI-selected cells plus a 30 µm bounding-box margin. Polygon color is whole-cell assigned counts, not subcellular transcript position.')

def figure4(pdf,data,panel):
    d=data[data.patient_id.eq('PATIENT_11') & data.core_has_TLS].copy();lim=bounds(d)
    n=NICHEDATA[NICHEDATA.panel_source.eq(panel)].set_index('seurat_cell_id')
    assert n.index.is_unique and len(n)>0, 'Source assignments must exist, not an empty display extract'
    joined=d.index.intersection(n.index)
    assert len(joined)>0 and d.loc[joined,'verified_core_id'].astype(str).equals(n.loc[joined,'core_id'].astype(str).rename('verified_core_id'))
    source_xy=NICHE_COORD_CHECK[NICHE_COORD_CHECK.panel_source.eq(panel)].set_index('seurat_cell_id')
    old_joined=joined.intersection(source_xy.index)
    if len(old_joined):
        assert np.allclose(d.loc[old_joined,['x_um','y_um']],source_xy.loc[old_joined,['x_um','y_um']],rtol=0,atol=1e-6)
        assert np.array_equal(n.loc[old_joined,'niche_cluster'],source_xy.loc[old_joined,'niche_cluster'])
    mapping={1:'N1 T/Other',2:'N2 Epithelial/CAF',3:'N3 Other/CAF',4:'N4 B/T'}
    d['niche_display']=n.niche_cluster.reindex(d.index).map(mapping)
    niche_log.append(dict(panel=panel,patient_id='PATIENT_11',radius_um=50,source_assigned_cells=len(n),retained_assigned_cells=len(joined),displayed_unassigned_cells=int(d.niche_display.isna().sum()),retained_biological_cells=len(d),all_source_labels_unchanged=True))
    f,a=page(f'Figure 4 | Composition niches and cell-resolved RNA | {panel}','PATIENT_11 | PATIENT_11_TLS | Same coordinates for cell identity, corrected 50 µm niche labels and lineage-restricted gene maps.')
    categorical(a[0,0],d,lim=lim);categorical(a[0,1],d,'niche',lim=lim)
    feature(a[0,2],d,panel,'MKI67','T',lim)
    feature(a[1,0],d,panel,'SLC2A1','Epithelial',lim)
    feature(a[1,1],d,panel,'TREM2','Macrophage',lim)
    feature(a[1,2],d,panel,'COL1A1' if panel=='2K' else 'CCL19','Stromal',lim)
    save(pdf,f,f'F4 {panel} same-field niche and RNA','Corrected niche assignments are reused, not refitted. Gray niche cells are unassigned; gray feature cells are outside the named lineage.')

def figure5(pdf,data,panel,endpoint,polygon=False):
    is_e=endpoint=='metabolic'
    title='PDAC-classical RNA in TLS-labelled sampled cores' if is_e else 'T-cell RNA within selected TLS'
    f,a=page(f'Figure 5 | {title} | {panel}',('Group representatives nearest the existing group-median score (ties: patient ID). Different endpoints/panels may select different patients.'),4,4,(15,16))
    f.subplots_adjust(hspace=.35,top=.88)
    for row,group in enumerate(['O_SFT','O_NAT','NonO_SFT','NonO_NAT']):
        r=REPS[REPS.panel.eq(panel)&REPS.endpoint.eq(endpoint)&REPS.group4.eq(group)].iloc[0]
        c=data[data.patient_id.eq(r.patient_id)&(data.eligible_metabolic_core if is_e else data.core_has_TLS)]
        assert c.verified_core_id.nunique()==1
        poly=None;lim=bounds(c)
        if polygon:
            cr=CROPS[CROPS.crop_id.eq(f'F5_{panel}_{group}')].iloc[0];c=crop_cells(c,cr);poly=polygons(cr.crop_id);lim=[cr.xmin,cr.xmax,cr.ymin,cr.ymax]
        if is_e:
            feature(a[row,0],c,panel,'SLC2A1','All',lim,poly,title=f'{group} | {r.patient_id}\nSLC2A1 | all cells')
            for ax,gene in zip(a[row,1:],['SLC2A1','HK2','PKM']):feature(ax,c,panel,gene,'PDACC',lim,poly)
        else:
            categorical(a[row,0],c,'TLS',title=f'{group} | {r.patient_id}\nCorrected TLS membership',lim=lim)
            for ax,gene in zip(a[row,1:],['MKI67','TOP2A','BIRC5']):feature(ax,c,panel,gene,'T inside',lim)
    save(pdf,f,f'F5 {panel} {endpoint} '+('polygon crops' if polygon else 'whole cores'),footer=('300 µm structural crops centered on the PDACC cell nearest the coordinate median. Selection uses no gene intensity.' if polygon else 'Whole sampled cores. PDACC maps do NOT mean tumor cells inside TLS; T features are restricted to true TLS-inside T cells.'))

def atlas_core(pdf,data,r,kind):
    d=data[data.verified_core_id.eq(r.core_id)];lim=bounds(d);panel=r.panel
    nroi=int(d.loc[d.inside_TLS,'roi_id'].nunique())
    f,a=page(f'All-patient atlas | {panel} | {r.patient_id} | {kind}',f'{r.core_id} | {r.group4} | {len(d):,} cells | {nroi} retained TLS ROI(s) | All cells shown; identical field in all six maps.')
    if kind=='sampled-core PDACC':
        categorical(a[0,0],d,lim=lim);feature(a[0,1],d,panel,'SLC2A1',lim=lim)
        for ax,gene in zip([a[0,2],a[1,0],a[1,1]],['SLC2A1','HK2','PKM']):feature(ax,d,panel,gene,'PDACC',lim)
    else:
        categorical(a[0,0],d,'TLS',lim=lim)
        for ax,gene in zip([a[0,1],a[0,2],a[1,0],a[1,1]],['CD3E','MKI67','TOP2A','BIRC5']):feature(ax,d,panel,gene,'T inside',lim)
    depth(a[1,2],d,lim)
    save(pdf,f,f'Atlas {panel} {r.patient_id} {kind}')

def umap_pages(pdf,panel):
    audit=pd.read_csv(D/'UMAP_DISPLAY_AUDIT.tsv',sep='\t')
    for label,genes,target in [('PDACC',['SLC2A1','HK2','PKM'],'PDACC'),('T',['MKI67','TOP2A','BIRC5'],'T'),('Macrophage',['TREM2','SPP1','SIGLEC9'],'Macrophage'),('Treg',['FOXP3','PDCD1','TGFB1'],'Treg')]:
        d=pd.read_pickle(D/f'{panel}_UMAP_{label}.pkl');allc=pd.read_pickle(D/f'{panel}_UMAP_all.pkl')
        r=audit[audit.panel.eq(panel)&audit.context.eq(label)].iloc[0]
        f,a=page(f'Saved UMAP FeaturePlots | {panel} | {label}',f'Global embedding from original final annotations; no refit. {int(r.displayed_cells):,}/{int(r.available_cells):,} target cells shown (uniform fixed-seed sampling).')
        categorical(a[0,0],allc,umap=True,title='Global lineages | sampled 150,000')
        categorical(a[0,1],d,umap=True,title=f'{label} | original global coordinates')
        ax=a[0,2];ax.axis('off');ax.text(0,.92,'Embedding is not physical space\n\nOnly displayed points are filtered.\nThe original embedding fit included\ncells later excluded as references.\n\nNo reclustering or batch refitting.\nNo independent-cohort validation.\n\nColors use full-cohort gene/panel caps.\nMissing assay is not zero expression.',va='top',fontsize=11,linespacing=1.5)
        for ax,gene in zip(a[1],genes):feature(ax,d,panel,gene,target,umap=True)
        save(pdf,f,f'UMAP {panel} {label}','UMAP point counts reflect a display subsample only. All physical-space maps and patient summaries use all eligible retained cells.')

def dotplots(pdf,panel):
    d=pd.read_csv(D/'CANDIDATE_DOTPLOT_SUMMARY.tsv',sep='\t');d=d[d.panel.eq(panel)]
    types=sorted(d.cell_type.unique());cov=set(LIMITS.loc[panel].index)
    for part in range(2):
        genes=CANDIDATES[part*19:(part+1)*19]
        f,ax=plt.subplots(figsize=(15,12));f.subplots_adjust(left=.24,right=.90,top=.85,bottom=.15)
        f.text(.035,.96,f'Candidate RNA sources | {panel} | {part+1}/2',fontsize=18,weight='bold',va='top',color='#183849')
        f.text(.035,.917,'All retained biological cells, both core labels. Each patient/cell type requires >=30 cells; patients have equal weight.',fontsize=9)
        vmax=max(.01,float(d.mean_patient_log1p_raw.max()))
        for i,ct in enumerate(types):
            z=d[d.cell_type.eq(ct)].set_index('gene')
            for j,gene in enumerate(genes):
                if gene not in cov:ax.text(j,i,'M',ha='center',va='center',fontsize=7,color='#969696');continue
                if gene not in z.index:ax.text(j,i,'NA',ha='center',va='center',fontsize=6,color='#969696');continue
                r=z.loc[gene]
                if r.mean_patient_detection==0:ax.plot(j,i,'o',mfc='none',mec='#87949b',ms=2,mew=.5)
                else:ax.scatter(j,i,s=150*r.mean_patient_detection,c=[r.mean_patient_log1p_raw],cmap=CMAP,vmin=0,vmax=vmax,edgecolors='none')
        labels=[]
        for ct in types:
            ns=d.loc[d.cell_type.eq(ct),'n_patients'].unique();assert len(ns)==1
            labels.append(f'{ct}  (n={ns[0]})')
        ax.set_xticks(range(len(genes)),genes,rotation=55,ha='right',fontsize=9)
        ax.set_yticks(range(len(types)),labels,fontsize=8);ax.invert_yaxis();ax.set_xlim(-.7,len(genes)-.3)
        ax.grid(axis='y',color='#eeeeee',lw=.5);ax.set_axisbelow(True)
        for sp in ax.spines.values():sp.set_visible(False)
        cb=f.colorbar(plt.cm.ScalarMappable(norm=Normalize(0,vmax),cmap=CMAP),ax=ax,fraction=.025,pad=.03,shrink=.45)
        cb.set_label('Mean of patient mean log1p(raw counts)',fontsize=8);cb.ax.tick_params(labelsize=7)
        handles=[ax.scatter([],[],s=150*v,c='#498e95',label=f'{v:.0%}') for v in [.1,.5,1]]
        f.legend(handles=handles,title='Mean patient detection',fontsize=7,title_fontsize=8,frameon=False,loc='lower left',bbox_to_anchor=(.24,.86),ncol=3)
        save(pdf,f,f'DotPlot {panel} part {part+1}','M: not measured. NA: no eligible patients. Hollow tiny circle: measured zero. Color scale is fixed within panel across both pages.',display_footer='Sizes: mean patient detection. Colors: mean of patient mean log1p(raw counts). Equal patient weight; descriptive, not a specificity test.')

def candidate_spatial(pdf,data,panel):
    d=data[data.patient_id.eq('PATIENT_11') & data.core_has_TLS];lim=bounds(d)
    genes=['TREM2','SPP1' if panel=='2K' else 'SIGLEC9','TGFB1']
    f,a=page(f'Candidate localization | PATIENT_11 | {panel}','Same source core and fields. All-cell maps above; macrophage-restricted maps below. Restriction does not demonstrate specificity.')
    for j,gene in enumerate(genes):
        feature(a[0,j],d,panel,gene,lim=lim);feature(a[1,j],d,panel,gene,'Macrophage',lim)
    save(pdf,f,f'Candidate spatial {panel}')

def roi_catalogue(pdf):
    for panel in ['2K','5K']:
        b=BOUNDS[BOUNDS.source_panel.eq(panel)].copy()
        counts=pd.read_csv(S/f'{panel}_TLS_DISPLAY_CELLS.tsv',sep='\t').set_index('roi_id')
        b['n']=b.pathology_roi_id.map(counts.n_biological_cells)
        f,ax=plt.subplots(figsize=(15,11));ax.axis('off');f.subplots_adjust(left=.035,right=.965,top=.86,bottom=.12)
        f.text(.035,.95,f'Complete corrected TLS catalogue | {panel}',fontsize=18,weight='bold')
        f.text(.035,.91,f'{len(b)} ROIs | {b.source_patient.nunique()} patients | All retained selected cells appear in the TLS-core atlas. Stage labels are source pathology labels.',fontsize=10)
        rows=[[r.pathology_roi_id,r.source_core_id,r.source_stage,f'{int(r.n):,}'] for r in b.itertuples()]
        table=ax.table(cellText=rows,colLabels=['Slide-qualified ROI ID','Verified core','Stage','Displayed cells'],colWidths=[.56,.19,.13,.12],cellLoc='left',bbox=[0,0,1,1])
        table.auto_set_font_size(False);table.set_fontsize(8)
        for (i,j),cell in table.get_celld().items():
            cell.set_linewidth(.2);cell.set_edgecolor('#dddddd')
            if i==0:cell.set_facecolor('#193a4b');cell.set_text_props(color='white',weight='bold')
            elif i%2==0:cell.set_facecolor('#f2f5f6')
        save(pdf,f,f'49-ROI catalogue {panel}','Reference-selected cells and the PATIENT_12 TLS-labelled lymph-node core are excluded; PATIENT_12 Tumor TLS and PATIENT_13 true TLS are retained.')

def methods(pdf):
    f,axs=page('How to read the ST-focused figure packages','Display-only additions to the completed ROI-corrected analysis. Original quantitative pages are retained unchanged.',1,2)
    texts=[('Physical-space evidence',[
        'Cell IDs are qualified by panel and slide; source centroids and actual core membership are matched. Source H5 counts independently agree at 2,432 checked gene-cell values.',
        'All 49 true TLS ROIs are retained. Four reference ROIs are excluded. PATIENT_12 Tumor TLS is retained; its TLS-labelled lymph-node core is excluded. PATIENT_13 is not excluded as a patient.',
        'Single-cell color = log1p(raw assigned transcript count). Per gene/panel cap = ceil(99th percentile among positive counts in all retained cells). Counts above the cap are visually clipped, not discarded.',
        'Gray is non-target; pale blue is target with zero detected counts. Gene/panel color intensities cannot be directly compared. Maps are descriptive, not cell-specificity tests.',
        'Source cell polygons are available for selected zooms. No new segmentation, transcript-position reconstruction, H&E registration or RNA-protein single-cell overlay was performed.'
    ]),('Inference and coverage boundaries',[
        'PDACC metabolic endpoint: TLS-labelled sampled core, 11 patients/panel. It is not PDACC inside true TLS (>=30 cells: 2K one patient, 5K zero). T endpoint: true TLS-inside T cells, 12/10 patients.',
        'Representative selection: closest patient to the existing group-median endpoint score, rounded-distance ties by patient ID. Spatial crop centers use cell coordinates, not the gene with the strongest signal.',
        'Atlas includes all 22 metabolic patient-panel cores and all 22 true-TLS patient-panel cores. Candidate DotPlots cover all 38 prespecified genes; missing assays are explicitly M.',
        'UMAP is the existing global embedding with filtered displayed points, not a newly fitted embedding. Display subsampling is fixed-seed and logged. Spatial maps are not subsampled.',
        'No new hypothesis tests, gene selection by P value, score painting, or reclustering. Existing P/q apply only to their original patient-level quantitative panels. RNA does not establish protein, glycan, flux or causality.'
    ])]
    for ax,(title,paras) in zip(axs[0],texts):
        ax.axis('off');ax.text(0,1,title,fontsize=14,weight='bold',va='top',color='#183849')
        y=.91
        for p in paras:
            t=textwrap.fill(p,78);ax.text(0,y,t,va='top',fontsize=10,linespacing=1.4);y-=.035*(t.count('\n')+1)+.045
    save(pdf,f,'Methods and reading guide','Full source data, clip thresholds, patient-level DotPlot values, ROI catalogue, representative rules and verification are provided alongside these PDFs.')

def build(figures=None):
    global current_file,current_page,page_log,map_log,sources
    figures=figures or ['Figure3','Figure4','Figure5','Atlas']
    if len(figures)<4:
        replaced={x+'_ST_focused.pdf' if x!='Atlas' else 'ST_all_patient_FeaturePlot_atlas.pdf' for x in figures}
        for filename,target in [('PAGE_MANIFEST.tsv','page_log'),('FEATURE_MAP_VALUES.tsv','map_log'),('UNCHANGED_QUANTITATIVE_PAGE_SOURCES.tsv','sources')]:
            prior=pd.read_csv(O/filename,sep='\t');globals()[target]=prior[~prior.file.isin(replaced)].to_dict('records')
    data={p:pd.read_pickle(D/f'{p}_CORE_CELLS.pkl') for p in ['2K','5K']}
    for figure in figures:
        current_file=figure+'_ST_focused.pdf' if figure!='Atlas' else 'ST_all_patient_FeaturePlot_atlas.pdf';current_page=0
        with PdfPages(TMP/current_file) as pdf:
            if figure=='Atlas':methods(pdf);roi_catalogue(pdf)
            for panel in ['2K','5K']:
                if figure=='Figure3':figure3(pdf,data[panel],panel)
                elif figure=='Figure4':figure4(pdf,data[panel],panel)
                elif figure=='Figure5':
                    for ep in ['metabolic','T_proliferation']:figure5(pdf,data[panel],panel,ep)
                else:
                    for r in COHORT[COHORT.panel.eq(panel)&COHORT.eligible_metabolic].itertuples():atlas_core(pdf,data[panel],r,'sampled-core PDACC')
                    for r in COHORT[COHORT.panel.eq(panel)&COHORT.TLS_ROIs.gt(0)].itertuples():atlas_core(pdf,data[panel],r,'true TLS-inside T')
                    figure5(pdf,data[panel],panel,'metabolic',polygon=True)
                    candidate_spatial(pdf,data[panel],panel);umap_pages(pdf,panel);dotplots(pdf,panel)
        writer=PdfWriter();writer.append(TMP/current_file)
        original=[]
        if figure=='Figure3':
            original=[ROOT/'output/pdf/Figure3B_ROI_corrected_v1_0/Figure3B_patient_heatmap_ROI_corrected_v1_0.pdf',ROOT/'output/pdf/Figure3_spatial_corrected_v1_0/Figure3D_patient_spatial_quantification_ROI_corrected_v1_0.pdf',ROOT/'output/pdf/Figure3EF_ROI_corrected_v1_0/Figure3E_patient_components_ROI_corrected_v1_0.pdf',ROOT/'output/pdf/Figure3EF_ROI_corrected_v1_0/Figure3F_radius_sensitivity_ROI_corrected_v1_0.pdf',ROOT/'output/pdf/Figure3B_ROI_corrected_v1_0/Figure3B_supplement_patient_pairs_ROI_corrected_v1_0.pdf']
        elif figure in ['Figure4','Figure5']:
            original=[ROOT/f'output/pdf/ROI_corrected_reanalysis_20260913/{figure}_ROI_corrected_review_bundle.pdf']
        for path in original:
            start=len(writer.pages)+1;writer.append(path)
            for j in range(len(PdfReader(path).pages)):
                sources.append(dict(file=current_file,page=start+j,source_file=str(path),source_page=j+1,source_sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
                page_log.append(dict(file=current_file,page=start+j,section=f'Unchanged source quantitative page: {path.name} p{j+1}'))
        writer.write(O/current_file)
    pd.DataFrame(page_log).to_csv(O/'PAGE_MANIFEST.tsv',sep='\t',index=False)
    pd.DataFrame(map_log).to_csv(O/'FEATURE_MAP_VALUES.tsv',sep='\t',index=False)
    pd.DataFrame(sources).to_csv(O/'UNCHANGED_QUANTITATIVE_PAGE_SOURCES.tsv',sep='\t',index=False)
    if niche_log:pd.DataFrame(niche_log).to_csv(O/'FIGURE4_NICHE_DISPLAY_AUDIT.tsv',sep='\t',index=False)
    (O/'BUILD_COMPLETE.json').write_text(json.dumps({'pdfs':4,'new_tests':0,'spatial_downsampling':False,'pages':pd.DataFrame(page_log).groupby('file').size().to_dict()},indent=2))

if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--figure',choices=['Figure3','Figure4','Figure5','Atlas'],action='append')
    build(parser.parse_args().figure)

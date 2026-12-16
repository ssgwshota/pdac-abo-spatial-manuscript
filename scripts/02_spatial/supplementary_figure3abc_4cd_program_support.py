from pathlib import Path
import csv,hashlib,shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pypdfium2 as pdfium
ROOT=Path(__file__).resolve().parents[2]
BASE=ROOT/'output/pdf/Figure3_panelwise_rebuild_v1_0'
OUT=ROOT/'output/pdf/Figure3_ExtendedData_v2_0';OUT.mkdir(parents=True,exist_ok=True)
SOURCES=OUT/'source_data';SOURCES.mkdir(exist_ok=True)
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def write(p,r):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(r[0]),delimiter='\t');w.writeheader();w.writerows(r)
covpath=Path('/path/to/local_project/remote_results/20260907_f03_main_figure3_biology_first_v1.0.5/01_tables/SIX_PROGRAM_PANEL_COVERAGE.tsv')
patientpath=BASE/'Figure3B_patient_heatmap_v1_3/PATIENT_VALUES.tsv'
sp=BASE/'Figure3_spatial_improved_v1_1';ef=BASE/'Figure3EF_continuation_v1_0'
order=['TLS_6_indicator','TLS_12_chemokine','Tfh_8','PRJ2_GCB','PRJ2_FDC','PRJ2_LAMP3DC']
names=['TLS 6-marker','12-chemokine TLS','Tfh-8','GC B','FDC','LAMP3 DC']
cov=[r for r in read(covpath) if r['signature_id'] in order];patients=read(patientpath)
assert len(cov)==12 and len(patients)==132
for r in cov:assert int(r['n_present'])+int(r['n_missing'])==int(r['n_total'])
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,'axes.spines.top':False,'axes.spines.right':False})
colors={'2K':'#2878B5','5K':'#c76a27'}
fig=plt.figure(figsize=(11.5,9.5));gs=fig.add_gridspec(3,6,left=.07,right=.97,bottom=.14,top=.87,height_ratios=[.8,1,1],hspace=.65,wspace=.75)
ax=fig.add_subplot(gs[0,:]);matrix=np.array([[float(next(r for r in cov if r['panel']==p and r['signature_id']==s)['coverage_percent']) for s in order] for p in ['2K','5K']])
ax.imshow(matrix,cmap='Blues',vmin=0,vmax=100,aspect='auto');ax.set_xticks(range(6),names);ax.set_yticks([0,1],['2K','5K']);ax.tick_params(length=0)
for i,p in enumerate(['2K','5K']):
    for j,s in enumerate(order):
        r=next(r for r in cov if r['panel']==p and r['signature_id']==s)
        ax.text(j,i,f'{r["n_present"]}/{r["n_total"]} genes ({float(r["coverage_percent"]):.0f}%)',ha='center',va='center',color='white' if matrix[i,j]>70 else '#172b40',fontsize=9)
ax.set_title('a  Measurable-gene coverage of the six displayed programs',loc='left',fontweight='bold',fontsize=10,pad=12)
for j,s in enumerate(order):
    maxval=max(float(r[key]) for r in patients if r['signature_id']==s for key in ['mean_inside','mean_same_core_nonTLS'])
    minval=min(0,min(float(r[key]) for r in patients if r['signature_id']==s for key in ['mean_inside','mean_same_core_nonTLS']))
    for k,p in enumerate(['2K','5K']):
        a=fig.add_subplot(gs[k+1,j]);rr=[r for r in patients if r['panel']==p and r['signature_id']==s];assert len(rr)==(12 if p=='2K' else 10)
        for r in rr:a.plot([0,1],[float(r['mean_same_core_nonTLS']),float(r['mean_inside'])],'o-',color=colors[p],alpha=.55,lw=.8,ms=3)
        a.set_xlim(-.15,1.15);a.set_ylim(minval,maxval*1.12);a.set_xticks([0,1],['Non-TLS','TLS'],fontsize=7);a.tick_params(axis='y',labelsize=7);a.grid(axis='y',alpha=.15)
        if k==0:a.set_title(names[j],fontweight='bold',fontsize=9,pad=8)
        if j==0:a.set_ylabel(f'{"b" if k==0 else "c"}  {p} | patient mean score',fontsize=9)
fig.suptitle('Extended Data Fig. 3 | TLS-program coverage and within-core comparisons',x=.04,ha='left',y=.97,fontweight='bold',fontsize=13)
fig.text(.04,.925,'Supports Figure 3B | 2K: 12 patients; 5K: 10 patients (14 unique patients)',fontsize=9)
fig.text(.04,.055,'a: counts are measured/prespecified genes; color encodes coverage (0-100%), not program activity.\nb-c: each line connects TLS and non-TLS cells within the SAME core, summarized per patient; not different cores or timepoints.\nAxes match between panels within each program but differ across programs. Scores can reflect composition and state.\n5K is different-section support, not independent validation. Gene identities and paired values are supplied as source data.',fontsize=8)
fig.savefig(OUT/'ExtendedDataFigure3_TLS_program_support_v2_0.pdf');plt.close(fig)

metrics=read(sp/'ROI_SPATIAL_METRICS.tsv');qc=read(sp/'ROI_QC.tsv');deltas=read(ef/'PATIENT_RADIUS_PAIRED_DELTAS.tsv');tests=read(sp/'PATIENT_STAGE_TESTS.tsv')
fig=plt.figure(figsize=(11.5,10.5));gs=fig.add_gridspec(3,2,left=.115,right=.965,bottom=.13,top=.85,hspace=.63,wspace=.35)
a=fig.add_subplot(gs[0,0]);groups=['Eligible ROIs','B/T estimable','B-FDC estimable'];counts={}
for p in ['2K','5K']:
    q=[r for r in qc if r['panel']==p and r['primary_eligible']=='True'];vals=[len(q)]+[sum(r['panel']==p and r['endpoint']==e and r['radius_um']=='30' and r['estimable']=='True' for r in metrics) for e in ['BT_zoning','B_FDC_proximity']];counts[p]=vals
    y=np.arange(3)+(-.18 if p=='2K' else .18);a.barh(y,vals,height=.32,color=colors[p],label=p)
    for yy,v in zip(y,vals):a.text(v+.3,yy,str(v),va='center',fontsize=8)
assert counts=={'2K':[20,20,18],'5K':[23,22,15]}
a.set_yticks(range(3),groups);a.invert_yaxis();a.set_xlim(0,27);a.set_xlabel('Number of regions');a.legend(frameon=False,fontsize=8,loc='lower right');a.set_title('a  Eligibility and endpoint availability (30 um)',loc='left',fontsize=10,fontweight='bold')
b=fig.add_subplot(gs[0,1]);zmax=0
for p in ['2K','5K']:
    for e,marker in [('BT_zoning','o'),('B_FDC_proximity','^')]:
        rr=[r for r in metrics if r['panel']==p and r['endpoint']==e and r['n_permutations']=='499'];x=np.array([float(r['expected_edges']) for r in rr]);y=np.array([float(r['null_mean']) for r in rr]);assert np.all(x>0)&np.all(y>0)
        b.scatter(x,y,s=18,c=colors[p],marker=marker,alpha=.7)
        for r in rr:
            sd=float(r['null_sd'])
            if sd>0:zmax=max(zmax,abs(float(r['null_mean'])-float(r['expected_edges']))/(sd/np.sqrt(499)))
b.set_xscale('log');b.set_yscale('log');lo=min(b.get_xlim()[0],b.get_ylim()[0]);hi=max(b.get_xlim()[1],b.get_ylim()[1]);b.plot([lo,hi],[lo,hi],color='.5',ls='--',lw=.8);b.set_xlim(lo,hi);b.set_ylim(lo,hi)
b.set_xlabel('Exact expected edge count');b.set_ylabel('Mean permuted edge count');b.set_title('b  Random-label expectation check',loc='left',fontsize=10,fontweight='bold')
b.text(.03,.97,'499 permutations / ROI-endpoint\nCircle: B/T; triangle: B-FDC',transform=b.transAxes,va='top',fontsize=7)
for k,p in enumerate(['2K','5K']):
    for j,e in enumerate(['BT_zoning','B_FDC_proximity']):
        ax=fig.add_subplot(gs[k+1,j]);rr=[r for r in deltas if r['panel']==p and r['endpoint']==e];ids=sorted({r['patient'] for r in rr})
        for pid in ids:
            r=sorted([r for r in rr if r['patient']==pid],key=lambda r:int(r['radius_um']));assert [int(x['radius_um']) for x in r]==[20,30,50]
            ax.plot([int(x['radius_um']) for x in r],[float(x['paired_delta']) for x in r],'o-',color='.68',ms=3,lw=.8)
        means=[np.mean([float(r['paired_delta']) for r in rr if int(r['radius_um'])==rad]) for rad in [20,30,50]]
        for rad,m in zip([20,30,50],means):
            t=next(r for r in tests if r['panel']==p and r['endpoint']==e and int(r['radius_um'])==rad);assert np.isclose(m,float(t['mean_paired_delta']))
        ax.plot([20,30,50],means,'D-',color=colors[p],lw=2,ms=5);ax.axhline(0,color='.4',ls='--',lw=.7);ax.axvspan(28.5,31.5,color=colors[p],alpha=.09)
        ax.set_xlim(16,54);ax.set_xticks([20,30,50],['20','30 (primary)','50']);ax.set_xlabel('Neighborhood radius (um)');ax.set_ylabel('Paired delta in log2 enrichment');ax.margins(y=.2)
        letter='cdef'[2*k+j];ax.set_title(f'{letter}  {p} | '+('B/T zoning' if e=='BT_zoning' else 'B-FDC proximity')+f' | paired n={len(ids)}',loc='left',fontsize=10,fontweight='bold')
fig.suptitle('Extended Data Fig. 4 | Spatial-analysis availability and sensitivity',x=.04,ha='left',y=.97,fontweight='bold',fontsize=13)
fig.text(.04,.925,'Supports Figure 3C-E | former Figure 3F sensitivity is consolidated in c-f\nPrimary eligible cohort: 2K 20 ROIs / 10 patients; 5K 23 ROIs / 10 patients.',fontsize=9)
fig.text(.04,.035,f'a: missing/insufficient cells are inestimable, not zero enrichment. b: numerical null check, not biological validation (max {zmax:.2f} MC SE).\nc-f: delta = immature minus early; gray = paired patients; diamonds = arithmetic mean, not CI. The same patients contribute at all radii.\nRadii are correlated sensitivity analyses. Primary 30-um tests are nonsignificant; small paired n limits inference.\nThese data do not prove temporal maturation, equivalence, physical contact or functional signaling. 5K is exploratory.',fontsize=8)
fig.savefig(OUT/'ExtendedDataFigure4_spatial_support_v2_0.pdf');plt.close(fig)
write(SOURCES/'SIX_PROGRAM_COVERAGE.tsv',cov)
for p in [patientpath,sp/'ROI_QC.tsv',sp/'ROI_SPATIAL_METRICS.tsv',sp/'PATIENT_STAGE_TESTS.tsv',ef/'PATIENT_RADIUS_PAIRED_DELTAS.tsv']:shutil.copy2(p,SOURCES/p.name)
for p in OUT.glob('*.pdf'):
    doc=pdfium.PdfDocument(str(p));assert len(doc)==1;doc[0].render(scale=1.5).to_pil().save(OUT/(p.stem+'_QA.png'))
write(OUT/'MANIFEST.tsv',[dict(file=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in [Path(__file__),covpath,patientpath,*SOURCES.glob('*.tsv'),*OUT.glob('*.pdf')]])
print('COMPLETE',OUT)

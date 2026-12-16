from pathlib import Path
import csv,hashlib,json,textwrap
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import pypdfium2 as pdfium

ROOT=Path(__file__).resolve().parents[3]; SRC=ROOT/'outputs/roi_corrected_reanalysis_20260913/results'
OUT=ROOT/'output/pdf/Figure5_ABO_treatment_ROI_corrected_v1_0';OUT.mkdir(parents=True,exist_ok=True)
DATA=OUT/'source_data';DATA.mkdir(exist_ok=True);QA=OUT/'qa';QA.mkdir(exist_ok=True)
inputs=[]
def read(tag,name,keep=lambda r:True):
    p=(ROOT/'outputs/figure345_rebuild_20260912/source' if tag=='R12' else SRC)/tag/name;inputs.append(p)
    with p.open() as f:return [r for r in csv.DictReader(f,delimiter='\t') if keep(r)]
def write(p,rows):
    if not rows:return
    with p.open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
def num(x):
    try:return float(x)
    except:return np.nan
G=['O_SFT','O_NAT','NonO_SFT','NonO_NAT'];GL=['O / SFT','O / NAT','Non-O / SFT','Non-O / NAT'];COL=['#367BA6','#72AFB5','#C47D37','#A74F70'];REF=set()  # Eligibility was corrected upstream by ROI/core, not by whole patient.
EN='Epithelial_PDACC_metabolic_3gene';TN='TLS_T_proliferation_common13'
epi=read('R07','01_common_gene_scores/01_patient_Epithelial_PDACC_metabolic_3gene_score.tsv')
tcell=read('R07','01_common_gene_scores/02_patient_TLS_T_proliferation_common13_score.tsv')
effects=read('R07','02_fourgroup_effects/01_full_eligible_fourgroup_effects.tsv')
crossE=read('R07','04_cross_panel_reproducibility/01_crosspanel_Epithelial_patient_scores.tsv')
crossT=read('R07','04_cross_panel_reproducibility/02_crosspanel_T_proliferation_patient_scores.tsv')
crossStats=read('R07','04_cross_panel_reproducibility/03_crosspanel_score_reproducibility.tsv')
protein=read('R13','04_crossmodal/01_PDACC_GLUT1_Xenium_metabolic_patient_values.tsv')
proteinStats=read('R13','04_crossmodal/02_PDACC_GLUT1_Xenium_metabolic_Spearman.tsv')
proteinLOPO=read('R13','04_crossmodal/03_PDACC_GLUT1_Xenium_metabolic_LOPO.tsv')
proteinEffects=read('R13','03_statistics/01_PDACC_GLUT1_predefined_contrasts.tsv')
proteinAdj=read('R13','03_statistics/05_PDACC_GLUT1_slide_adjusted.tsv')
raw_protein=next(r for r in proteinStats if r['comparison']=='raw_patient_level')
res_protein=next(r for r in proteinStats if r['comparison']=='group4_residualized')
protein_text=f"n={raw_protein['n']}; rho={num(raw_protein['Spearman_rho']):.2f}; P={num(raw_protein['P.Value']):.3f}\nDescriptive residual rho={num(res_protein['Spearman_rho']):.2f}; P={num(res_protein['P.Value']):.3f}"
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.titlesize':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
def title(ax,s):ax.set_title(s,loc='left',fontweight='bold',pad=12)
def footer(fig,s):
    width=int(fig.get_figwidth()*72*.91/(8*.52));fig.text(.045,.035,'\n'.join(textwrap.fill(l,width) for l in s.split('\n')),fontsize=8)
def save(fig,name):
    p=OUT/(name+'.pdf');fig.savefig(p);plt.close(fig);doc=pdfium.PdfDocument(p)
    for i in range(len(doc)):doc[i].render(scale=1.65).to_pil().save(QA/(name+f'_{i+1}.png'))
def dots(ax,rows,value='score',panel=None,exclude=False,ylabel='Source-standardized score'):
    rows=[r for r in rows if (panel is None or r['panel_source']==panel) and (not exclude or r['patient_id'] not in REF) and np.isfinite(num(r[value]))]
    ns=[]
    for j,g in enumerate(G):
        rr=sorted([r for r in rows if r['group4']==g],key=lambda r:r['patient_id']);ns.append(len(rr))
        for x,r in zip(np.linspace(j-.13,j+.13,len(rr)) if len(rr)>1 else [j],rr):
            ax.scatter(x,num(r[value]),s=31,facecolors='white' if r['patient_id'] in REF else COL[j],edgecolors=COL[j],linewidths=1.2,zorder=3)
        if rr:ax.plot([j-.23,j+.23],[np.mean([num(r[value]) for r in rr])]*2,color='black',lw=1.5)
    ax.set_xticks(range(4),[f'{x}\nn={n}' for x,n in zip(GL,ns)],fontsize=8);ax.set_ylabel(ylabel);ax.grid(axis='y',alpha=.15);ax.margins(y=.2)
def scatter(ax,rows,xkey,ykey):
    rr=[r for r in rows if np.isfinite(num(r[xkey])) and np.isfinite(num(r[ykey]))]
    for r in rr:
        c=COL[G.index(r['group4'])];ax.scatter(num(r[xkey]),num(r[ykey]),s=33,facecolors='white' if r['patient_id'] in REF else c,edgecolors=c,linewidths=1.2)
    ax.margins(.18);return len(rr)
def effect(ax,rows,labels):
    for i,r in enumerate(rows):
        e=num(r['effect']);lo=num(r['CI95_low']);hi=num(r['CI95_high']);ax.errorbar(e,i,xerr=[[e-lo],[hi-e]],fmt='o',color='#3B6584',capsize=3,ms=4)
        q=num(r.get('FDR_7contrasts',r.get('FDR_across_PDACC_regions')));ax.text(1.03,i,f'q={q:.3g}',transform=ax.get_yaxis_transform(),fontsize=8,va='center')
    ax.set_yticks(range(len(rows)),labels,fontsize=8);ax.invert_yaxis();ax.axvline(0,c='#777',lw=.8);ax.set_xlabel('Recomputed effect and 95% CI');ax.margins(y=.16)
def base(titletext,size=(12,13)):
    fig=plt.figure(figsize=size);fig.suptitle(titletext,x=.045,ha='left',y=.975,fontsize=15,fontweight='bold');return fig

fig=base('Figure 5 | ABO/treatment-associated cell-type-specific states')
fig.text(.045,.935,'ROI-corrected review: fixed genes, recalculated patient-level estimates and original test families',fontsize=10)
gs=fig.add_gridspec(4,2,left=.10,right=.89,bottom=.14,top=.87,height_ratios=[.62,1.35,1.35,1.45],hspace=.83,wspace=.65)
ax=fig.add_subplot(gs[0,:]);ax.axis('off');title(ax,'a  Two tissue contexts; one fixed definition per endpoint')
ax.text(0,.70,'TLS-associated core / PDAC_classical\nSLC2A1 + HK2 + PKM',fontsize=11,va='top')
ax.text(.52,.70,'Source-selected TLS-inside / T cells\n13 common proliferation genes',fontsize=11,va='top')
ax.text(0,-.07,'Four observational groups: O-SFT, O-NAT, Non-O-SFT, Non-O-NAT. No longitudinal treatment-response inference.',fontsize=9)
ax=fig.add_subplot(gs[1,0]);dots(ax,epi,panel='2K');title(ax,'b  PDAC-classical metabolic score | 2K')
ax=fig.add_subplot(gs[1,1]);rr=[next(r for r in effects if r['score_name']==EN and r['analysis_population']==p+'_full_eligible' and r['contrast']==c) for c in ['ABOxTreatment_interaction','NonO_NAT_vs_SFT'] for p in ['2K','5K']];effect(ax,rr,['Interaction / 2K','Interaction / 5K','Non-O NAT-SFT / 2K','Non-O NAT-SFT / 5K']);title(ax,'c  Tumor-side recomputed contrasts')
sub=gs[2,:].subgridspec(1,2,wspace=.65)
for j,p in enumerate(['2K','5K']):
    ax=fig.add_subplot(sub[0,j]);dots(ax,tcell,panel=p);r=next(r for r in effects if r['score_name']==TN and r['analysis_population']==p+'_full_eligible' and r['contrast']=='ABOxTreatment_interaction');title(ax,f'd{j+1}  TLS-inside T proliferation | {p}');ax.text(.02,.95,f"Interaction q={num(r['FDR_7contrasts']):.3f}",transform=ax.transAxes,va='top',fontsize=8)
sub=gs[3,0].subgridspec(1,2,wspace=.60)
for j,(rr,sn,tt) in enumerate([(crossE,EN,'Metabolic'),(crossT,TN,'T proliferation')]):
    ax=fig.add_subplot(sub[0,j]);n=scatter(ax,rr,'score_2K','score_5K');r=next(r for r in crossStats if r['score_name']==sn);assert n==int(r['n_shared_patients']);title(ax,f'e{j+1}  {tt}');ax.set_xlabel('2K score');ax.set_ylabel('5K score');ax.text(.03,.97,f"n={n}; rho={num(r['spearman_rho']):.2f}\nP={num(r['P.Value']):.3g}",transform=ax.transAxes,va='top',fontsize=7)
ax=fig.add_subplot(gs[3,1]);n=scatter(ax,protein,'Xenium_metabolic_3gene','PhenoCycler_PDACC_GLUT1');title(ax,'f  Exact-cell identity / patient-level GLUT1');ax.set_xlabel('2K PDAC-classical 3-gene score');ax.set_ylabel('Normalized GLUT1 mean');ax.text(.02,.98,protein_text,transform=ax.transAxes,va='top',fontsize=8)
footer(fig,'Reference ROIs were excluded upstream. PATIENT_12 Tumor and true TLS observations are retained where applicable; its dedicated lymph-node core is not a TLS-associated tumor endpoint.\nRNA scores are panel-specific means of gene-wise z-scores. Patient means are black bars. RNA q: BH across seven contrasts per endpoint/population. Interaction = (Non-O NAT-SFT) - (O NAT-SFT).\n2K/5K are the same cohort, not independent validation. The nominal GLUT1/RNA association weakens after group adjustment; it is not independent group validation. Original test families rerun; no causal claims.')
save(fig,'Figure5_ABO_treatment_fixed_states_AF_ROI_corrected_v1_0')

# Complete source inferential family, without selecting only positive comparisons.
CN=['NonO_vs_O','NAT_vs_SFT','ABOxTreatment_interaction','SFT_NonO_vs_O','NAT_NonO_vs_O','NonO_NAT_vs_SFT','O_NAT_vs_SFT'];CL=['Non-O - O','NAT - SFT','ABO x treatment','Non-O - O / SFT','Non-O - O / NAT','NAT - SFT / Non-O','NAT - SFT / O']
fig=base('Figure 5 support | All seven fixed-score recomputed contrasts',(13,10));gs=fig.add_gridspec(2,2,left=.20,right=.88,top=.86,bottom=.16,hspace=.40,wspace=.85)
for i,sn in enumerate([EN,TN]):
    for j,p in enumerate(['2K','5K']):
        ax=fig.add_subplot(gs[i,j]);rr=[next(r for r in effects if r['score_name']==sn and r['analysis_population']==p+'_full_eligible' and r['contrast']==c) for c in CN];effect(ax,rr,CL);title(ax,('PDAC-classical' if i==0 else 'TLS T proliferation')+' | '+p)
footer(fig,'All original contrasts and BH families are retained and recomputed. CI is the ordinary model 95% interval, not multiplicity-adjusted. Cohorts follow corrected ROI/core eligibility.\nA significant result in one panel and nonsignificant result in another is not itself evidence of a between-panel difference.');save(fig,'Figure5_support_complete_contrasts_ROI_corrected_v1_0')

# Individual fixed metabolic genes within the same subtype.
eg=read('R04','02_core_within_subtype_state/02_patient_within_subtype_TLSassoc_logCPM.tsv',lambda r:r['subtype']=='PDAC_classical' and r['context']=='TLS-associated' and r['gene'] in ['SLC2A1','HK2','PKM'])
fig=base('Figure 5 support | Fixed metabolic genes within PDAC-classical',(13,9));gs=fig.add_gridspec(2,3,left=.08,right=.96,top=.85,bottom=.18,hspace=.48,wspace=.35)
for i,p in enumerate(['2K','5K']):
    for j,g in enumerate(['SLC2A1','HK2','PKM']):
        ax=fig.add_subplot(gs[i,j]);dots(ax,[r for r in eg if r['gene']==g],value='logCPM',panel=p,ylabel='Patient pseudobulk logCPM');title(ax,g+' | '+p)
footer(fig,'R04 within-subtype TLS-associated pseudobulks; recomputed pseudobulk logCPM values; gene-wise inference is in the full R04 results. The fixed score therefore does not simply pool different epithelial subtypes.\nThis restriction does not establish independence from all compositional or sampling effects. PATIENT_13 non-reference core cells are retained; these data are not an independent cohort.');save(fig,'Figure5_support_metabolic_genes_ROI_corrected_v1_0')

TGENES=['BIRC5','CCNA2','CCNB1','CCNB2','CDK1','CENPF','FOXM1','MKI67','PCNA','RRM2','STMN1','TOP2A','UBE2C']
tg=read('R05','02_TLS_inside_lineage_gene_level/02_patient_TLS_inside_lineage_gene_logCPM.tsv',lambda r:r['lineage']=='T' and r['gene'] in TGENES)
fig=base('Figure 5 support | TLS-inside T-cell proliferation genes',(15,9));gs=fig.add_gridspec(2,4,left=.07,right=.97,top=.85,bottom=.17,hspace=.48,wspace=.4)
for i,p in enumerate(['2K','5K']):
    for j,g in enumerate(['MKI67','TOP2A','BIRC5','RRM2']):
        ax=fig.add_subplot(gs[i,j]);dots(ax,[r for r in tg if r['gene']==g],value='logCPM',panel=p,ylabel='Patient pseudobulk logCPM');title(ax,g+' | '+p)
        ax.set_xticklabels([t.get_text().replace(' / ','\n') for t in ax.get_xticklabels()],fontsize=8)
footer(fig,'Four selected component genes shown descriptively; the Main score uses all 13 fixed common genes, not these four alone. Recomputed R05 patient-level pseudobulks; only source reference ROIs excluded.\nNo selected gene P-values are substituted for the common-score result. Same-patient cross-panel agreement is not independent replication.');save(fig,'Figure5_support_T_genes_ROI_corrected_v1_0')

# Protein QC and non-positive group/adjustment evidence.
qc=read('R12','00_audit/04_GLUT1_recomputed_slide_normalization_QC.tsv')
fig=base('Figure 5 support | GLUT1 technical context and limitations',(13,11));gs=fig.add_gridspec(2,2,left=.15,right=.87,top=.84,bottom=.16,hspace=.55,wspace=.80)
ax=fig.add_subplot(gs[0,0]);title(ax,'a  Slide-specific normalization anchors')
for i,r in enumerate(qc):ax.plot([num(r['raw_p05_background']),num(r['raw_p99'])],[i,i],'o-',lw=3,color=COL[i]);ax.text(num(r['raw_p99'])+4,i,f"n={int(r['cells_n']):,}",va='center',fontsize=8)
ax.set_yticks(range(len(qc)),[r['slide_key'] for r in qc]);ax.set_xlabel('Raw GLUT1: p05 background to p99');ax.set_xlim(0,260);ax.set_ylim(-.5,1.5)
ax=fig.add_subplot(gs[0,1]);rr=[r for r in proteinEffects if r['endpoint']=='TLS_PDACC_GLUT1'];effect(ax,rr,[r['contrast'].replace('ABOxTreatment_interaction','ABO x treatment').replace('NonO_NAT_vs_SFT','Non-O NAT-SFT').replace('SFT_NonO_vs_O','Non-O - O / SFT') for r in rr]);title(ax,'b  Corrected protein group contrasts')
ax=fig.add_subplot(gs[1,0]);rr=proteinLOPO;ax.scatter(range(len(rr)),[num(r['Spearman_rho']) for r in rr],c='#3B6584');ax.axhline(num(proteinStats[0]['Spearman_rho']),color='#777',ls='--');ax.set_xticks(range(len(rr)),[r['dropped_patient'] for r in rr],rotation=60,ha='right',fontsize=7);ax.set_ylabel('Leave-one-patient-out rho');ax.set_ylim(-1,1);title(ax,'c  Cross-modal correlation sensitivity')
ax=fig.add_subplot(gs[1,1]);ax.axis('off');title(ax,'d  What the evidence supports')
adj=next((r for r in proteinAdj if r.get('endpoint')=='TLS_PDACC_GLUT1' and r.get('contrast')=='ABOxTreatment_interaction'),None)
adjp=num(adj.get('P.Value','NA')) if adj else np.nan
ax.text(0,1,protein_text+f"\n\nSlide-adjusted TLS protein interaction:\nP={adjp:.3f} (same sensitivity procedure)\n\nProtein normalization and exact-cell values\nare unchanged; ROI/core eligibility and\nall displayed statistics were updated.\n\nThis is not single-cell RNA/protein\nco-expression.",va='top',fontsize=10)

footer(fig,'R12 normalization anchors and R13 exact PDAC-classical identity are technical support. The source hard check reports 1,356,952 exact matches across 30 cores; this is not the PDAC-classical endpoint cell count.\nProtein q is across the two PDACC regions within contrast, not the RNA seven-contrast family. PATIENT_12 lymph-node endpoint excluded; its Tumor endpoint retained. No causal, longitudinal or independent group-validation claim.');save(fig,'Figure5_support_GLUT1_QC_limits_ROI_corrected_v1_0')

couple=read('R07','03_tumor_TLS_coupling/01_matched_patient_tumor_TLS_scores.tsv');cs=read('R07','03_tumor_TLS_coupling/02_tumor_TLS_Spearman_coupling.tsv')
neg=[]  # Legacy R17 was not rerun; its numbers are not mixed into this corrected review.
fig=base('Figure 5 support | Corrected patient-level tumor-TLS coupling',(12,9));gs=fig.add_gridspec(2,2,left=.11,right=.95,top=.85,bottom=.18,hspace=.50,wspace=.35)
for j,p in enumerate(['2K','5K']):
    ax=fig.add_subplot(gs[0,j]);rr=[r for r in couple if r['panel_source']==p];scatter(ax,rr,'epithelial_metabolic_score','T_proliferation_common_score');s=next(r for r in cs if r['panel_source']==p and r['method']=='Spearman_raw');ax.set_xlabel('PDAC-classical metabolic score');ax.set_ylabel('TLS T proliferation score');title(ax,p+f" | n={s['n']}, rho={num(s['rho']):.2f}, P={num(s['P.Value']):.3f}")
ax=fig.add_subplot(gs[1,:]);ax.axis('off');title(ax,'Group structure and ecosystem checks constrain the interpretation')
residual_rows=[r for r in cs if r['method']=='Spearman_group_residual_descriptive']
residual_text="\n".join(f"{r['panel_source']}: n={r['n']}; residual rho={num(r['rho']):.3f}" for r in residual_rows)
ax.text(0,1,"Group-residual correlations are descriptive, without inferential P values:\n"+residual_text+"\n\nBoth matched populations fail the unchanged >=2-patients-per-group gate:\n2K: Non-O/SFT n=1; 5K: O/NAT n=1. Matched four-group contrasts were not computed.\nFull-population P values were not borrowed; legacy R17 estimates were not carried forward.\n\nThese cross-sectional associations do not establish a mediation chain or treatment effect.\nSmall samples do not establish the absence of a relationship either.",va='top',fontsize=10)

footer(fig,'Small matched samples do not establish absence of a relationship either. Original tests rerun on the corrected eligible populations. The two biological axes should be reported separately.');save(fig,'Figure5_support_coupling_limits_ROI_corrected_v1_0')

original=read('R07','01_common_gene_scores/03_original_vs_common13_T_proliferation_patient_scores.tsv')
fig=base('Figure 5 support | Original program versus fixed common genes',(12,7));gs=fig.add_gridspec(1,2,left=.11,right=.94,top=.80,bottom=.23,wspace=.35)
for j,p in enumerate(['2K','5K']):
    ax=fig.add_subplot(gs[0,j]);rr=[r for r in original if r['panel_source']==p];scatter(ax,rr,'original_T_proliferation_score','common13_T_proliferation_score');ax.set_xlabel('R06 original program score');ax.set_ylabel('R07 fixed common-13 score');title(ax,p+(' | 13 to 13 genes' if p=='2K' else ' | 15 to 13 genes'))
    lim=[min(num(r['original_T_proliferation_score']) for r in rr),max(num(r['original_T_proliferation_score']) for r in rr)];ax.plot(lim,lim,c='#aaa',ls='--',lw=.8)
footer(fig,'Original and common-gene scores were regenerated from corrected R05/R06 inputs; the paired patient values accompany this figure.\nThe Main endpoint is always the 13 common genes; the original 15-gene 5K score is supporting context, not a substitute chosen by significance. No patient-wide reference exclusion is applied.');save(fig,'Figure5_support_program_definition_ROI_corrected_v1_0')

# Reproduce existing source scores from the plotted input logCPMs; no new inference.
score_errors={}
for label,gene_rows,score_rows in [('metabolic',eg,epi),('T_common13',tg,tcell)]:
    errs=[]
    for panel in ['2K','5K']:
        zz={}
        for gene in sorted({r['gene'] for r in gene_rows}):
            rr=[r for r in gene_rows if r['panel_source']==panel and r['gene']==gene];v=np.array([num(r['logCPM']) for r in rr]);z=(v-v.mean())/v.std(ddof=1)
            for r,value in zip(rr,z):zz.setdefault(r['patient_id'],[]).append(value)
        for r in score_rows:
            if r['panel_source']==panel:errs.append(abs(np.mean(zz[r['patient_id']])-num(r['score'])))
    score_errors[label]=max(errs);assert max(errs)<1e-10,score_errors
write(DATA/'ORIGINAL_VS_COMMON_PROGRAM.tsv',original)

for name,rows in [('MAIN_METABOLIC_PATIENT_VALUES',epi),('MAIN_T_PATIENT_VALUES',tcell),('ALL_RNA_SOURCE_CONTRASTS',effects),('METABOLIC_CROSS_PANEL',crossE),('T_CROSS_PANEL',crossT),('CROSS_PANEL_SOURCE_STATS',crossStats),('EXACT_PDACC_GLUT1_PATIENT_VALUES',protein),('GLUT1_SOURCE_CORRELATIONS',proteinStats),('GLUT1_SOURCE_CONTRASTS',proteinEffects),('GLUT1_SLIDE_ADJUSTED_SOURCE',proteinAdj),('GLUT1_LOPO',proteinLOPO),('METABOLIC_GENE_PLOT_VALUES',eg),('T_GENE_PLOT_VALUES',tg),('R07_COUPLING_STATS',cs),('R17_PRIMARY_COUPLING_STATS',neg),('GLUT1_NORMALIZATION_QC',qc)]:write(DATA/(name+'.tsv'),rows)
write(OUT/'SOURCE_MANIFEST.tsv',[dict(path=str(p),bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sorted(set(inputs))])
checks={'original_test_families_rerun':True,'patient_wide_exclusions':sorted(REF),'ROI_core_eligibility_corrected':True,'metabolic_gene_count':3,'T_common_gene_count':13,'GLUT1_crossmodal_n':len(protein),'source_score_reconstruction_max_abs_error':score_errors,'figure_status':'ROI-corrected review; exploratory cross-sectional interpretation'}
(OUT/'BUILD_CHECKS.json').write_text(json.dumps(checks,indent=2)+'\n');print(json.dumps(checks))

from pathlib import Path
import csv,math,json,hashlib,shutil
import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
root=Path(__file__).resolve().parents[2];src=root/'outputs/roi_corrected_reanalysis_20260913/results/R06';out=root/'output/pdf/Figure5_other_cell_states_support_v1';out.mkdir(parents=True,exist_ok=True)
def read(p):
 with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
vp=src/'01_lineage_programs/01_patient_TLS_inside_lineage_program_scores.tsv';tp=src/'01_lineage_programs/02_TLS_inside_lineage_program_fourgroup.tsv'
rows=read(vp);tests=read(tp);coverage=read(src/'00_audit/02_program_gene_coverage.tsv')
names={'B_GC_Proliferation':'B: GC / proliferation','B_PlasmaDifferentiation':'B: plasma differentiation','Endothelial_Adhesion':'Endothelial: adhesion','Endothelial_IFN_Activation':'Endothelial: IFN activation','Stromal_iCAF_Inflammatory':'Stromal: inflammatory iCAF','Stromal_TLS_Organizer':'Stromal: TLS organizer','Myeloid_IFN_AP':'Myeloid: IFN / antigen presentation','Myeloid_mregDC':'Myeloid: mregDC-associated'}
groups=['O_SFT','O_NAT','NonO_SFT','NonO_NAT'];labels=['O / SFT','O / NAT','Non-O / SFT','Non-O / NAT'];colors=['#1F77B4','#76B7E5','#2CA25F','#8AA62F']
chosen=[r for r in rows if r['program'] in names];lo=math.floor(min(float(r['program_score']) for r in chosen));hi=math.ceil(max(float(r['program_score']) for r in chosen))
p=out/'Supplementary_TLS_other_cell_states.pdf';c=canvas.Canvas(str(p),pagesize=(880,1000))
def text(x,y,s,size=10,col='#222222'):
 c.setFillColor(HexColor(col));c.setFont('Helvetica',size);c.drawString(x,y,s)
for page_kind,panel in [('R06','2K'),('R06','5K'),('R08E','2K'),('R08E','5K')]:
 if page_kind=='R08E':
  extra=src.parent/'R08E';names={'B_AntigenPresentation':'B: antigen presentation','Plasma_Differentiation':'Plasma cells: differentiation','FDC_Chemokine':'FDC-like: chemokine program','CAF_myCAF':'CAF: myCAF / collagen'}
  ev=extra/'03_finebin_programs/01_patient_finebin_program_scores.tsv';et=extra/'04_group_statistics/01_program_group_contrasts_by_finebin.tsv';ec=extra/'00_audit/05_program_gene_availability.tsv'
  chosen=[r for r in read(ev) if r['fine_distance_bin']=='inside' and r['program'] in names and r['program_score'] not in ['NA','nan','NaN',''] and math.isfinite(float(r['program_score']))]
  chosen=[r for r in chosen if int(r['cell_count'])>={'B':15,'Plasma':8,'FDC_like':5,'CAF':15}[r['analysis_subset']]]
  lo=math.floor(min(float(r['program_score']) for r in chosen));hi=math.ceil(max(float(r['program_score']) for r in chosen))
  tests=[dict(r,adj_P=r['FDR_finebin_family'],**{'adj.P.Val':r['FDR_finebin_family']},**{'n_'+g:r[g] for g in groups}) for r in read(et) if r['fine_distance_bin']=='inside']
  coverage=[dict(r,n_present=r['available_gene_n'],n_requested=r['requested_gene_n'],analysis_level='TLS_inside_lineage') for r in read(ec)]
  for pp in [ev,et,ec]:shutil.copyfile(pp,out/('R08E_'+pp.name))
 text(30,962,f'TLS-inside cell states across ABO / treatment groups | {panel}',18)
 text(30,937,'Patient-level scores | Existing ROI-corrected analyses | '+page_kind,11)
 for k,(prog,title) in enumerate(names.items()):
  x=65+(k%2)*415;bottom=725-(k//2)*201;y=lambda v:bottom+(v-lo)/(hi-lo)*108
  rr=[r for r in chosen if r['panel_source']==panel and r['program']==prog]
  assert len({r['patient_id'] for r in rr})==len(rr)
  t=next((t for t in tests if t['panel_source']==panel and t['program']==prog and t['contrast']=='ABOxTreatment_interaction'),None)
  cov=next(z for z in coverage if z['panel_source']==panel and z['program']==prog and z['analysis_level']=='TLS_inside_lineage')
  text(x,bottom+150,title,12);text(x,bottom+132,f'Genes: {cov["n_present"]}/{cov["n_requested"]}'+(f' | interaction P={float(t["P.Value"]):.3f}; q={float(t["adj.P.Val"]):.3f}' if t else ' | No eligible contrast'),9)
  for v in range(lo,hi+1):
   c.setStrokeColor(HexColor('#eeeeee'));c.line(x,y(v),x+335,y(v));text(x-22,y(v)-3,str(v),8)
  for j,(group,col) in enumerate(zip(groups,colors)):
   a=sorted([r for r in rr if r['group4']==group],key=lambda r:r['patient_id']);vals=np.array([float(r['program_score']) for r in a]);xx=x+35+j*86
   if t:assert len(a)==int(t['n_'+group])
   for r,v in zip(a,vals):
    jitter=(int(hashlib.sha256(r['patient_id'].encode()).hexdigest()[:6],16)%100/99-.5)*16
    c.setFillColor(HexColor(col));c.circle(xx+jitter,y(v),2.8,fill=1,stroke=0)
   if len(vals)>=3:
    q1,med,q3=np.quantile(vals,[.25,.5,.75]);iq=q3-q1;low=min(vals[vals>=q1-1.5*iq]);high=max(vals[vals<=q3+1.5*iq]);c.setStrokeColor(HexColor(col));c.setLineWidth(1.3);c.line(xx,y(low),xx,y(high));c.rect(xx-15,y(q1),30,y(q3)-y(q1));c.line(xx-15,y(med),xx+15,y(med))
   text(xx-29,bottom-18,labels[j],8);text(xx-9,bottom-31,f'n={len(a)}',8)
 text(30,56,'Score: mean gene-wise standardized pseudobulk expression. Each dot represents one patient.',10)
 text(30,39,'Boxes: median / IQR; whiskers: observed values within 1.5 IQR. Groups with n<3 show dots only.',9)
 text(30,22,'Interaction = (Non-O NAT - SFT) - (O NAT - SFT). Source q: '+('BH across programs within lineage / panel / contrast.' if page_kind=='R06' else 'original fine-bin family; see complete source tables.'),9)
 c.showPage()
c.save();doc=pdfium.PdfDocument(str(p))
for i,page in enumerate(doc):page.render(scale=1.3).to_pil().save(out/f'preview_{i+1}.png')
doc.close()
for srcp,name in [(vp,'ALL_LINEAGE_PATIENT_SCORES.tsv'),(tp,'ALL_LINEAGE_SEVEN_CONTRASTS.tsv'),(src/'00_audit/02_program_gene_coverage.tsv','GENE_COVERAGE.tsv'),(src/'00_audit/03_program_manifest.tsv','GENE_DEFINITIONS.tsv')]:shutil.copyfile(srcp,out/name)
(out/'MANIFEST.json').write_text(json.dumps({'source_sha256':hashlib.sha256(vp.read_bytes()).hexdigest(),'tests_sha256':hashlib.sha256(tp.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'new_tests':False,'patient_counts_checked':True,'status':'Supplementary display'},indent=2))

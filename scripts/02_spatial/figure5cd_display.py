from pathlib import Path
import csv,json,hashlib
import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/pdf/Figure5BC_clean_v1';OUT.mkdir(parents=True,exist_ok=True)
base=ROOT/'outputs/figure4_immune_organization_addon_v1/build_figure5b_interaction_A.py'
code=base.read_text().replace("output/pdf/Figure5B_interaction_A_v1","output/pdf/Figure5BC_clean_v1").replace('Figure5b_interaction_A','Figure5b_metabolic_interaction')
code=code.replace("'n = '+count","count").replace("'patient_values.tsv'","'Figure5b_patient_values.tsv'").replace("'group_means.tsv'","'Figure5b_group_means.tsv'").replace("'interaction_source.tsv'","'Figure5b_interaction_source.tsv'").replace("'MANIFEST.json'","'Figure5b_manifest.json'").replace('Display layout A; previous forest retained','Display layout A; clean version; previous forest retained')
exec(compile(code,str(base),'exec'),{'__file__':str(base)})
src=ROOT/'outputs/roi_corrected_reanalysis_20260913/results/R07/01_common_gene_scores/02_patient_TLS_T_proliferation_common13_score.tsv'
eff=ROOT/'outputs/roi_corrected_reanalysis_20260913/results/R07/02_fourgroup_effects/01_full_eligible_fourgroup_effects.tsv'
with src.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
with eff.open() as f: effects=list(csv.DictReader(f,delimiter='\t'))
def write(name,rr):
 with (OUT/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rr[0].keys(),delimiter='\t');w.writeheader();w.writerows(rr)
write('Figure5c_patient_values.tsv',rows)
c=canvas.Canvas(str(OUT/'Figure5c_TLS_T_proliferation.pdf'),pagesize=(740,450))
def t(x,y,s,size=10,col='#222222'):
 c.setFillColor(HexColor(col));c.setFont('Helvetica',size);c.drawString(x,y,s)
t(22,422,'c  T-cell proliferation-associated state',17)
t(22,401,'Selected TLS interior | Fixed 13-gene score',11)
groups=['O_SFT','O_NAT','NonO_SFT','NonO_NAT'];colors=['#1F77B4','#76B7E5','#2CA25F','#8AA62F']
summ=[];selected=[]
for pi,panel in enumerate(['2K','5K']):
 left=72+pi*355;right=left+260
 y=lambda v:120+(v+1.7)/3.4*220
 t(left,365,'Xenium '+panel,13)
 e=next(r for r in effects if r['score_name']=='TLS_T_proliferation_common13' and r['analysis_population']==panel+'_full_eligible' and r['contrast']=='ABOxTreatment_interaction');selected.append(e)
 t(left,349,f"Interaction P = {float(e['P.Value']):.3f}; q = {float(e['FDR_7contrasts']):.3f}",9)
 for tick in [-1.5,-1,-.5,0,.5,1,1.5]:
  c.setStrokeColor(HexColor('#E5E5E5'));c.setLineWidth(.5);c.line(left,y(tick),right,y(tick));t(left-27,y(tick)-3,f'{tick:g}',9)
 c.setStrokeColor(HexColor('#333333'));c.line(left,120,left,340);c.line(left,120,right,120)
 means={}
 for j,(g,col) in enumerate(zip(groups,colors)):
  rr=sorted([r for r in rows if r['panel_source']==panel and r['group4']==g],key=lambda r:r['patient_id'])
  vals=np.array([float(r['score']) for r in rr]);assert len(rr)==int(e['n_'+g]);assert all(r['n_genes_scored']=='13' for r in rr)
  assert len({r['patient_id'] for r in rr})==len(rr)
  xx=left+31+j*66;means[g]=float(vals.mean());med=float(np.median(vals))
  if len(vals)>=3:
   q1,q3=np.quantile(vals,[.25,.75],method='linear');iqr=q3-q1
   lo=min(vals[vals>=q1-1.5*iqr]);hi=max(vals[vals<=q3+1.5*iqr])
   c.setStrokeColor(HexColor(col));c.setLineWidth(1.2);c.line(xx,y(lo),xx,y(hi))
   for vv in [lo,hi]:c.line(xx-7,y(vv),xx+7,y(vv))
   c.setFillColor(HexColor(col));c.setFillAlpha(.12);c.rect(xx-16,y(q1),32,y(q3)-y(q1),fill=1,stroke=0);c.setFillAlpha(1)
   c.rect(xx-16,y(q1),32,y(q3)-y(q1),fill=0,stroke=1)
  c.setStrokeColor(HexColor('#333333'));c.setLineWidth(1.4);c.line(xx-16,y(med),xx+16,y(med))
  for k,v in enumerate(vals):
   c.setFillColor(HexColor(col));c.circle(xx+(k-(len(vals)-1)/2)*7,y(v),2.7,fill=1,stroke=0)
  t(xx-10 if j<2 else xx-18,104,'O' if j<2 else 'Non-O',10)
  t(xx-12,90,'SFT' if j%2==0 else 'NAT',10);t(xx-12,76,f'n = {len(vals)}',8)
  summ.append({'panel':panel,'group':g,'n':len(vals),'mean':float(vals.mean()),'median':med})
 assert abs((means['NonO_NAT']-means['NonO_SFT'])-(means['O_NAT']-means['O_SFT'])-float(e['effect']))<1e-10
c.saveState();c.translate(23,163);c.rotate(90);t(0,0,'Standardized 13-gene score',11);c.restoreState()
t(22,53,'Dots: patients. Bars: medians. Boxes: IQR (n >= 3); whiskers: values within 1.5 x IQR.',9)
t(22,35,'Panel-specific standardization; same cohort, endpoint-eligible patients differ between panels.',9)
t(22,17,'q: BH across seven contrasts per endpoint/panel. Proliferation is not a measure of tumor killing.',8)
c.save();write('Figure5c_group_summary.tsv',summ);write('Figure5c_interaction_source.tsv',selected)
doc=pdfium.PdfDocument(str(OUT/'Figure5c_TLS_T_proliferation.pdf'));assert len(doc)==1;doc[0].render(scale=1.7).to_pil().save(OUT/'Figure5c_TLS_T_proliferation.png');doc.close()
(OUT/'MANIFEST.json').write_text(json.dumps({'b_status':'Layout A; cleaned count typography only','c_status':'Display layout','sources':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [src,eff,base]},'builder':str(Path(__file__).resolve()),'builder_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'new_inference':False,'checks':'Group counts match effect-table denominators; all scores use 13 genes; source interactions reproduced within 1e-10'},indent=2))

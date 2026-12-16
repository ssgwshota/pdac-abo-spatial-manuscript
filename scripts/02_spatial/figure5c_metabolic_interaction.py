from pathlib import Path
import csv,json,hashlib
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor,white
import pypdfium2 as pdfium
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/pdf/Figure5B_interaction_A_v1';OUT.mkdir(parents=True,exist_ok=True)
src=ROOT/'output/pdf/Figure5_ABO_treatment_ROI_corrected_v1_0/source_data/MAIN_METABOLIC_PATIENT_VALUES.tsv'
eff=ROOT/'outputs/roi_corrected_reanalysis_20260913/results/R07/02_fourgroup_effects/01_full_eligible_fourgroup_effects.tsv'
with src.open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
with eff.open() as f: effects=list(csv.DictReader(f,delimiter='\t'))
assert len(rows)==22
def write(name,rr):
 with (OUT/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rr[0].keys(),delimiter='\t');w.writeheader();w.writerows(rr)
write('patient_values.tsv',rows)
c=canvas.Canvas(str(OUT/'Figure5b_interaction_A.pdf'),pagesize=(740,450))
def t(x,y,s,size=10,col='#222222'):
 c.setFillColor(HexColor(col));c.setFont('Helvetica',size);c.drawString(x,y,s)
def mark(x,y,col,abo,mean=False):
 c.setStrokeColor(HexColor(col));c.setFillColor(white if mean else HexColor(col));c.setLineWidth(1.7 if mean else .5)
 r=5 if mean else 2.8
 if abo=='O':c.circle(x,y,r,fill=1,stroke=1)
 else:c.rect(x-r,y-r,r*2,r*2,fill=1,stroke=1)
t(22,422,'b  ABO-by-treatment metabolic patterns',17)
t(22,401,'PDAC-classical cells | TLS-associated cores | HK2, PKM, SLC2A1',11)
for x,abo,col in [(546,'O','#1F77B4'),(625,'Non-O','#2CA25F')]:
 c.setStrokeColor(HexColor(col));c.setLineWidth(1.5);c.line(x,378,x+20,378);mark(x+10,378,col,abo,True);t(x+27,374,abo,10)
summaries=[];selected=[]
for pi,panel in enumerate(['2K','5K']):
 left=72+pi*355;right=left+260
 y=lambda v:120+(v+1.7)/3.4*220
 t(left,365,'Xenium '+panel,13)
 r=next(r for r in effects if r['score_name']=='Epithelial_PDACC_metabolic_3gene' and r['analysis_population']==panel+'_full_eligible' and r['contrast']=='ABOxTreatment_interaction');selected.append(r)
 t(left,349,f"Interaction P = {float(r['P.Value']):.2g}; q = {float(r['FDR_7contrasts']):.2g}",9)
 for tick in [-1.5,-1,-.5,0,.5,1,1.5]:
  c.setStrokeColor(HexColor('#E5E5E5'));c.setLineWidth(.5);c.line(left,y(tick),right,y(tick));t(left-27,y(tick)-3,f'{tick:g}',9)
 c.setStrokeColor(HexColor('#333333'));c.line(left,120,left,340);c.line(left,120,right,120)
 xs=[left+40,right-40]
 for abo,col in [('O','#1F77B4'),('NonO','#2CA25F')]:
  means=[]
  for xi,tr in enumerate(['SFT','NAT']):
   rr=sorted([r for r in rows if r['panel_source']==panel and r['group4']==abo+'_'+tr],key=lambda r:r['patient_id'])
   assert len(rr)=={'O_SFT':3,'O_NAT':2,'NonO_SFT':2,'NonO_NAT':4}[abo+'_'+tr]
   vals=[float(r['score']) for r in rr];m=sum(vals)/len(vals);means.append(m)
   summaries.append({'panel':panel,'group':abo+'_'+tr,'n':len(vals),'mean':m})
   for j,v in enumerate(vals):mark(xs[xi]+(j-(len(vals)-1)/2)*9,y(v),col,abo)
  c.setStrokeColor(HexColor(col));c.setLineWidth(1.5);c.line(xs[0],y(means[0]),xs[1],y(means[1]))
  for xx,m in zip(xs,means):mark(xx,y(m),col,abo,True)
 m={r['group']:r['mean'] for r in summaries if r['panel']==panel}
 assert abs((m['NonO_NAT']-m['NonO_SFT'])-(m['O_NAT']-m['O_SFT'])-float(r['effect']))<1e-10
 for xx,tr,count in zip(xs,['SFT','NAT'],['O: 3; Non-O: 2','O: 2; Non-O: 4']):
  t(xx-12,103,tr,11);t(xx-34,87,'n = '+count,8)
c.saveState();c.translate(23,163);c.rotate(90);t(0,0,'Standardized 3-gene score',11);c.restoreState()
t(22,61,'Small filled symbols: patients. Large open symbols and solid lines: group means.',9)
t(22,43,'Lines connect different patient groups, not paired pre/post-treatment measurements.',9)
t(22,25,'Panel-specific standardization; same cohort in 2K/5K. q: BH across seven contrasts per endpoint/panel.',8)
c.save();write('group_means.tsv',summaries);write('interaction_source.tsv',selected)
doc=pdfium.PdfDocument(str(OUT/'Figure5b_interaction_A.pdf'));doc[0].render(scale=1.7).to_pil().save(OUT/'Figure5b_interaction_A.png');doc.close()
(OUT/'MANIFEST.json').write_text(json.dumps({'status':'Display layout A; previous forest retained','sources':{str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in [src,eff]},'builder':str(Path(__file__).resolve()),'builder_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'checks':'22 observations; group counts asserted; mean differences reproduce source interactions within 1e-10','new_inference':False},indent=2))

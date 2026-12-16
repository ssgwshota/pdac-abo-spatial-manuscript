from pathlib import Path
import csv, hashlib, json
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/pdf/Figure5_reorder_review_v1'
OUT.mkdir(parents=True,exist_ok=True)
src=ROOT/'output/pdf/Figure5_ABO_treatment_ROI_corrected_v1_0/source_data/MAIN_METABOLIC_PATIENT_VALUES.tsv'
with src.open() as f: rows=[r for r in csv.DictReader(f,delimiter='\t') if r['panel_source']=='2K']
groups=['O_SFT','O_NAT','NonO_SFT','NonO_NAT']
colors=['#1F77B4','#76B7E5','#2CA25F','#8AA62F']
assert [sum(r['group4']==g for r in rows) for g in groups]==[3,2,2,4]
assert len({r['patient_id'] for r in rows})==11
with (OUT/'Figure5a_source_data.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
p=OUT/'Figure5a_metabolic_patient_scores.pdf'
c=canvas.Canvas(str(p),pagesize=(470,410))
def text(x,y,s,size=10,col='#222222'):
 c.setFillColor(HexColor(col));c.setFont('Helvetica',size);c.drawString(x,y,s)
text(22,382,'a  PDAC-classical metabolic state',16)
text(68,358,'Xenium 2K | TLS-associated cores',11)
y=lambda v:100+(v+1.7)/3.4*225
for tick in [-1.5,-1,-.5,0,.5,1,1.5]:
 c.setStrokeColor(HexColor('#E5E5E5'));c.setLineWidth(.5);c.line(68,y(tick),442,y(tick));text(39,y(tick)-3,f'{tick:g}',9)
c.setStrokeColor(HexColor('#333333'));c.line(68,100,68,325);c.line(68,100,442,100)
c.saveState();c.translate(20,165);c.rotate(90);text(0,0,'Standardized 3-gene score',10);c.restoreState()
for j,g in enumerate(groups):
 rr=sorted([r for r in rows if r['group4']==g],key=lambda r:r['patient_id']);x=112+j*96
 vals=[float(r['score']) for r in rr]
 c.setStrokeColor(HexColor('#222222'));c.setLineWidth(1.5);c.line(x-20,y(sum(vals)/len(vals)),x+20,y(sum(vals)/len(vals)))
 for k,v in enumerate(vals):
  c.setFillColor(HexColor(colors[j]));c.circle(x+(k-(len(vals)-1)/2)*8,y(v),3.8,stroke=0,fill=1)
 text(x-19,82,'O' if j<2 else 'Non-O',10);text(x-12,68,'SFT' if j%2==0 else 'NAT',10);text(x-12,54,f'n = {len(vals)}',9)
text(68,30,'HK2, PKM, SLC2A1 | Each dot: one patient',9)
text(68,15,'Black bars: group means',9)
c.save()
# Preserve the original explanatory figure and create its supplementary successor.
old=ROOT/'outputs/figure4_immune_organization_addon_v1/build_figure5a.py'
code=old.read_text().replace("out=root/'output/pdf/Figure5A_context_review_v1'","out=root/'output/pdf/Figure5_reorder_review_v1'")
code=code.replace("'Figure5a_tissue_contexts.pdf'","'Supplementary_tissue_contexts.pdf'").replace("'a | ABO and treatment context across two tissue compartments'","'ABO and treatment context across two tissue compartments'").replace("'preview.png'","'Supplementary_tissue_contexts.png'").replace("'MANIFEST.json'","'context_manifest.json'").replace("Figure5a review; no new analyses or group effect assertions","Supplementary explanatory diagram")
exec(compile(code,str(old),'exec'),{'__file__':str(old)})
doc=pdfium.PdfDocument(str(p));doc[0].render(scale=2).to_pil().save(OUT/'Figure5a_metabolic_patient_scores.png');doc.close()
(OUT/'MANIFEST.json').write_text(json.dumps({'source':str(src),'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'builder':str(Path(__file__).resolve()),'builder_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'status':'Panel a redrawn; original a moved to supplementary; no new inference','group_n':[3,2,2,4]},indent=2))

from pathlib import Path
import csv,json,hashlib
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/pdf/Figure5AB_publication_v1'
OUT.mkdir(parents=True,exist_ok=True)
# Reuse the panel a layout exactly, without regenerating the context diagram.
base=ROOT/'outputs/figure4_immune_organization_addon_v1/build_figure5a_results.py'
code=base.read_text().split('# Preserve the original explanatory figure')[0]
code=code.replace("OUT=ROOT/'output/pdf/Figure5_reorder_review_v1'","OUT=ROOT/'output/pdf/Figure5AB_publication_v1'")
exec(compile(code,str(base),'exec'),{'__file__':str(base)})
src=ROOT/'outputs/roi_corrected_reanalysis_20260913/results/R07/02_fourgroup_effects/01_full_eligible_fourgroup_effects.tsv'
with src.open() as f: allrows=list(csv.DictReader(f,delimiter='\t'))
rows=[next(r for r in allrows if r['score_name']=='Epithelial_PDACC_metabolic_3gene' and r['analysis_population']==p+'_full_eligible' and r['contrast']==cc) for cc in ['ABOxTreatment_interaction','NonO_NAT_vs_SFT'] for p in ['2K','5K']]
with (OUT/'Figure5b_source_data.tsv').open('w') as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter='\t');w.writeheader();w.writerows(rows)
c=canvas.Canvas(str(OUT/'Figure5b_metabolic_contrasts.pdf'),pagesize=(470,410))
def t(x,y,s,size=10,color='#222222'):
 c.setFillColor(HexColor(color));c.setFont('Helvetica',size);c.drawString(x,y,s)
t(22,382,'b  Metabolic score contrasts',16)
t(22,357,'PDAC-classical cells | TLS-associated cores',10)
t(326,329,'Estimate [95% CI]',9);t(326,315,'P / q',8)
x=lambda v:156+(v+4.5)/5.0*154
c.setStrokeColor(HexColor('#999999'));c.setLineWidth(.6);c.setDash(2,2);c.line(x(0),127,x(0),306);c.setDash()
for j,r in enumerate(rows):
 y=[284,244,184,144][j];col='#333333' if j%2==0 else '#777777'
 if j==0:t(22,305,'ABO x treatment',10)
 if j==2:t(22,205,'NAT - SFT / Non-O',10)
 t(36,y-3,'2K' if j%2==0 else '5K',10)
 e,lo,hi=[float(r[k]) for k in ['effect','CI95_low','CI95_high']]
 assert -4.5<lo<=e<=hi<.5
 c.setStrokeColor(HexColor(col));c.setFillColor(HexColor(col));c.setLineWidth(1.3);c.line(x(lo),y,x(hi),y)
 for v in [lo,hi]:c.line(x(v),y-3,x(v),y+3)
 if j%2==0:c.circle(x(e),y,3.5,fill=1,stroke=0)
 else:c.rect(x(e)-3,y-3,6,6,fill=1,stroke=0)
 t(326,y+3,f'{e:.2f} [{lo:.2f}, {hi:.2f}]',8)
 t(326,y-11,f"{float(r['P.Value']):.2g} / {float(r['FDR_7contrasts']):.2g}",8)
c.setStrokeColor(HexColor('#333333'));c.line(156,117,310,117)
for v in [-4,-3,-2,-1,0]:
 c.line(x(v),117,x(v),112);t(x(v)-4,99,str(v),9)
t(153,81,'Score difference (95% CI)',10)
t(22,53,'Interaction = (Non-O NAT - SFT) - (O NAT - SFT)',9)
t(22,36,'q: BH adjustment across seven contrasts per endpoint/panel',8)
t(22,20,'Patient-level, cross-sectional contrasts; not treatment effects.',8)
c.save()
for name in ['Figure5a_metabolic_patient_scores','Figure5b_metabolic_contrasts']:
 doc=pdfium.PdfDocument(str(OUT/(name+'.pdf')));assert len(doc)==1
 doc[0].render(scale=2).to_pil().save(OUT/(name+'.png'));doc.close()
(OUT/'MANIFEST.json').write_text(json.dumps({'a_status':'Clean export retains layout and values','b_status':'Source estimates unchanged','builder':str(Path(__file__).resolve()),'builder_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'a_layout_builder':str(base),'a_layout_sha256':hashlib.sha256(base.read_bytes()).hexdigest(),'b_source':str(src),'b_source_sha256':hashlib.sha256(src.read_bytes()).hexdigest()},indent=2))

# Figure 4e (2K) and Supplementary Figure 7a (5K): paired EMT scores in CAF
# subtypes, TLS interior versus distal tissue.
# Input directory: SUBTYPE_PAIRS.tsv and SUBTYPE_EXPLORATORY_TESTS.tsv written by
# figure4e_supplementary_figure7a_caf_subtype_emt_scores.R.
#
# Usage: python figure4e_supplementary_figure7a_caf_subtype_emt_plot.py <2K|5K> <input_dir> <output_dir>
from pathlib import Path
import csv,math,json,hashlib,sys,shutil
import numpy as np
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
src=Path(sys.argv[2]);out=Path(sys.argv[3]);out.mkdir(parents=True,exist_ok=True)
mode=sys.argv[1] if len(sys.argv)>1 else 'candidate'
def read(n):
 with (src/n).open() as f:return list(csv.DictReader(f,delimiter='\t'))
rows=read('SUBTYPE_PAIRS.tsv');tests=read('SUBTYPE_EXPLORATORY_TESTS.tsv')
lo=math.floor(min(float(r[z]) for r in rows for z in ['inside','distal']));hi=math.ceil(max(float(r[z]) for r in rows for z in ['inside','distal']))
p=out/('CAF_subtype_EMT_candidate.pdf' if mode=='candidate' else 'Main_CAF_subtype_EMT_2K.pdf' if mode=='2K' else 'Supplementary_CAF_subtype_EMT_5K.pdf');c=canvas.Canvas(str(p),pagesize=(900,440))
def text(x,y,s,size=10):
 c.setFillColor(HexColor('#222222'));c.setFont('Helvetica',size);c.drawString(x,y,s)
for panel,color in [('2K','#0072B2'),('5K','#D55E00')]:
 if mode!='candidate' and panel!=mode:continue
 text(30,408,f'CAF subtype Hallmark EMT-related expression | {panel}',18)
 for j,sub in enumerate(['Fibroblast','apCAF','iCAF','myCAF']):
  x=60+j*210;y=lambda v:105+(v-lo)/(hi-lo)*205
  rr=[r for r in rows if r['panel']==panel and r['subtype']==sub];text(x,373,f'{sub} | n={len(rr)} '+('pair' if len(rr)==1 else 'pairs'),12)
  tt=[r for r in tests if r['panel']==panel and r['subtype']==sub]
  text(x,353,f'P={float(tt[0]["p"]):.4g}; q={float(tt[0]["q"]):.4g}' if tt and tt[0]['p'] else 'Descriptive only' if rr else 'No eligible paired contrast',9)
  for v in range(lo,hi+1):
   c.setStrokeColor(HexColor('#eeeeee'));c.line(x,y(v),x+155,y(v));text(x-18,y(v)-3,str(v),8)
  for r in rr:
   c.setStrokeColor(HexColor('#bbbbbb'));c.setLineWidth(.7);c.line(x+25,y(float(r['inside'])),x+130,y(float(r['distal'])))
   c.setFillColor(HexColor(color))
   for xx,k in [(x+25,'inside'),(x+130,'distal')]:c.circle(xx,y(float(r[k])),2.8,fill=1,stroke=0)
  if len(rr)>=3:
   for xx,k in [(x+25,'inside'),(x+130,'distal')]:
    a=np.array([float(r[k]) for r in rr]);q1,med,q3=np.quantile(a,[.25,.5,.75]);iq=q3-q1;l=min(a[a>=q1-1.5*iq]);h=max(a[a<=q3+1.5*iq]);c.setStrokeColor(HexColor(color));c.setLineWidth(1.3);c.line(xx,y(l),xx,y(h));c.rect(xx-15,y(q1),30,y(q3)-y(q1));c.line(xx-15,y(med),xx+15,y(med))
  text(x,85,'Inside TLS',9);text(x+113,85,'Distal',9)
 text(30,52,'Mean log2 CPM across measured EMT genes; paired patient-zones require >=20 cells.',10)
 text(30,34,'Existing annotation labels; exploratory paired sign-flip tests and within-panel BH. No tests for n<4.',9)
 text(30,18,'Scores are normalized separately by subtype/panel; compare within subtype, not absolute levels across subtypes.',9)
 c.showPage()
c.save();doc=pdfium.PdfDocument(str(p))
for i,page in enumerate(doc):page.render(scale=1.2).to_pil().save(out/f'{mode}_preview_{i+1}.png')
doc.close()
for name in ['SUBTYPE_PAIRS.tsv','SUBTYPE_EXPLORATORY_TESTS.tsv']:shutil.copyfile(src/name,out/name)
(out/f'MANIFEST_{mode}.json').write_text(json.dumps({'source_sha256':hashlib.sha256((src/'SUBTYPE_PAIRS.tsv').read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'pdf_sha256':hashlib.sha256(p.read_bytes()).hexdigest()},indent=2))

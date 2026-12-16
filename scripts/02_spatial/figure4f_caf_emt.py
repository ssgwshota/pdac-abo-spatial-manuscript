from pathlib import Path
import csv,math,statistics,hashlib,json,shutil,sys
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
root=Path(__file__).resolve().parents[2];src=root/'outputs/figure4_immune_organization_addon_v1/EMT_verified_results';out=root/'output/pdf/Figure4H_EMT_CAF_review_v1';out.mkdir(parents=True,exist_ok=True)
mode=sys.argv[1] if len(sys.argv)>1 else 'review'
if mode!='review':
 src=root/'outputs/figure4_immune_organization_addon_v1/EMT_expanded_results'
 out=root/'output/pdf/Figure4H_EMT_CAF_clean_v2';out.mkdir(parents=True,exist_ok=True)
if mode in ['box','publication']:
 out=root/'output/pdf/Figure4H_box_review_v1';out.mkdir(parents=True,exist_ok=True)
if mode=='publication':
 out=root/'output/pdf/Figure4H_box_publication_v1';out.mkdir(parents=True,exist_ok=True)
with (src/'PAIRED_VALUES.tsv').open() as f:rows=[r for r in csv.DictReader(f,delimiter='\t') if r['subset']=='CAF']
with (src/'EXPLORATORY_TESTS.tsv').open() as f:tests={(r['panel'],r['variant']):r for r in csv.DictReader(f,delimiter='\t') if r['subset']=='CAF'}
lo=math.floor(min(float(r[z]) for r in rows for z in ['inside','distal']));hi=math.ceil(max(float(r[z]) for r in rows for z in ['inside','distal']))
p=out/('Supplementary_CAF_EMT_shared72.pdf' if mode=='shared' else 'Figure4h_CAF_Hallmark_EMT.pdf');c=canvas.Canvas(str(p),pagesize=(720,490))
def text(x,y,s,size=10,col='#222222'):
 c.setFillColor(HexColor(col));c.setFont('Helvetica',size);c.drawString(x,y,s)
for variant in (['full_panel','shared_universe'] if mode=='review' else ['shared_universe' if mode=='shared' else 'full_panel']):
 text(30,456,('h | ' if mode!='shared' else '')+'CAF Hallmark EMT-related expression',18)
 text(30,430,'Measured EMT genes: 2K, 127; 5K, 100' if variant=='full_panel' else 'Sensitivity: 72 shared EMT genes',11)
 for x,panel,col in [(95,'2K','#0072B2'),(415,'5K','#D55E00')]:
  rr=sorted([r for r in rows if r['panel']==panel and r['variant']==variant],key=lambda r:r['patient_id']);t=tests[panel,variant]
  assert len(rr)==int(t['n']);assert abs(statistics.mean(float(r['inside'])-float(r['distal']) for r in rr)-float(t['mean_delta']))<1e-10
  text(x,397,f'{panel} | n={len(rr)} paired patients',12)
  text(x,378,f'P={float(t["p"]):.4g}; q={float(t["q"]):.4g}',10)
  y=lambda v:120+(v-lo)/(hi-lo)*230
  for v in range(lo,hi+1):
   c.setStrokeColor(HexColor('#eeeeee'));c.line(x,y(v),x+190,y(v));text(x-22,y(v)-3,str(v),9)
  for r in rr:
   a,b=float(r['inside']),float(r['distal']);c.setStrokeColor(HexColor('#bbbbbb'));c.setLineWidth(.8);c.line(x+30,y(a),x+160,y(b))
   c.setFillColor(HexColor(col));c.circle(x+30,y(a),3,fill=1,stroke=0);c.circle(x+160,y(b),3,fill=1,stroke=0)
  if mode in ['box','publication']:
   import numpy as np
   for xx,key in [(x+30,'inside'),(x+160,'distal')]:
    vals=np.array([float(r[key]) for r in rr]);q1,med,q3=np.quantile(vals,[.25,.5,.75]);iqr=q3-q1
    low=min(vals[vals>=q1-1.5*iqr]);high=max(vals[vals<=q3+1.5*iqr])
    c.setStrokeColor(HexColor(col));c.setLineWidth(1.5)
    c.line(xx,y(low),xx,y(high));c.line(xx-8,y(low),xx+8,y(low));c.line(xx-8,y(high),xx+8,y(high))
    c.rect(xx-19,y(q1),38,y(q3)-y(q1),fill=0,stroke=1);c.line(xx-19,y(med),xx+19,y(med))
  text(x+6,97,'Inside TLS',10);text(x+139,97,'Distal',10)
  text(x+15,76,f'Mean inside - distal: {float(t["mean_delta"]):.3f}',10)
 c.saveState();c.translate(28,148);c.rotate(90);text(0,0,'Mean log2 CPM across EMT genes',10);c.restoreState()
 text(30,44,'Paired CAF scores; distal >200 µm from nearest selected TLS-cell centroid, not histological boundary.',9)
 text(30,27,'Exact sign-flip test; fixed BH family per panel. Scores are not calibrated across panels or cell types.',9)
 c.showPage()
c.save();doc=pdfium.PdfDocument(str(p))
for i,page in enumerate(doc):page.render(scale=1.3).to_pil().save(out/f'{mode}_preview_{i+1}.png')
doc.close()
for name in ['PAIRED_VALUES.tsv','EXPLORATORY_TESTS.tsv']:shutil.copyfile(src/name,out/name)
(out/f'MANIFEST_{mode}.json').write_text(json.dumps({'source_sha256':hashlib.sha256((src/'PAIRED_VALUES.tsv').read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'pdf_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'new_tests':False,'mean_delta_checked':True,'status':'Box + dot' if mode=='publication' else 'clean layout','mode':mode},indent=2))

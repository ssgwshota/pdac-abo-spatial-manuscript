# Supplementary Figure 6c: patient-level agreement between 50- and 100-um
# neighbourhood assignments.
# Input: a table with the columns panel_source (2K or 5K), patient_id and
# same_niche_fraction (0-1), one row per patient and panel.
#
# Usage: python supplementary_figure6c_radius_agreement.py <source.tsv> <output_dir>
import sys
from pathlib import Path
import csv,json,hashlib,shutil,random
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
src=Path(sys.argv[1])
out=Path(sys.argv[2]);out.mkdir(parents=True,exist_ok=True)
with src.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
d={p:{r['patient_id']:float(r['same_niche_fraction'])*100 for r in rows if r['panel_source']==p} for p in ['2K','5K']}
colors={'2K':'#0072B2','5K':'#D55E00'}
p=out/'Supplementary_niche_radius_AC.pdf';c=canvas.Canvas(str(p),pagesize=(1080,490))
def text(x,y,s,size=10,color='#222222'):
 c.setFillColor(HexColor(color));c.setFont('Helvetica',size);c.drawString(x,y,s)
def line(x,y,a,b,color='#dddddd',w=.7):
 c.setStrokeColor(HexColor(color));c.setLineWidth(w);c.line(x,y,a,b)
def quantile(v,q):
 s=sorted(v);i=(len(s)-1)*q;k=int(i);return s[k]+(s[min(k+1,len(s)-1)]-s[k])*(i-k)
text(30,456,'Neighborhood-radius sensitivity | 50 vs 100 µm',18)
text(30,418,'Patient-level distribution',13)
text(448,418,'Patient-level assignment fractions',13)
for v in [0,20,40,60,80,100]:
 y=112+v*2.65;line(80,y,362,y);text(53,y-3,str(v),9)
c.saveState();c.translate(27,178);c.rotate(90);text(0,0,'Same niche assignment (%)',11);c.restoreState()
rng=random.Random(20260915)
for x,panel in [(156,'2K'),(289,'5K')]:
 v=list(d[panel].values());q1,med,q3=[quantile(v,q) for q in [.25,.5,.75]];iqr=q3-q1
 lo=min(z for z in v if z>=q1-1.5*iqr);hi=max(z for z in v if z<=q3+1.5*iqr)
 line(x,112+lo*2.65,x,112+hi*2.65,'#444444',1)
 for z in [lo,hi]:line(x-12,112+z*2.65,x+12,112+z*2.65,'#444444',1)
 c.setFillColor(HexColor('#E6F0F6' if panel=='2K' else '#FBEAE2'));c.setStrokeColor(HexColor(colors[panel]));c.rect(x-27,112+q1*2.65,54,(q3-q1)*2.65,fill=1,stroke=1)
 for z in v:
  c.setFillColor(HexColor(colors[panel]));c.circle(x+rng.uniform(-20,20),112+z*2.65,2.6,stroke=0,fill=1)
 line(x-27,112+med*2.65,x+27,112+med*2.65,'#222222',1.8)
 text(x-49,391,f'n={len(v)}; median {med:.1f}%',9)
 text(x-10,89,panel,11,colors[panel])
for x,panel in [(508,'2K'),(790,'5K')]:
 text(x,391,panel,12,colors[panel])
 for i,(pt,v) in enumerate(sorted(d[panel].items())):
  y=364-i*21;text(x-60,y+3,pt,9)
  c.setFillColor(HexColor('#dddddd'));c.rect(x,y,190,12,fill=1,stroke=0)
  c.setFillColor(HexColor(colors[panel]));c.rect(x,y,1.9*v,12,fill=1,stroke=0)
  text(x+195,y+3,f'{v:.1f}%',8)
 for v in [0,25,50,75,100]:text(x+1.9*v-4,110,str(v),8)
 text(x+27,89,'Assignment fraction (%)',10)
text(448,66,'Blue / orange: same niche assignment     Gray: different niche assignment',9)
text(30,39,'Box: Q1-Q3; center line: median; whiskers: observations within 1.5 IQR. Dots: patients. Both views use the same data.',9)
text(30,22,'Patient-weighted summaries; no new tests. Classification stability is not biological validation. 2K and 5K are not independent cohorts.',9)
c.save()
doc=pdfium.PdfDocument(str(p));doc[0].render(scale=1.3).to_pil().save(out/'Supplementary_niche_radius_AC.png');doc.close()
shutil.copyfile(src,out/'SOURCE_DATA.tsv')
assert src.read_bytes()==(out/'SOURCE_DATA.tsv').read_bytes()
(out/'MANIFEST.json').write_text(json.dumps({'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'pdf_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'new_tests':False},indent=2))
print(p)

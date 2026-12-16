from pathlib import Path
from PIL import Image
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
import hashlib,json
ROOT=Path(__file__).resolve().parents[2]
SRC=ROOT/'outputs/figure3_rebuild'
OUT=ROOT/'output/pdf/Figure3_CD21_publication_v1';OUT.mkdir(parents=True,exist_ok=True)
def text(c,x,y,s,size=9):
 c.setFillColorRGB(0,0,0);c.setFont('Helvetica',size);c.drawString(x,y,s)
def triptych_pdf(name,rows,panel):
 w=540;h=460;c=canvas.Canvas(str(OUT/name),pagesize=(w,h));c.setTitle(name[:-4])
 text(c,12,h-18,panel,12)
 titles=['CD21','Xenium cell classification','Overlay']
 for rid,(title,path) in enumerate(rows):
  im=Image.open(path);ytop=h-60-rid*200
  text(c,12,ytop+18,title,9)
  for j,head in enumerate(titles):
   x=12+j*175;crop=im.crop((28+j*1128,100,28+j*1128+1100,1200))
   c.drawImage(ImageReader(crop),x,ytop-166,width=166,height=166)
   text(c,x,ytop+4,head,8)
 # Common classification legend; channel legend separate.
 y=13;x=12
 for label,col in [('B','#984EA3'),('T','#377EB8'),('GC B','#682078'),('FDC','#BA8B42'),('Tfh','#168C92'),('Context','#D9D9D9')]:
  c.setFillColor(col);c.circle(x+3,y+2,2.5,stroke=0,fill=1);text(c,x+9,y,label,7);x+=57
 text(c,360,y,'CD21: cyan; FDC centres: open circles',7)
 c.save()
triptych_pdf('Main_Figure3d_CD21_spatial.pdf',[
 ('PATIENT_11 | Early',SRC/'CD21_triptych_v3_cyan/PATIENT_11_early_CD21_Xenium_triptych.png'),
 ('PATIENT_11 | Immature',SRC/'CD21_triptych_v3_cyan/PATIENT_11_immature_CD21_Xenium_triptych.png')],'d')
triptych_pdf('Supplementary_CD21_references.pdf',[
 ('PATIENT_12 | Mature TLS',SRC/'CD21_references_cyan_v1/PATIENT_12_mature_CD21_Xenium_triptych.png'),
 ('PATIENT_12 | Lymph node reference',SRC/'CD21_references_cyan_v1/PATIENT_12_lymphoid_CD21_Xenium_triptych.png')],'CD21 reference fields')
# Preserve every plotted observation, box and statistic from the final artwork.
im=Image.open(SRC/'CD21_patient_v1/CD21_patient_difference_box_dot.png')
c=canvas.Canvas(str(OUT/'Main_Figure3e_CD21_patient.pdf'),pagesize=(390,305))
text(c,12,289,'e',12)
text(c,30,289,'CD21 intensity difference relative to B / GC B (raw units)',9)
c.drawImage(ImageReader(im.crop((95,170,1260,930))),12,38,width=366,height=239)
text(c,12,20,'Each dot represents one patient. Dashed line: no difference.',8)
text(c,12,8,'P values test each difference against zero, not the two boxes against each other.',7)
c.save()
# Coverage panel: exact measured-gene availability, not observed expression.
c=canvas.Canvas(str(OUT/'Next_candidate_FDC_marker_coverage.pdf'),pagesize=(470,320))
text(c,18,299,'FDC marker availability across the two panels',13)
text(c,18,279,'Measured genes used for the FDC candidate program',9)
genes=['CR1','CR2','CXCL13','VCAM1','ICAM1','FDCSP','CLU','C7']
text(c,185,251,'ASTRA 2K',10);text(c,290,251,'Xenium 5K',10)
for i,g in enumerate(genes):
 y=226-i*23;text(c,50,y,g,10)
 for j in range(2):
  x=210+j*105;yes=j==0 or i<5
  c.setStrokeColor('#555555');c.setFillColor('#BA8B42' if yes else '#FFFFFF');c.circle(x,y+3,5,stroke=1,fill=1)
  if not yes:text(c,x+14,y,'Not in panel',8)
text(c,18,22,'Filled: measured in the panel. Open: not measured, not biological absence.',8)
text(c,18,9,'Descriptive coverage; no statistical test or accuracy comparison.',8)
c.save()
files={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in OUT.glob('*.pdf')}
(OUT/'MANIFEST.json').write_text(json.dumps(files,indent=2))
print(OUT)
import pypdfium2 as pdfium
qa=ROOT/'tmp/pdfs/cd21';qa.mkdir(parents=True,exist_ok=True)
for path in OUT.glob('*.pdf'):
 doc=pdfium.PdfDocument(path)
 doc[0].render(scale=2.5).to_pil().save(qa/(path.stem+'.png'))
 doc.close()

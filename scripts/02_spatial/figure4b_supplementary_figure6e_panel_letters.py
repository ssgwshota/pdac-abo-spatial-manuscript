from pathlib import Path
from io import BytesIO
from pypdf import PdfReader,PdfWriter
from reportlab.pdfgen import canvas
import pypdfium2 as pdfium
import hashlib,json
root=Path(__file__).resolve().parents[2];out=root/'output/pdf/Figure4CD_adopted_v1';out.mkdir(parents=True,exist_ok=True)
specs=[('Figure4c_ST_distance_niches.pdf','TLS_distance_explanation_v1/Supplementary_TLS_distance_ST_and_schematic.pdf',[0,1],'c'),('Figure4d_distance_niche_composition.pdf','Figure4C_distance_review_v1/Figure4c_distance_niche_composition.pdf',[0,1],'d')]
manifest=[]
for name,source,pages,letter in specs:
 src=root/'output/pdf'/source;r=PdfReader(src);w=PdfWriter()
 for i in pages:
  page=r.pages[i];ww=float(page.mediabox.width);hh=float(page.mediabox.height)
  buf=BytesIO();c=canvas.Canvas(buf,pagesize=(ww,hh))
  if letter=='d':
   c.setFillColorRGB(1,1,1);c.rect(ww*.025,hh*.92,ww*.065,hh*.07,fill=1,stroke=0)
   c.setFillColorRGB(0,0,0);c.setFont('Helvetica-Bold',19);c.drawString(ww*.04,hh*.95,'d')
  else:
   # Clear a small blank right header area; leave the full original title intact.
   c.setFillColorRGB(0,0,0);c.setFont('Helvetica-Bold',20);c.drawRightString(ww*.975,hh*.94,'c')
  c.save();buf.seek(0);page.merge_page(PdfReader(buf).pages[0]);w.add_page(page)
 p=out/name
 with p.open('wb') as f:w.write(f)
 doc=pdfium.PdfDocument(str(p))
 for i,page in enumerate(doc):page.render(scale=1.1).to_pil().save(out/f'{letter}_{i+1}.png')
 doc.close();manifest.append(dict(output=name,source=str(src),source_pages=[i+1 for i in pages],sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
(out/'MANIFEST.json').write_text(json.dumps(manifest,indent=2))

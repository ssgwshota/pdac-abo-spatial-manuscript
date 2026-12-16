from pathlib import Path
from io import BytesIO
from pypdf import PdfReader, PdfWriter
from reportlab.pdfgen import canvas

base = Path('outputs/figure2_rebuild')
src = base / 'Figure2_individual_major_fine_v2_1/EDFig2a_i_5K_Slide0050572_Fine.pdf'
out = base / 'SupplementaryFigure2A_v1'
out.mkdir(exist_ok=True)
doc = PdfReader(src)
p = doc.pages[0]
w,h = float(p.mediabox.width),float(p.mediabox.height)
buf=BytesIO()
c=canvas.Canvas(buf,pagesize=(w,h))
c.setFillColorRGB(1,1,1)
c.rect(0,h*.942,w,h*.058,fill=1,stroke=0)
c.setFillColorRGB(0,0,0)
c.setFont('Helvetica-Bold',16)
c.drawString(w*.184,h*.954,'Supplementary Fig. 2a | 5K | Slide 0050572')
c.save()
buf.seek(0)
p.merge_page(PdfReader(buf).pages[0])
writer=PdfWriter()
writer.add_page(p)
with open(out / 'Supplementary_Fig2a.pdf','wb') as f: writer.write(f)

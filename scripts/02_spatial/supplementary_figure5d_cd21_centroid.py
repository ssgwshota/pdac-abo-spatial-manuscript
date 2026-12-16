from pathlib import Path
from PIL import Image
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
import pypdfium2 as pdfium,hashlib,json
root=Path(__file__).resolve().parents[2]
out=root/'output/pdf/Figure3_CD21_publication_v1'
src=root/'outputs/figure3_rebuild/CD21_centroid5_v1/CD21_patient_difference_box_dot.png'
pdf=out/'Supplementary_candidate_CD21_centroid5.pdf'
im=Image.open(src)
c=canvas.Canvas(str(pdf),pagesize=(420,355))
c.setTitle('CD21 protein extraction sensitivity')
c.setFont('Helvetica',12);c.drawString(12,333,'CD21 protein extraction sensitivity')
c.setFont('Helvetica',9);c.drawString(12,316,'Centroid five-pixel cross median; difference relative to B / GC B')
c.drawImage(ImageReader(im.crop((95,170,1260,930))),12,42,width=396,height=258)
c.setFont('Helvetica',8);c.drawString(12,28,'Raw intensity differences. Each dot represents one patient.')
c.setFont('Helvetica',7);c.drawString(12,15,'Same images and frozen RNA groups as Main Fig. 3e; not independent validation.')
c.save()
doc=pdfium.PdfDocument(pdf);doc[0].render(scale=2.5).to_pil().save(src.parent/'PREVIEW.png');doc.close()
(src.parent/'PDF_MANIFEST.json').write_text(json.dumps({'pdf':str(pdf),'sha256':hashlib.sha256(pdf.read_bytes()).hexdigest(),'source_png_sha256':hashlib.sha256(src.read_bytes()).hexdigest()},indent=2))
print(pdf)

from pathlib import Path
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
import hashlib,json
root=Path(__file__).resolve().parents[2];out=root/'output/pdf/Figure5A_context_review_v1';out.mkdir(parents=True,exist_ok=True)
p=out/'Figure5a_tissue_contexts.pdf';c=canvas.Canvas(str(p),pagesize=(780,440))
def t(x,y,s,size=11,color='#222222'):
 c.setFillColor(HexColor(color));c.setFont('Helvetica',size);c.drawString(x,y,s)
t(28,407,'a | ABO and treatment context across two tissue compartments',18)
t(28,379,'Observational comparisons in Xenium 2K and 5K',12)
for x,label in [(45,'O / SFT'),(230,'O / NAT'),(415,'Non-O / SFT'),(600,'Non-O / NAT')]:
 c.setStrokeColor(HexColor('#888888'));c.roundRect(x,331,135,30,5,stroke=1,fill=0);t(x+17,342,label,11)
for x,col,title,lines in [(30,'#D55E00','TLS-associated core',[
 ('Cell population','PDAC-classical cells'),('Fixed RNA endpoint','SLC2A1 + HK2 + PKM'),('Additional measurement','Patient-level PhenoCycler GLUT1')]),(410,'#377EB8','Selected TLS interior',[
 ('Cell population','T cells'),('Fixed RNA endpoint','13 common proliferation genes'),('Cross-panel comparison','Paired patients, separate sections')])]:
 c.setStrokeColor(HexColor(col));c.setLineWidth(1.5);c.roundRect(x,119,340,185,8,stroke=1,fill=0);t(x+15,278,title,16,col)
 for j,(label,value) in enumerate(lines):t(x+15,251-j*48,label,9,'#666666');t(x+15,233-j*48,value,12)
t(30,87,'Analysis unit: patient | Eligible observations and sample sizes reported separately for each endpoint',10)
t(30,64,'ABO contrasts within SFT / NAT and the ABO-by-treatment interaction',12)
t(30,39,'TLS-associated core and selected TLS interior define different sampling regions.',10)
t(30,22,'Cross-sectional associations; patient-level RNA scores are standardized within each panel.',10)
c.save();doc=pdfium.PdfDocument(str(p));doc[0].render(scale=1.5).to_pil().save(out/'preview.png');doc.close()
(out/'MANIFEST.json').write_text(json.dumps({'basis':'output/pdf/Figure5_ABO_treatment_ROI_corrected_v1_0 and outputs/roi_corrected_reanalysis_20260913/code/build_figure5_ROI_corrected.py','status':'Figure5a review; no new analyses or group effect assertions','script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},indent=2))

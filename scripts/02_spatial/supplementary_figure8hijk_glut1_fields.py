from pathlib import Path
import csv,gzip,json,hashlib
import numpy as np
from PIL import Image,ImageDraw
from reportlab.pdfgen import canvas
from reportlab.lib.colors import HexColor
import pypdfium2 as pdfium
root=Path(__file__).resolve().parents[2]
old=root/'output/pdf/Figure5D_GLUT1_triptych_review/source_images'
raw=root/'output/pdf/Figure5e_AB_magenta_review/native_images'
out=root/'output/pdf/Figure5D_GLUT1_green_v1';out.mkdir(parents=True,exist_ok=True)
palpath=root/'outputs/figure2_rebuild/Figure2_individual_major_fine_v2_1/FINE_PALETTE_REVIEW.tsv'
with palpath.open() as f:pal={r['label']:r['color'] for r in csv.DictReader(f,delimiter='\t')}
with gzip.open(old/'PLOTTED_CELLS.tsv.gz','rt') as f:rows=list(csv.DictReader(f,delimiter='\t'))
with (old/'JOIN_AND_FIELD_QC.tsv').open() as f:qc={r['patient']:r for r in csv.DictReader(f,delimiter='\t')}
meta=json.loads((raw/'PROVENANCE.json').read_text())
groups=['O / SFT','O / NAT','Non-O / SFT','Non-O / NAT']
pdf=out/'Figure5d_GLUT1_green_Xenium_triptych.pdf';c=canvas.Canvas(str(pdf),pagesize=(1000,515))
def text(x,y,s,size=10):c.setFillColor(HexColor('#222222'));c.setFont('Helvetica',size);c.drawString(x,y,s)
audit=[]
for field,group in zip(meta['fields'],groups):
 patient=field['patient'];size=900;s=field['side'];x0,y0=field['x'],field['y'];hi=field['display_high']
 data=np.asarray(Image.open(raw/f'{patient}_GLUT1_raw.tif'))
 assert data.shape==(s,s) and hi==164
 lum=np.uint8(np.clip(data.astype(float)/hi,0,1)*255)
 native=Image.fromarray(np.stack([np.zeros_like(lum),lum,np.zeros_like(lum)],axis=-1)).resize((size,size),Image.Resampling.LANCZOS)
 classification=Image.new('RGB',(size,size),'white');overlay=native.copy()
 a=ImageDraw.Draw(classification);b=ImageDraw.Draw(overlay)
 rr=[r for r in rows if r['patient_id']==patient]
 assert len(rr)==int(qc[patient]['plotted_n'])
 n=0
 for r in rr:
  x=(float(r['projected_centroid_x_px'])-x0)/s*size;y=(float(r['projected_centroid_y_px'])-y0)/s*size
  assert 0<=x<size and 0<=y<size
  col=pal[r['display_label']]
  a.ellipse((x-4,y-4,x+4,y+4),fill=col)
  if r['annotation_final']=='PDAC_classical':
   b.ellipse((x-8,y-8,x+8,y+8),outline='#000000',width=6)
   b.ellipse((x-7,y-7,x+7,y+7),outline=col,width=4);n+=1
 assert n==int(qc[patient]['plotted_PDACC'])
 text(15,493,f'd | {patient} | {group} | GLUT1 and Xenium',15)
 titles=['GLUT1 (green pseudocolor)','Xenium cell classification','Merge: GLUT1 + PDAC-classical']
 for j,(image,title) in enumerate(zip([native,classification,overlay],titles)):
  path=out/f'{patient}_{j+1}.png';image.save(path);left=15+j*330
  text(left,467,title,11);c.drawImage(str(path),left,130,315,315)
 labels=[k for k in pal if k in {r['display_label'] for r in rr}]
 for j,label in enumerate(labels):
  x=15+(j%8)*123;y=118-(j//8)*11
  c.setFillColor(HexColor(pal[label]));c.circle(x+2,y+2,2,fill=1,stroke=0);text(x+8,y,label,7)
 text(15,49,'GLUT1: shared linear 0-164 range; green is pseudocolor, not GFP expression. No change to image intensity limits.',8)
 text(15,35,'Open circles: PDAC-classical projected centroids, not cell boundaries. Cell colors match the existing UMAP palette.',8)
 text(15,21,'Native 1536 x 1536 px field.',8)
 c.showPage();audit.append({'patient':patient,'plotted_cells':len(rr),'plotted_PDACC':n,'classification_radius_px':4,'overlay_radius_px':7,'overlay_line_px':4,'black_halo_radius_px':8,'GLUT1_color':'#00FF00','display_limits':[0,164],'coordinates_unchanged':True})
c.save();d=pdfium.PdfDocument(str(pdf))
for i,page in enumerate(d):page.render(scale=1.3).to_pil().save(out/f'page_{i+1}.png')
d.close()
sources=[Path(__file__),palpath,old/'PLOTTED_CELLS.tsv.gz',old/'JOIN_AND_FIELD_QC.tsv',raw/'PROVENANCE.json']+[raw/f"{f['patient']}_GLUT1_raw.tif" for f in meta['fields']]
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
(out/'MANIFEST.json').write_text(json.dumps({'changes':'Display only; native signal LUT magenta to green, larger classification dots and thicker opaque centroid rings with black halo','new_statistics':False,'source_sha256':{str(p):sha(p) for p in sources},'pdf_sha256':sha(pdf),'audit':audit},indent=2))

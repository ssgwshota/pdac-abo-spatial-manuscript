from pathlib import Path
import json, hashlib
import numpy as np
import pandas as pd
from PIL import Image,ImageDraw
from reportlab.pdfgen import canvas
from reportlab.lib.utils import ImageReader
import pypdfium2 as pdfium

R=Path(__file__).resolve().parents[2]
B=R/'outputs/additional_xenium4_v2'
O=Path(__import__('os').environ.get('PRJ2_FIG6_OUT',str(R/'output/pdf/Figure6_descriptive_final_20260916')));O.mkdir(parents=True,exist_ok=True)
SPATIAL_LETTER=__import__('os').environ.get('PRJ2_FIG6_SPATIAL_LETTER','d')
SPATIAL_FILENAME=__import__('os').environ.get('PRJ2_FIG6_SPATIAL_FILENAME','Figure6d_descriptive_spatial')
regs=json.loads((B/'local_qc_results/results/REGISTRATION_QC.json').read_text())
meta=json.loads((B/'registration_preview/results_v3/METADATA.json').read_text())
cs=json.loads((B/'bt_review_results/results/CANDIDATES.json').read_text())
examples=[('SPECIMEN_01','REGION_02','Non-O / SFT'),('SPECIMEN_02','REGION_01','Non-O / NAT')]
main_panels=[];supp_panels=[]
summary=[];displays=[];sources=[];cells=[]
for row,(s,tag,group) in enumerate(examples):
    reg=next(x for x in regs if x['sample']==s);m=next(x for x in meta if x.get('sample')==s)
    ca=next(x for x in cs if x['candidate_id']==s+'_'+tag)
    pp=B/'local_qc_results/results'/s/'REGISTERED_CHANNELS_level.npz';sources.append(pp)
    v=np.load(pp);h,w=reg['x_level_shape'];ux=m['full_shape'][1]*.2125/w;uy=m['full_shape'][0]*.2125/h
    # Reuse the previous boundary-review field, without displaying its contour.
    bb=ca['bbox_level'];x0=max(0,bb[0]-int(300/ux));x1=min(w,bb[0]+bb[2]+int(300/ux));y0=max(0,bb[1]-int(300/uy));y1=min(h,bb[1]+bb[3]+int(300/uy))
    extent=(0,(x1-x0)*ux,(y1-y0)*uy,0)
    def norm(k):
        z=v[k][y0:y1,x0:x1].astype(float);hi=max(float(np.percentile(z,99.5)),1)
        displays.append(dict(sample=s,candidate=tag,channel=k,lower=0,upper=hi,x0=x0,x1=x1,y0=y0,y1=y1,umx=ux,umy=uy))
        return np.clip(z/hi,0,1)
    dapi=norm('DAPI');bt=np.stack([norm('CD3e'),norm('CD20'),dapi],axis=-1)
    # CD21 cyan; PanCK orange; DAPI blue. Additive display, clipped identically at 1.
    cd=norm('CD21');ck=norm('PanCK')
    protein=np.clip(np.stack([ck,cd+.55*ck,dapi+cd],axis=-1),0,1)
    panel_w=900;panel_h=round(900*extent[2]/extent[1])
    panels=[Image.fromarray((im*255).astype('uint8')).resize((panel_w,panel_h)) for im in [bt,protein]]
    panels.append(Image.new('RGB',(panel_w,panel_h),'black'))
    extra=[Image.new('RGB',(panel_w,panel_h),'black') for _ in range(2)]
    qpath=B/'annotation_review/refinement_results'/s/'CELL_QC_COORDINATES.tsv.gz'
    tpath=qpath.with_name('CELL_MARKER_SUPPORT_counts1.tsv.gz')
    cpath=qpath.with_name('TARGETED_CELL_COUNTS.tsv.gz')
    ipath=B/'annotation_review/identity_results/results'/s/'CELL_IDENTITY_EVIDENCE_counts1.tsv.gz'
    sources.extend([qpath,tpath,cpath,ipath])
    q=pd.read_csv(qpath,sep='\t').set_index('cell_id');t=pd.read_csv(tpath,sep='\t').set_index('cell_id').loc[q.index]
    ident=pd.read_csv(ipath,sep='\t').set_index('cell_id').loc[q.index]
    counts=pd.read_csv(cpath,sep='\t').set_index('cell_id').loc[q.index]
    selected=(q.x>=x0*ux)&(q.x<x1*ux)&(q.y>=y0*uy)&(q.y<y1*uy)
    tp=(q.previous_lineage=='T cell')&t.T_support
    ep=ident.epithelial_support
    tumor=ident.tumor_related_support&~ident.immune_overlap
    xp=q.x-x0*ux;yp=q.y-y0*uy
    def dots(a,mask,color,size=5):
        draw=ImageDraw.Draw(a);rad=2.5 if size==5 else 3.5
        for x,y in zip(xp[selected&mask],yp[selected&mask]):
            px=x/extent[1]*panel_w;py=y/extent[2]*panel_h
            draw.ellipse((px-rad,py-rad,px+rad,py+rad),fill=color)
    dots(panels[2],ep,'#E69F00');dots(panels[2],tumor,'#D55E00');dots(panels[2],tp,'#377EB8')
    prol=(counts[['MKI67','TOP2A']]>=1).any(axis=1)
    metabolic=(counts[['HK2','PKM','SLC2A1']]>=1).sum(axis=1)>=2
    dots(extra[0],tp,'#777777');dots(extra[0],tp&prol,'#CC79A7',10)
    dots(extra[1],ep,'#777777');dots(extra[1],ep&metabolic,'#E69F00',10)
    main_panels.append((s,group,panels,extent));supp_panels.append((s,group,extra,extent))
    summary.append(dict(sample=s,candidate=tag,group=group,n_T=int((selected&tp).sum()),n_T_MKI67_or_TOP2A=int((selected&tp&prol).sum()),n_epithelial=int((selected&ep).sum()),n_epithelial_fixed3_2of3=int((selected&ep&metabolic).sum()),scope='display_field_not_TLS_interior'))
    z=q.loc[selected,['x','y']].copy();z['sample']=s;z['candidate']=tag
    for key,mask in [('T',tp),('epithelial',ep),('tumor_associated',tumor),('T_MKI67_or_TOP2A',tp&prol),('epithelial_fixed3_2of3',ep&metabolic)]:z[key]=mask.loc[z.index]
    z=z.join(counts.loc[z.index,['MKI67','TOP2A','HK2','PKM','SLC2A1']]);cells.append(z.reset_index())
for rows,name,titles,heading,footer in [
 (main_panels,SPATIAL_FILENAME,['CD3e / CD20 / DAPI','CD21 / PanCK / DAPI','Xenium cell identities'],SPATIAL_LETTER+'   Spatial cellular features in additional specimens',['Protein: CD3e red; CD20 green; CD21 cyan; PanCK orange; DAPI blue.','Xenium: T cells blue; epithelium orange; tumor-associated candidates vermilion.']),
 (supp_panels,'Supplementary_Figure6_transcript_detection',['T cells: MKI67 or TOP2A detected','Epithelium: >=2 fixed3 genes detected'],'Related transcript detection in the same fields',['Gray: corresponding population. Pink/orange: indicated transcript detection.','Fixed3: HK2, PKM, SLC2A1. Descriptive fields, not TLS-interior quantification.'])]:
    c=canvas.Canvas(str(O/(name+'.pdf')),pagesize=(842,650));c.setFont('Helvetica-Bold',16);c.drawString(24,620,heading)
    n=len(titles);slot=790/n
    for row,(s,group,panels,ext) in enumerate(rows):
        top=578-row*255;c.setFont('Helvetica-Bold',10);c.drawString(26,top,s+'   |   '+group)
        for j,(im,title) in enumerate(zip(panels,titles)):
            ratio=min((slot-10)/im.width,205/im.height);ww=im.width*ratio;hh=im.height*ratio
            x=26+j*slot+(slot-10-ww)/2;y=top-228+(205-hh)/2
            c.setFillColorRGB(0,0,0);c.setFont('Helvetica',9);c.drawString(26+j*slot,top-17,title)
            c.drawImage(ImageReader(im),x,y,width=ww,height=hh)
            c.setStrokeColorRGB(1,1,1);c.setLineWidth(2);c.line(x+ww*.06,y+hh*.07,x+ww*.06+100/ext[1]*ww,y+hh*.07)
            c.setFillColorRGB(1,1,1);c.setFont('Helvetica',7);c.drawString(x+ww*.06,y+hh*.07+5,'100 um')
        c.setFillColorRGB(0,0,0)
    c.setFont('Helvetica',9)
    for j,line in enumerate(footer):c.drawString(26,40-j*13,line)
    c.save()
    doc=pdfium.PdfDocument(str(O/(name+'.pdf')));doc[0].render(scale=1.4).to_pil().save(O/(name+'_PDF_QA.png'))
pd.DataFrame(summary).to_csv(O/'FIELD_COUNTS.csv',index=False)
pd.DataFrame(displays).to_csv(O/'DISPLAY_PARAMETERS.csv',index=False)
pd.concat(cells).to_csv(O/'PLOTTED_CELLS.tsv.gz',sep='\t',index=False)
sources.extend([Path(__file__),B/'local_qc_results/results/REGISTRATION_QC.json',B/'registration_preview/results_v3/METADATA.json',B/'bt_review_results/results/CANDIDATES.json'])
pd.DataFrame([dict(path=str(p),sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p in sources]).to_csv(O/'INPUT_MANIFEST.csv',index=False)
print(pd.DataFrame(summary).to_string(index=False))

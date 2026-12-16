from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch,Circle
import pypdfium2 as pdfium
root=Path(__file__).resolve().parents[2];out=root/'output/pdf/TLS_distance_explanation_v1';out.mkdir(parents=True,exist_ok=True)
src=root/'outputs/roi_corrected_reanalysis_20260913/results/R08F/01_local_neighborhood/01_neighborhood_cell_input.tsv.gz'
parts=[]
for c in pd.read_csv(src,sep='\t',usecols=['panel_source','patient_id','seurat_cell_id','core_id','distance_zone','fine_distance_bin','x_um','y_um'],chunksize=100000):
 parts.append(c[(c.patient_id=='PATIENT_11')&(c.core_id=='PATIENT_11_TLS')])
d=pd.concat(parts,ignore_index=True);assert not d.duplicated(['panel_source','seurat_cell_id']).any()
bins=['inside','0-25','25-50','50-100','100-150','150-200','>200'];bn=['Inside TLS','0-25','>25-50','>50-100','>100-150','>150-200','>200']
bc=['#682078','#440154','#414487','#2A788E','#22A884','#7AD151','#FDE725'];bp=dict(zip(bins,bc))
niche={'N1 T/Other':'#e3865c','N2 Epithelial/CAF':'#b75794','N3 Other/CAF':'#72a995','N4 B/T':'#5088ba','Unassigned':'#dddddf'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
p=out/'Supplementary_TLS_distance_ST_and_schematic.pdf';audit=[]
with PdfPages(p) as pdf:
 for panel in ['2K','5K']:
  z=d[d.panel_source==panel].copy();n=pd.read_csv(root/f'output/pdf/Figure4A_review_v1/{panel}_SOURCE_DATA.tsv.gz',sep='\t')
  z=z.merge(n[['cell_id','x_um','y_um','niche_display']],left_on='seurat_cell_id',right_on='cell_id',how='left',validate='one_to_one',suffixes=('','_map'))
  assert z.cell_id.notna().all() and np.allclose(z[['x_um','y_um']],z[['x_um_map','y_um_map']],atol=1e-6)
  assert (z.fine_distance_bin.eq('inside')==z.distance_zone.eq('inside')).all()
  z.to_csv(out/f'{panel}_PLOTTED_SOURCE.tsv.gz',sep='\t',index=False)
  fig,axes=plt.subplots(1,3,figsize=(14,6.2));fig.subplots_adjust(left=.025,right=.99,bottom=.23,top=.8,wspace=.10)
  fig.text(.025,.94,f'TLS membership, proximity and niches | PATIENT_11 | {panel}',fontsize=18)
  fig.text(.025,.88,'Actual ST cell centroids; identical cells, coordinates and scale in all three maps',fontsize=11)
  lo=z[['x_um','y_um']].min().to_numpy();hi=z[['x_um','y_um']].max().to_numpy();pad=max(hi-lo)*.035
  palettes=[{'Inside TLS':'#682078','Outside':'#d9d9d9'},dict(zip(bn,bc)),niche]
  values=[np.where(z.fine_distance_bin.eq('inside'),'Inside TLS','Outside'),z.fine_distance_bin.map(dict(zip(bins,bn))),z.niche_display.fillna('Unassigned')]
  for ax,pa,vals,title in zip(axes,palettes,values,['1  Source TLS membership','2  Outside distance bins (µm)','3  Frozen niche assignments']):
   assert set(vals)<=set(pa)
   ax.scatter(z.x_um,z.y_um,c=[pa[v] for v in vals],s=1.1,linewidths=0,rasterized=True)
   ax.set(xlim=(lo[0]-pad,hi[0]+pad),ylim=(hi[1]+pad,lo[1]-pad),aspect='equal');ax.axis('off');ax.set_title(title,fontsize=11,loc='left')
   x=lo[0];y=hi[1];ax.plot([x,x+500],[y,y],c='black',lw=2);ax.text(x+250,y-pad*.4,'500 µm',ha='center',va='bottom',fontsize=8)
   ax.legend(handles=[Patch(color=c,label=k) for k,c in pa.items()],loc='upper left',bbox_to_anchor=(0,-.02),ncol=2,fontsize=8,frameon=False)
  fig.text(.025,.025,'Inside = source-selected TLS cells. Outside distance = nearest TLS-selected cell centroid in the same core; no polygon boundary is inferred.',fontsize=10)
  pdf.savefig(fig);plt.close(fig);audit.append({'panel':panel,'plotted_cells':len(z),'inside_cells':int(z.fine_distance_bin.eq('inside').sum())})
 fig,ax=plt.subplots(figsize=(11,6));fig.subplots_adjust(left=.04,right=.98,bottom=.25,top=.8);ax.set(xlim=(-80,300),ylim=(-110,95),aspect='equal');ax.axis('off')
 fig.text(.04,.94,'What does "Inside TLS" mean, and where does distance start?',fontsize=16)
 fig.text(.04,.875,'Conceptual sketch - illustrative coordinates, not a patient image',fontsize=11,color='#555555')
 tls=np.array([[-30,-30],[-35,0],[-20,25],[0,35],[15,15],[0,-20],[20,-25],[30,0]])
 ax.scatter(tls[:,0],tls[:,1],c=bc[0],s=85);ax.text(-15,60,'Inside TLS\nSource membership',ha='center',fontsize=11)
 outside=np.array([[48,0],[100,-45],[250,10]])
 for q in outside:
  near=tls[np.argmin(np.linalg.norm(tls-q,axis=1))];dist=np.linalg.norm(q-near);color=bc[1] if dist<=25 else bc[3] if dist<=100 else bc[6]
  ax.scatter(*q,c=color,s=100,edgecolor='black',zorder=4);ax.annotate('',xy=near,xytext=q,arrowprops=dict(arrowstyle='<->',lw=1.3,color='#333333'));ax.text((q[0]+near[0])/2,(q[1]+near[1])/2+12,f'd = {dist:.0f} µm',ha='center',fontsize=10)
 ax.add_patch(Circle(tuple(outside[1]),50,fill=False,ls='--',ec='#777777'));ax.text(105,-108,'Dashed circle: 50 µm neighborhood for niche classification',ha='center',fontsize=10)
 fig.text(.04,.15,'Inside is not a distance bin or a circle drawn around a TLS center. It preserves the original selected-cell membership.',fontsize=10)
 fig.text(.04,.105,'For each outside cell: d = minimum distance to any TLS-selected cell centroid in the same core.',fontsize=10)
 fig.text(.04,.06,'This is not distance to a histological edge. Separate TLS groups contribute jointly to the nearest-cell calculation.',fontsize=10)
 fig.text(.04,.015,'Figure 4c averages patient-level niche proportions within these bins; unassigned focal cells are not in its denominator.',fontsize=10)
 pdf.savefig(fig);plt.close(fig)
doc=pdfium.PdfDocument(str(p))
for i,page in enumerate(doc):page.render(scale=1.2).to_pil().save(out/f'Preview_{i+1}.png')
doc.close();pd.DataFrame(audit).to_csv(out/'AUDIT.tsv',sep='\t',index=False);print(audit)

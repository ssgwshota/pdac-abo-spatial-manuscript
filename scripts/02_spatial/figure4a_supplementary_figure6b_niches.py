from pathlib import Path
import json,hashlib
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
import pypdfium2 as pdfium
root=Path(__file__).resolve().parents[2]
out=root/'output/pdf/Figure4A_publication_v1';out.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
pal=pd.read_csv(root/'outputs/figure2_rebuild/Figure2_individual_major_fine_v2_1/MAJOR_PALETTE.tsv',sep='\t').set_index('label').color.to_dict()
niche={'N1 T/Other':'#e3865c','N2 Epithelial/CAF':'#b75794','N3 Other/CAF':'#72a995','N4 B/T':'#5088ba','Unassigned':'#dddddf'}
files=[]
def save(fig,name):
 p=out/(name+'.pdf');fig.savefig(p);plt.close(fig)
 doc=pdfium.PdfDocument(str(p));doc[0].render(scale=1.5).to_pil().save(out/(name+'.png'));doc.close();files.append(p)
for panel in ['2K','5K']:
 d=pd.read_csv(root/f'output/pdf/Figure4A_review_v1/{panel}_SOURCE_DATA.tsv.gz',sep='\t')
 fig,axes=plt.subplots(1,2,figsize=(11,6.4));fig.subplots_adjust(left=.035,right=.985,bottom=.16,top=.84,wspace=.1)
 fig.text(.035,.955,'a',fontsize=20,weight='bold');fig.text(.07,.958,f'Cell identity and composition niches | {panel}',fontsize=16,va='top')
 fig.text(.07,.905,'PATIENT_11 | TLS-associated core',fontsize=11)
 lo=d[['x_um','y_um']].min().to_numpy();hi=d[['x_um','y_um']].max().to_numpy();pad=max(hi-lo)*.025
 for ax,col,palette,title in zip(axes,['annotation_final_lineage','niche_display'],[pal,niche],['Cell lineages','Composition niches (50 µm)']):
  labels=d[col].fillna('Unassigned');assert set(labels)<=set(palette)
  ax.scatter(d.x_um,d.y_um,s=1.45,c=labels.map(palette),linewidths=0,rasterized=True)
  ax.set(xlim=(lo[0]-pad,hi[0]+pad),ylim=(hi[1]+pad,lo[1]-pad),aspect='equal');ax.axis('off');ax.set_title(title,loc='left',fontsize=12)
  x=lo[0]+pad;y=hi[1]-pad;ax.plot([x,x+500],[y,y],c='black',lw=2);ax.text(x+250,y-pad,'500 µm',ha='center',va='bottom',fontsize=9)
  ax.legend(handles=[Patch(color=c,label=k) for k,c in palette.items() if k in set(labels)],loc='upper left',bbox_to_anchor=(0,-.035),ncol=3,fontsize=8,frameon=False)
 save(fig,f'Figure4a_{panel}')
source=root/'outputs/roi_corrected_reanalysis_20260913/results/R08F/02_niche_classification/03_2K_50um_niche_centroid_raw_composition.tsv'
d=pd.read_csv(source,sep='\t');cols=[c for c in d if c.startswith('frac_')];v=d[cols].to_numpy()*100
assert np.allclose(v.sum(axis=1),100)
fig=plt.figure(figsize=(11,8));fig.text(.06,.95,'Niche definition and composition',fontsize=17,weight='bold')
steps=[('1  Local neighborhood','Radius: 50 µm; focal cell excluded\nAt least 10 neighboring cells'),('2  Composition vector','B, T, Plasma, FDC-like, Endothelial,\nCAF, Epithelial, Other; fractions sum to 1'),('3  Learn and assign','Square-root fractions (Hellinger); k-means\n2K training; nearest-centroid assignment to 2K/5K')]
for i,(a,b) in enumerate(steps):
 x=.06+i*.31;fig.text(x,.865,a,fontsize=11,weight='bold');fig.text(x,.82,b,fontsize=9,va='top',linespacing=1.5)
fig.text(.06,.72,'Training: 12 patients, 30,000 neighborhoods; up to 2,500 per patient. K = 4 selected from 4-8 by mean silhouette.',fontsize=9)
ax=fig.add_axes([.19,.22,.73,.39]);im=ax.imshow(v,cmap='viridis',vmin=0,vmax=55,aspect='auto')
ax.set_xticks(range(8),[c.replace('frac_','').replace('_','-') for c in cols],rotation=30,ha='right')
ax.set_yticks(range(4),list(niche)[:4]);ax.set_title('Mean raw composition across assigned eligible 2K neighborhoods (%)',fontsize=11,pad=14)
for i in range(4):
 for j in range(8):ax.text(j,i,f'{v[i,j]:.1f}',ha='center',va='center',color='white' if v[i,j]<25 else 'black',fontsize=10)
fig.colorbar(im,ax=ax,fraction=.03,pad=.025,label='%')
fig.text(.06,.08,'Niche names describe the leading composition classes, not functional states or TLS maturity.',fontsize=10)
fig.text(.06,.045,'Other is the residual class in this neighborhood classifier; it is not synonymous with unassigned niches.',fontsize=9)
save(fig,'Supplementary_niche_definition')
d.to_csv(out/'NICHE_COMPOSITION_SOURCE.tsv',sep='\t',index=False)
(out/'MANIFEST.json').write_text(json.dumps({str(p.name):hashlib.sha256(p.read_bytes()).hexdigest() for p in files},indent=2))

from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Circle, FancyArrowPatch
import pypdfium2 as pdfium
import json,hashlib,sys
root=Path(__file__).resolve().parents[2];out=root/('output/pdf/Niche_definition_sketch_publication_v2' if '--final' in sys.argv else 'output/pdf/Niche_definition_sketch_v1');out.mkdir(parents=True,exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
fig,axes=plt.subplots(1,4,figsize=(13,5.3));fig.subplots_adjust(left=.035,right=.98,top=.76,bottom=.26,wspace=.32)
fig.text(.035,.94,'How local composition defines a niche',fontsize=19,weight='bold')
fig.text(.035,.875,'Conceptual sketch - synthetic positions and proportions; not patient data',fontsize=11,color='#555555')
for ax in axes:ax.set(xlim=(-1.15,1.15),ylim=(-1.15,1.15),aspect='equal');ax.axis('off')
colors=['#984EA3','#377EB8','#CC79A7','#BA8B42','#332288','#E69F00','#D55E00','#BDBDBD']
names=['B','T','Plasma','FDC-like','Endothelial','CAF','Epithelial','Other']
ax=axes[0];ax.set_title('1  Define a neighborhood',fontsize=11,pad=15)
xy=np.array([[-.45,.4],[.15,.65],[.6,.2],[.45,-.4],[-.35,-.55],[-.65,-.1],[.1,-.35],[-.05,.35],[.65,-.15],[-.1,-.7],[.3,.35],[-.45,.02],[.93,.8],[-1,.65]])
for i,(x,y) in enumerate(xy):ax.add_patch(Circle((x,y),.067,color=colors[i%8] if i<12 else '#dddddd'))
ax.add_patch(Circle((0,0),.8,fill=False,linestyle='--',lw=1.5,color='#444444'))
ax.add_patch(Circle((0,0),.085,fill=False,lw=2,color='black'));ax.plot([-.06,.06],[.06,-.06],c='black',lw=1)
ax.annotate('',xy=(.8,0),xytext=(0,0),arrowprops=dict(arrowstyle='->',lw=1));ax.text(.4,.09,'50 µm',ha='center',fontsize=9)
ax.text(0,-1.08,'Exclude focal cell\nRequire ≥10 neighbors',ha='center',va='top',fontsize=10)
ax=axes[1];ax.set_title('2  Count eight classes',fontsize=11,pad=15)
counts=np.bincount(np.arange(12)%8,minlength=8);left=-.95
for count,c in zip(counts,colors):
 width=1.9*count/12;ax.add_patch(plt.Rectangle((left,-.15),width,.4,color=c));left+=width
ax.text(0,.48,'Neighbor counts / total neighbors',ha='center',fontsize=9)
ax.text(0,-.48,'Fractions sum to 1',ha='center',fontsize=10)
ax.text(0,-1.08,'Square-root fractions\n(Hellinger transformation)',ha='center',va='top',fontsize=10)
ax=axes[2];ax.set_title('3  Learn four niches',fontsize=11,pad=15)
ncols=['#e3865c','#b75794','#72a995','#5088ba'];labels=['N1 T/Other','N2 Epithelial/CAF','N3 Other/CAF','N4 B/T'];rng=np.random.default_rng(71)
for i,(x,y) in enumerate([(-.55,.5),(.5,.5),(-.55,-.45),(.5,-.45)]):
 pts=rng.normal(0,.11,(16,2))+[x,y];ax.scatter(pts[:,0],pts[:,1],c=ncols[i],s=12);ax.scatter([x],[y],marker='X',s=60,c='black');ax.text(x,y-.28,f'N{i+1}',ha='center')
ax.text(0,-1.08,'2K training; k-means\nNearest centroid for 2K / 5K',ha='center',va='top',fontsize=10)
ax=axes[3];ax.set_title('4  Map each assignment',fontsize=11,pad=15)
for x in np.linspace(-.85,.85,15):
 for y in np.linspace(-.85,.85,15):
  if x*x+y*y>.85**2:continue
  i=(0 if x<0 else 1)+(0 if y<0 else 2);ax.add_patch(Circle((x,y),.043,color=ncols[i]))
ax.text(0,-1.08,'Color the focal cell by its niche\nRepeat across eligible cells',ha='center',va='top',fontsize=10)
for x in [.253,.497,.74]:fig.add_artist(FancyArrowPatch((x,.52),(x+.025,.52),transform=fig.transFigure,arrowstyle='-|>',mutation_scale=15,color='#555555'))
fig.legend([plt.Line2D([],[],marker='o',linestyle='',color=c) for c in colors],names,loc='lower center',bbox_to_anchor=(.5,.08),ncol=8,frameon=False,fontsize=9)
fig.text(.035,.055,'Model: 12 patients; 30,000 training neighborhoods; K = 4 selected from 4-8 by mean silhouette.',fontsize=10)
fig.text(.035,.015,'50 µm is the neighborhood radius, not distance from a TLS boundary. Niche colors differ from cell-class colors.',fontsize=10)
p=out/'Supplementary_niche_definition_sketch.pdf';fig.savefig(p);plt.close(fig)
doc=pdfium.PdfDocument(str(p));doc[0].render(scale=1.4).to_pil().save(out/'Sketch_preview.png');doc.close()
(out/'PROVENANCE.json').write_text(json.dumps(dict(synthetic=True,seed=71,pdf_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),note='Synthetic illustration; black X marks illustrative centroids, not a measured embedding. No new classification.'),indent=2))

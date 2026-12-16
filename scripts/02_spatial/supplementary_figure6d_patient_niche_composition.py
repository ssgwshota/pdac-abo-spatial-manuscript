from pathlib import Path
import hashlib,json
import sys
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pypdfium2 as pdfium
root=Path(__file__).resolve().parents[2];half='--half' in sys.argv;narrow='--narrow' in sys.argv or half;out=root/('output/pdf/Figure4B_halfwidth_v3' if half else ('output/pdf/Figure4B_narrow_v2' if narrow else 'output/pdf/Figure4B_review_v1'));out.mkdir(parents=True,exist_ok=True)
source=root/'outputs/roi_corrected_reanalysis_20260913/results/R08F/03_niche_frequency/01_patient_niche_frequency.tsv'
cols=['panel_source','patient_id','radius_um','niche_cluster','total_eligible_cells','niche_cells','niche_fraction']
d=pd.read_csv(source,sep='\t',usecols=cols);d=d[d.radius_um==50].copy()
assert not d.duplicated(['panel_source','patient_id','niche_cluster']).any()
assert np.allclose(d.niche_cells/d.total_eligible_cells,d.niche_fraction)
assert np.allclose(d.groupby(['panel_source','patient_id']).niche_fraction.sum(),1)
d.to_csv(out/'SOURCE_DATA.tsv',sep='\t',index=False)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
colors=['#e3865c','#b75794','#72a995','#5088ba'];labels=['N1 T/Other','N2 Epithelial/CAF','N3 Other/CAF','N4 B/T']
p=out/'Figure4b_patient_niche_composition.pdf';summary=[]
with PdfPages(p) as pdf:
 for panel in ['2K','5K']:
  s=d[d.panel_source==panel];v=s.pivot(index='patient_id',columns='niche_cluster',values='niche_fraction').sort_index()*100
  assert list(v.columns)==[1,2,3,4] and not v.isna().any().any()
  n=s.groupby('patient_id').total_eligible_cells.first().reindex(v.index)
  fig,ax=plt.subplots(figsize=(5.5 if half else (8.5 if narrow else 11),5.8));fig.subplots_adjust(left=.15 if half else .11,right=.98,bottom=.30,top=.78 if half else .8)
  fig.text(.04,.945,'b',fontsize=18,weight='bold');fig.text(.12 if half else .10,.945,f'Patient-level niche composition | {panel}',fontsize=10.5 if half else 15,va='top')
  fig.text(.12 if half else .10,.875,f'{len(v)} patients | 50 µm neighborhoods'+ ('\nEligible-cell denominator' if half else ' | eligible-cell denominator'),fontsize=9 if half else 10)
  bottom=np.zeros(len(v));x=np.arange(len(v))
  for j in range(4):ax.bar(x,v.iloc[:,j],bottom=bottom,width=.72,color=colors[j],label=labels[j]);bottom+=v.iloc[:,j]
  ax.set_ylim(0,110);ax.set_yticks([0,25,50,75,100]);ax.set_ylabel('Assigned niche fraction (%)')
  ax.set_xticks(x,v.index,rotation=60 if half else 45,ha='right',fontsize=8 if half else 10);ax.spines[['top','right']].set_visible(False)
  for i,count in enumerate(n):ax.text(i,102,f'{int(count):,}',ha='center',fontsize=5.5 if half else 7)
  ax.legend(loc='upper center',bbox_to_anchor=(.5,-.32),ncol=2 if narrow else 4,frameon=False,fontsize=9)
  fig.text(.12 if half else .10,.025,'Numbers: eligible cells.\nUnassigned cells excluded from denominator.' if half else 'Numbers: eligible cells. Unassigned cells excluded from denominator.',fontsize=8 if half else 9)
  pdf.savefig(fig);plt.close(fig)
  summary.append(dict(panel=panel,patients=len(v),eligible_cells=int(n.sum())))
doc=pdfium.PdfDocument(str(p))
for i,page in enumerate(doc):page.render(scale=1.4).to_pil().save(out/f'Figure4b_{["2K","5K"][i]}.png')
doc.close()
(out/'AUDIT.json').write_text(json.dumps(dict(summary=summary,source=str(source),source_sha256=hashlib.sha256(source.read_bytes()).hexdigest(),pdf_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),new_tests=False),indent=2))
print(summary)

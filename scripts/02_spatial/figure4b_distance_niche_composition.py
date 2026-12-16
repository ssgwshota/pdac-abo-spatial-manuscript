from pathlib import Path
import pandas as pd,numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pypdfium2 as pdfium
root=Path(__file__).resolve().parents[2];out=root/'output/pdf/Figure4C_distance_review_v1';out.mkdir(parents=True,exist_ok=True)
src=root/'outputs/roi_corrected_reanalysis_20260913/results/R08F/03_niche_frequency'
d=pd.read_csv(src/'02_patient_niche_by_fine_distance.tsv',sep='\t',usecols=['panel_source','patient_id','fine_distance_bin','niche_label','total_cells','cells','fraction_of_bin'])
assert np.allclose(d.cells/d.total_cells,d.fraction_of_bin)
assert np.allclose(d.groupby(['panel_source','patient_id','fine_distance_bin']).fraction_of_bin.sum(),1)
s=d.groupby(['panel_source','fine_distance_bin','niche_label']).fraction_of_bin.agg(mean='mean',n='count').reset_index()
old=pd.read_csv(src/'03_niche_distance_summary.tsv',sep='\t');check=s.merge(old,on=['panel_source','fine_distance_bin','niche_label'],validate='one_to_one');assert len(check)==len(s) and np.allclose(check['mean'],check.mean_fraction_of_bin)
d.to_csv(out/'PATIENT_SOURCE.tsv',sep='\t',index=False);s.to_csv(out/'PLOT_SOURCE.tsv',sep='\t',index=False)
bins=['inside','0-25','25-50','50-100','100-150','150-200','>200'];labels=['N1 T/Other','N2 Epithelial/CAF','N3 Other/CAF','N4 B/T'];colors=['#e3865c','#b75794','#72a995','#5088ba']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42})
p=out/'Figure4c_distance_niche_composition.pdf'
with PdfPages(p) as pdf:
 for panel in ['2K','5K']:
  z=s[s.panel_source==panel];v=z.pivot(index='fine_distance_bin',columns='niche_label',values='mean').reindex(bins)*100
  assert not v.isna().any().any()
  counts=d[d.panel_source==panel].groupby('fine_distance_bin').patient_id.nunique().reindex(bins)
  fig,ax=plt.subplots(figsize=(6.4,6));fig.subplots_adjust(left=.13,right=.97,top=.77,bottom=.34)
  fig.text(.04,.95,'c',fontsize=19,weight='bold');fig.text(.10,.95,f'Niche composition by TLS proximity | {panel}',fontsize=12,va='top')
  fig.text(.10,.87,'Patient-equal mean proportions\nFixed 50 µm neighborhood classification',fontsize=10)
  x=np.array([0,1.5,2.5,3.5,4.5,5.5,6.5]);bottom=np.zeros(7)
  for j in range(4):ax.bar(x,v.iloc[:,j],bottom=bottom,width=.72,color=colors[j],label=labels[j]);bottom+=v.iloc[:,j]
  ax.set_ylim(0,111);ax.set_yticks([0,25,50,75,100]);ax.set_ylabel('Mean assigned niche fraction (%)')
  ax.set_xticks(x,['Inside TLS','0-25','>25-50','>50-100','>100-150','>150-200','>200'],rotation=45,ha='right')
  for xx,n in zip(x,counts):ax.text(xx,102,f'n={n}',ha='center',fontsize=8)
  ax.axvline(.75,color='#999999',ls=':',lw=1);ax.spines[['top','right']].set_visible(False)
  ax.legend(loc='upper center',bbox_to_anchor=(.5,-.29),ncol=2,frameon=False,fontsize=9)
  fig.text(.10,.07,'Outside bins: distance to nearest TLS-selected cell centroid (µm).\nNot distance to a histological boundary; n = evaluable patients.\nCategorical bins; bar spacing does not represent physical distance.',fontsize=8)
  pdf.savefig(fig);plt.close(fig)
doc=pdfium.PdfDocument(str(p))
for i,page in enumerate(doc):page.render(scale=1.5).to_pil().save(out/f'Figure4c_{["2K","5K"][i]}.png')
doc.close();print(s.to_string(index=False))

from pathlib import Path
import importlib.util,hashlib,json
import pandas as pd
import numpy as np
import sys
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pypdfium2 as pdfium
root=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('st',root/'outputs/spatial_feature_redesign_20260913/code/build_st_figures.py');st=importlib.util.module_from_spec(spec);spec.loader.exec_module(st)
final='--final' in sys.argv
out=root/('output/pdf/Figure4E_publication_v2' if final else 'output/pdf/Figure4E_review_v1');out.mkdir(parents=True,exist_ok=True)
if final:
 def enlarged_paint(ax,d,colors,poly=None,umap=False,order=None):
  assert poly is None and not umap
  xy=st.coords(d);order=np.arange(len(d)) if order is None else order
  sizes=np.where(positive_cells,3.0,1.15)
  ax.scatter(xy[order,0],xy[order,1],s=sizes[order],c=np.asarray(colors)[order],linewidths=0,rasterized=True)
 st.paint=enlarged_paint
# Continuous-value palette follows manuscript-wide viridis convention; limits and values unchanged.
st.CMAP=plt.get_cmap('viridis')
p=out/'Figure4e_lineage_restricted_RNA.pdf'
with PdfPages(p) as pdf:
 for page_index,panel in enumerate(['2K','5K']):
  st.current_file=p.name;st.current_page=page_index
  data=pd.read_pickle(st.D/f'{panel}_CORE_CELLS.pkl');d=data[data.patient_id.eq('PATIENT_11')&data.core_has_TLS].copy();lim=st.bounds(d)
  genes=[('MKI67','T'),('SLC2A1','Epithelial'),('TREM2','Macrophage'),('COL1A1' if panel=='2K' else 'CCL19','Stromal')]
  fig,axes=plt.subplots(2,2,figsize=(9,10));fig.subplots_adjust(left=.04,right=.96,bottom=.12,top=.86,hspace=.18,wspace=.15)
  fig.text(.035,.96,'e',fontsize=20,weight='bold');fig.text(.075,.961,f'Lineage-restricted RNA localization | {panel}',fontsize=16,va='top')
  fig.text(.075,.895,'PATIENT_11 | Same TLS-associated core as Fig. 4a,c\nIdentical field and scale across gene maps',fontsize=10)
  for ax,(gene,target) in zip(axes.flat,genes):
   positive_cells=st.mask(d,target)&(d['raw__'+gene].to_numpy()>0)
   st.feature(ax,d,panel,gene,target,lim=lim)
  fig.text(.04,.065,'Gray: non-target cells. Pale blue: target cells with zero detected counts.\nColor: log1p(raw counts), fixed limits for each gene and panel. No smoothing.',fontsize=10)
  fig.text(.04,.025,'Stromal examples: COL1A1 (2K), CCL19 (5K); not matched-gene validation.',fontsize=10)
  pdf.savefig(fig);plt.close(fig)
  cols=['x_um','y_um','annotation_final','annotation_final_lineage']+['raw__'+g for g,t in genes]
  d[cols].to_csv(out/f'{panel}_SOURCE_DATA.tsv.gz',sep='\t',index=True)
  if final:
   previous=pd.read_csv(root/f'output/pdf/Figure4E_review_v1/{panel}_SOURCE_DATA.tsv.gz',sep='\t')
   current=pd.read_csv(out/f'{panel}_SOURCE_DATA.tsv.gz',sep='\t')
   pd.testing.assert_frame_equal(previous,current)
pd.DataFrame(st.map_log).to_csv(out/'DISPLAY_AUDIT.tsv',sep='\t',index=False)
doc=pdfium.PdfDocument(str(p))
for i,page in enumerate(doc):page.render(scale=1.2).to_pil().save(out/f'Figure4e_{["2K","5K"][i]}.png')
doc.close()
(out/'MANIFEST.json').write_text(json.dumps(dict(pdf_sha256=hashlib.sha256(p.read_bytes()).hexdigest(),script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),new_tests=False,positive_marker_area_pt2=3.0 if final else 1.15,background_marker_area_pt2=1.15,source_data_identical_to_review=final),indent=2))
print('Completed Figure4e review',flush=True)

from pathlib import Path
import csv,json,hashlib,shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import pypdfium2 as pdfium
root=Path(__file__).resolve().parents[2]
src=root/'output/pdf/Figure4_radial_niche_ROI_corrected_v1_0/source_data/SOURCE_RADIUS_SENSITIVITY.tsv'
out=root/'output/pdf/Figure4_support_radius_v1';out.mkdir(parents=True,exist_ok=True)
with src.open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
assert len({(r['panel_source'],r['patient_id']) for r in rows})==len(rows)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
fig,axes=plt.subplots(1,2,figsize=(9,6.5));fig.subplots_adjust(left=.12,right=.91,top=.78,bottom=.23,wspace=.60)
fig.text(.06,.94,'Neighborhood-radius sensitivity',fontsize=17,weight='bold')
fig.text(.06,.885,'Same niche assignment at 50 and 100 µm | Patient-level summaries',fontsize=11)
stats={}
for ax,panel,col in zip(axes,['2K','5K'],['#0072B2','#D55E00']):
 rr=sorted([r for r in rows if r['panel_source']==panel],key=lambda r:r['patient_id'])
 vals=np.array([float(r['same_niche_fraction'])*100 for r in rr]);stats[panel]={'patients':len(rr),'median_percent':float(np.median(vals)),'range_percent':[float(vals.min()),float(vals.max())]}
 ax.scatter(vals,range(len(rr)),s=42,color=col,zorder=3)
 ax.set_yticks(range(len(rr)),[r['patient_id'] for r in rr]);ax.invert_yaxis()
 ax.set_xlim(0,100);ax.set_xticks([0,25,50,75,100]);ax.grid(axis='x',color='#eeeeee');ax.set_axisbelow(True)
 for sp in ['top','right']:ax.spines[sp].set_visible(False)
 ax.set_title(f'{panel} | {len(rr)} patients\nMedian {np.median(vals):.1f}%',loc='left',fontsize=12)
 ax.set_xlabel('Same niche assignment (%)')
 for i,r in enumerate(rr):ax.text(1.03,i,f'{int(r["cells"]):,}',transform=ax.get_yaxis_transform(),va='center',fontsize=8)
 ax.text(1.03,1.02,'Cells',transform=ax.transAxes,fontsize=8)
fig.text(.06,.115,'Each point represents one patient; cell counts are the denominators reported in the existing sensitivity output.\nMedians weight patients equally. No new statistical test or model fitting.',fontsize=9)
fig.text(.06,.055,'Assignment stability at these two radii does not establish biological validity.\n2K and 5K are not independent validation cohorts.',fontsize=9)
p=out/'Supplementary_niche_radius_sensitivity.pdf';fig.savefig(p);plt.close(fig)
doc=pdfium.PdfDocument(str(p));doc[0].render(scale=1.5).to_pil().save(out/'radius_preview.png');doc.close()
shutil.copyfile(src,out/'SOURCE_DATA.tsv')
(out/'MANIFEST.json').write_text(json.dumps({'source':str(src),'source_sha256':hashlib.sha256(src.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'pdf_sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'summary':stats,'new_tests':False},indent=2))
print(json.dumps(stats))

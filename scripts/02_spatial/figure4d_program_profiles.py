from pathlib import Path
import csv,hashlib,json,shutil,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import pypdfium2 as pdfium

root=Path(__file__).resolve().parents[2]
src=root/'output/pdf/Figure4F_review_v1'
merged='--merged' in sys.argv
connected='--connect-inside' in sys.argv
final='--final' in sys.argv
assert not final or (merged and connected)
assert not connected or merged
out=root/('output/pdf/Figure4F_line_merged_connected_v2' if connected else 'output/pdf/Figure4F_line_merged_v1' if merged else 'output/pdf/Figure4F_line_A_v1');out.mkdir(parents=True,exist_ok=True)
if final:
 out=root/'output/pdf/Figure4F_publication_v3';out.mkdir(parents=True,exist_ok=True)
with (src/'PLOTTED_SUMMARY.tsv').open() as f: rows=list(csv.DictReader(f,delimiter='\t'))
with (src/'PROGRAM_COVERAGE.tsv').open() as f: coverage={(r['panel_source'],r['program']):r for r in csv.DictReader(f,delimiter='\t')}
names={'B_AntigenPresentation':'B antigen presentation','B_GC_like':'B GC-associated','T_Proliferation':'T proliferation','T_CXCL13_Tfh_like':'T CXCL13/Tfh-like','T_Cytotoxicity':'T cytotoxicity','Plasma_Differentiation':'Plasma differentiation','FDC_Chemokine':'FDC chemokine','Endothelial_Adhesion':'Endothelial adhesion','CAF_myCAF':'CAF myCAF/collagen','Epithelial_Glycolysis':'Epithelial glycolysis','PDACC_metabolic_3gene':'PDAC-classical 3-gene'}
bins=['inside','0-25','25-50','50-100','100-150','150-200','>200']
ticks=['Inside\nTLS','0-25','>25-50','>50-100','>100-150','>150-200','>200']
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'pdf.fonttype':42,'savefig.dpi':300,'axes.spines.top':False,'axes.spines.right':False})
pdfpath=out/('Figure4f_2K_5K_overlaid.pdf' if merged else 'Figure4f_A_mean_line_profiles.pdf')
with PdfPages(pdfpath) as pdf:
 for panel in (['2K + 5K'] if merged else ['2K','5K']):
  fig,axes=plt.subplots(4,3,figsize=(12,11.5))
  fig.subplots_adjust(left=.075,right=.97,bottom=.14,top=.88,hspace=.68,wspace=.28)
  fig.text(.035,.958,'f',fontsize=20,weight='bold')
  fig.text(.075,.958,f'TLS-proximity program profiles | {panel}',fontsize=17,va='center')
  fig.text(.075,.92,'Patient-weighted mean scores | Same vertical scale across programs and panels',fontsize=10)
  for ax,(program,label) in zip(axes.flat,names.items()):
   if merged:
    gene_labels=[]
    for source_panel,color,marker in [('2K','#0072B2','o'),('5K','#D55E00','s')]:
     rr={r['fine_distance_bin']:r for r in rows if r['panel_source']==source_panel and r['program']==program}
     assert set(rr)==set(bins)
     y=np.array([float(rr[b]['mean_score']) if rr[b]['mean_score'] else np.nan for b in bins])
     c=coverage[(source_panel,program)]
     gene_labels.append(f'{source_panel}: {c["available_gene_n"]}/{c["requested_gene_n"]}')
     if connected:
      ax.plot(np.arange(7),y,marker=marker,color=color,lw=1.5,ms=4.5)
     else:
      ax.plot([0],y[:1],marker=marker,ls='none',color=color,ms=5)
      ax.plot(np.arange(1,7),y[1:],marker=marker,color=color,lw=1.5,ms=4.5)
     ypos=-1.32 if source_panel=='2K' else -1.58
     for j,b in enumerate(bins):ax.text(j,ypos,rr[b]['n_patient'] if int(rr[b]['n_patient']) else '-',ha='center',va='center',fontsize=7,color=color)
    ax.set_title(label+'\nGenes | '+'; '.join(gene_labels),loc='left',fontsize=9,pad=7)
    ax.axhline(0,color='#cccccc',lw=.7,zorder=0);ax.axvspan(-.4,.4,color='#f3f3f3',zorder=0)
    ax.set_ylim(-1.75,1.5);ax.set_yticks([-1,0,1]);ax.set_xlim(-.5,6.5)
    ax.set_xticks(range(7),ticks,rotation=40,ha='right',fontsize=7);ax.tick_params(axis='y',labelsize=8)
    ax.text(-.07,.13,'n',transform=ax.transAxes,fontsize=7,ha='right')
    if program=='B_AntigenPresentation':ax.text(.45,.80,'5K: not evaluable',transform=ax.transAxes,fontsize=8,color='#D55E00')
    continue
   rr={r['fine_distance_bin']:r for r in rows if r['panel_source']==panel and r['program']==program}
   assert set(rr)==set(bins)
   y=np.array([float(rr[b]['mean_score']) if rr[b]['mean_score'] else np.nan for b in bins])
   n=[int(rr[b]['n_patient']) for b in bins]
   c=coverage[(panel,program)]
   ax.set_title(f'{label}\n{c["available_gene_n"]}/{c["requested_gene_n"]} genes',loc='left',fontsize=9,pad=7)
   ax.axhline(0,color='#cccccc',lw=.7,zorder=0)
   ax.axvspan(-.4,.4,color='#f3f3f3',zorder=0)
   ax.plot([0],y[:1],'o',color='#424242',ms=5)
   ax.plot(np.arange(1,7),y[1:],'-o',color='#424242',lw=1.5,ms=5)
   ax.set_ylim(-1.5,1.5);ax.set_yticks([-1,0,1]);ax.set_xlim(-.5,6.5)
   ax.set_xticks(range(7),ticks,rotation=40,ha='right',fontsize=7)
   ax.tick_params(axis='y',labelsize=8)
   for j,k in enumerate(n):ax.text(j,-1.33,str(k) if k else '-',ha='center',va='center',fontsize=7,color='#555555')
   ax.text(-.07,.055,'n',transform=ax.transAxes,fontsize=7,color='#555555',ha='right')
   if not any(n):ax.text(.5,.57,'Insufficient gene coverage',ha='center',transform=ax.transAxes,fontsize=8,color='#777777')
  axes.flat[-1].axis('off')
  inside_note='Inside TLS is a distinct category' if connected else 'Inside TLS shown separately'
  note=('Points: patient-weighted means\nn: evaluable patients\nGenes: available/requested\nLines connect ordered categories' if final else 'Points: mean patient score\nNumbers: evaluable patients\n'+inside_note+'\nMissing values are not connected\nLines guide the eye; no fitted curve')
  axes.flat[-1].text(.02,.68 if merged else .8,note,fontsize=10,va='top',linespacing=1.6)
  if merged:
   from matplotlib.lines import Line2D
   axes.flat[-1].legend(handles=[Line2D([],[],color='#0072B2',marker='o',label='2K'),Line2D([],[],color='#D55E00',marker='s',label='5K')],loc='upper left',frameon=False,ncol=2,fontsize=11)
  fig.text(.02,.52,'Mean standardized program score',rotation=90,va='center',fontsize=11)
  fig.text(.5,.075,'Ordered distance categories (µm from nearest selected TLS-cell centroid)',ha='center',fontsize=10)
  foot=('Inside TLS denotes selected-cell membership, not distance zero. Lines are descriptive guides, not fitted gradients.\nEligible patients and gene coverage vary; panel-specific scores are not calibrated between 2K and 5K.' if final else 'Patient sets vary by bin. Scores and gene coverage are panel-specific; these are descriptive, not paired-change estimates.\nInside TLS is selected-cell membership, not distance zero. Outside distance is not measured from a histological boundary.')
  fig.text(.075,.026,foot,fontsize=9)
  pdf.savefig(fig);plt.close(fig)
doc=pdfium.PdfDocument(str(pdfpath))
for i,page in enumerate(doc):page.render(scale=1.2).to_pil().save(out/('Figure4f_merged.png' if merged else f'Figure4f_A_{["2K","5K"][i]}.png'))
doc.close()
shutil.copyfile(src/'PLOTTED_SUMMARY.tsv',out/'PLOTTED_SUMMARY.tsv')
assert (src/'PLOTTED_SUMMARY.tsv').read_bytes()==(out/'PLOTTED_SUMMARY.tsv').read_bytes()
(out/'MANIFEST.json').write_text(json.dumps({'source_summary_sha256':hashlib.sha256((src/'PLOTTED_SUMMARY.tsv').read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),'pdf_sha256':hashlib.sha256(pdfpath.read_bytes()).hexdigest(),'new_tests':False,'values_identical_to_dotplot':True,'connected_inside':connected,'status':'Clean artwork' if final else 'Display alternative A'},indent=2))
print(pdfpath)

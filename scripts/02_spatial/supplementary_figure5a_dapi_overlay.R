source('outputs/figure345_panel_finalization_20260915/clean_F3_S03.R')
library(png)
library(grid)
out<-'output/pdf/Figure345_panel_finalization_20260915/F3-S03_overlay_red_v2'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
srcimg<-'outputs/figure3_rebuild/CD21_triptych_v3_cyan/immature_DAPI_overlay.png'
a<-readPNG(srcimg)
# Original QC encoder: R=B=PhenoCycler DAPI, G=Xenium DAPI.
stopifnot(max(abs(a[,,1]-a[,,3]))<1/255+1e-8)
ph<-a[,,1];xe<-a[,,2]
# Independent red/blue channels; no rescaling, clipping, or geometric refit.
b<-a
b[,,1]<-xe
b[,,2]<-0
b[,,3]<-ph
writePNG(b,file.path(out,'PATIENT_11_Immature_DAPI_blue_overlay.png'))
im<-wrap_elements(full=rasterGrob(b,interpolate=FALSE))
top<-im+plot_annotation(title='PATIENT_11 | Immature TLS',subtitle='PhenoCycler DAPI: blue   |   Xenium DAPI: red',theme=theme(plot.title=element_text(size=12,face='bold'),plot.subtitle=element_text(size=10)))
combined<-wrap_plots(top,f,ncol=1,heights=c(5.5,3.5))+plot_annotation(title='Representative DAPI overlay | PATIENT_11 Immature TLS',subtitle='PhenoCycler: blue | Xenium: red; lower graph: four evaluated fields',theme=theme(plot.title=element_text(size=12,face='bold'),plot.subtitle=element_text(size=10)))
ggsave(file.path(out,'CD21_DAPI_overlay_and_registration_QC.pdf'),combined,width=8.5,height=9,device=pdf,useDingbats=FALSE)
files<-c(srcimg,'outputs/figure3_rebuild/cd21_local_registration_qc.py','outputs/figure345_panel_finalization_20260915/clean_F3_S03_overlay.R')
fwrite(data.table(file=files,md5=unname(tools::md5sum(files))),file.path(out,'PROVENANCE.tsv'),sep='\t')

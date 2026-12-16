library(data.table)
library(ggplot2)
library(patchwork)
out<-'output/pdf/Figure3_panelwise_rebuild_v1_0/PATIENT_12_references_v3'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
rawpath<-'/path/to/local_project/remote_results/20260907_f03_main_figure3_biology_first_v1.0.5/01_tables/PATHOLOGY_SELECTED_ALL_CELL_RAW_COORDINATES.tsv.gz'
raw<-fread(cmd=paste('gzip -cd',shQuote(rawpath)))
ids<-c('2K__0097870__PATIENT_12__Tumor__mature__1','2K__0097870__PATIENT_12__TLS__lymphoid__1',
 '5K__0050580__PATIENT_12__PENDING_CELL_MEMBERSHIP_CROSSCHECK__Lymphoid__1')
titles<-c('2K PATIENT_12\nMature TLS','2K PATIENT_12\nLymph node reference','5K PATIENT_12\nLymph node reference')
r<-raw[pathology_roi_id %in% ids]
d<-r[cell_join_status=='PASS' & raw_coordinate_match==TRUE & !annotation_final_lineage %in% c('Flag','Doublet') &
 nzchar(annotation_final_label) & is.finite(x_centroid_um) & is.finite(y_centroid_um),
 .(roi=pathology_roi_id,panel,slide_id,cell_id=raw_cell_id,x_um=x_centroid_um,y_um=y_centroid_um,label=annotation_final_label)]
stopifnot(setequal(d$roi,ids),!anyDuplicated(d[,.(roi,cell_id)]),!any(grepl('mature',d[panel=='5K']$roi)))
d[,group:=fcase(label=='B_cell','B',label %in% c('T_cell','CD4_T','CD8_T','Treg'),'T',label=='GC_B','GC B',label=='FDC','FDC',label=='Tfh','Tfh',default='Context')]
d[,`:=`(x=x_um-mean(range(x_um)),y=y_um-mean(range(y_um))),by=roi]
pal<-fread('outputs/figure2_rebuild/Figure2_individual_major_fine_v2_1/FINE_PALETTE_REVIEW.tsv')
mp<-c(B='B_cell',T='T_cell','GC B'='GC_B',FDC='FDC',Tfh='Tfh')
co<-setNames(pal$color[match(mp,pal$label)],names(mp));stopifnot(!anyNA(co))
plots<-list();index<-list()
for(i in seq_along(ids)){
 z<-d[roi==ids[i]];s<-max(diff(range(z$x)),diff(range(z$y)))*1.15;bar<-if(s>1500)500 else 100
 for(target in c('All','B','T','GC B','FDC','Tfh')){
 zz<-if(target=='All')z[group!='Context'] else z[group==target]
 set.seed(314);zz<-zz[sample(.N)]
 p<-ggplot(z,aes(x,y))+geom_point(colour='#E5E5E5',size=.32)+
 geom_point(data=zz,aes(color=group),size=if(target=='All').68 else .85,show.legend=TRUE)+
 scale_color_manual(values=co,limits=names(co),drop=FALSE,name=NULL)+scale_y_reverse()+
 coord_fixed(xlim=c(-s/2,s/2),ylim=c(s/2,-s/2),expand=FALSE)+labs(title=titles[i],subtitle=target)+
 theme_void(base_size=10)+theme(plot.title=element_text(size=10,hjust=.5),plot.subtitle=element_text(hjust=.5),
 panel.border=element_rect(fill=NA,color='grey85'),plot.margin=margin(5,5,5,5))+
 guides(color=guide_legend(override.aes=list(size=2.5)))+
 annotate('segment',x=-s*.44,xend=-s*.44+bar,y=s*.46,yend=s*.46,linewidth=.6)+
 annotate('label',x=-s*.44+bar/2,y=s*.40,label=paste(bar,'um'),size=2.5,linewidth=0,fill='white',label.padding=grid::unit(.08,'lines'))
 plots[[length(plots)+1]]<-p
 }
 index[[i]]<-data.table(roi=ids[i],display=titles[i],raw_n=nrow(r[pathology_roi_id==ids[i]]),accepted_n=nrow(z),span_um=s,
  identity_basis='Confirmation 2026-09-14',technical_status=if(i==3)'Descriptive reference; not part of the primary cohort' else 'Descriptive reference; not part of the primary cohort')
}
p<-wrap_plots(plots,ncol=6,guides='collect') & theme(legend.position='bottom')
p<-p+plot_annotation(title='PATIENT_12 | Mature TLS and lymph node references',
 caption='All: five highlighted cell groups over gray context. B excludes GC B; T excludes Tfh.\nPhysical scale is shared within each row, not between rows. Lymph node references are not TLS. No Mature TLS is available in 5K.\n2K and 5K are distinct sections.',
 theme=theme(plot.title=element_text(face='bold',size=16),plot.caption=element_text(size=10,hjust=0)))
ggsave(file.path(out,'Supplementary_PATIENT_12_references.pdf'),p,width=18,height=10,device=pdf,useDingbats=FALSE)
ggsave(file.path(out,'Supplementary_PATIENT_12_references.png'),p,width=18,height=10,dpi=140)
fwrite(d,file.path(out,'SOURCE_CELLS.tsv'),sep='\t');fwrite(rbindlist(index),file.path(out,'REFERENCE_INDEX.tsv'),sep='\t')
fwrite(d[,.N,by=.(roi,group)],file.path(out,'DISPLAY_COUNTS.tsv'),sep='\t')
fwrite(data.table(display=names(co),color=unname(co)),file.path(out,'PALETTE.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,'SESSION_INFO.txt'))

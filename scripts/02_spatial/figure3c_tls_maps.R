library(data.table)
library(ggplot2)
library(patchwork)
out<-'output/pdf/Figure3_panelwise_rebuild_v1_0/Figure3C_six_columns_v2'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
src<-'output/pdf/Figure3_panelwise_rebuild_v1_0/Figure3C_approved_A_v1/REPRESENTATIVE_CELLS.tsv'
main<-fread(src)
rawpath<-'/path/to/local_project/remote_results/20260907_f03_main_figure3_biology_first_v1.0.5/01_tables/PATHOLOGY_SELECTED_ALL_CELL_RAW_COORDINATES.tsv.gz'
raw<-fread(cmd=paste('gzip -cd',shQuote(rawpath)))
refids<-c('2K__0097870__PATIENT_12__Tumor__mature__1','2K__0097870__PATIENT_12__TLS__lymphoid__1')
refraw<-raw[pathology_roi_id %in% refids]
refs<-refraw[cell_join_status=='PASS' & raw_coordinate_match==TRUE &
 !annotation_final_lineage %in% c('Flag','Doublet') & nzchar(annotation_final_label) &
 is.finite(x_centroid_um) & is.finite(y_centroid_um),
 .(roi=pathology_roi_id,panel,slide_id,cell_id=raw_cell_id,x_um=x_centroid_um,y_um=y_centroid_um,
 label=annotation_final_label,patient=patient_key,stage=pathology_tls_maturity)]
stopifnot(setequal(refs$roi,refids),!anyDuplicated(refs[,.(roi,cell_id)]))
pal<-fread('outputs/figure2_rebuild/Figure2_individual_major_fine_v2_1/FINE_PALETTE_REVIEW.tsv')
mp<-c(B='B_cell',T='T_cell','GC B'='GC_B',FDC='FDC',Tfh='Tfh')
co<-setNames(pal$color[match(mp,pal$label)],names(mp));stopifnot(!anyNA(co))
prepare<-function(d){
 d<-copy(d);d[,group:=fcase(label=='B_cell','B',label %in% c('T_cell','CD4_T','CD8_T','Treg'),'T',
 label=='GC_B','GC B',label=='FDC','FDC',label=='Tfh','Tfh',default='Context')]
 d[,`:=`(x=x_um-mean(range(x_um)),y=y_um-mean(range(y_um))),by=roi]
 d
}
main<-prepare(main);refs<-prepare(refs)
spanfun<-function(d)max(diff(range(d$x)),diff(range(d$y)))*1.15
span<-max(main[,.(s=spanfun(.SD)),by=roi]$s)
targets<-c('All','B','T','GC B','FDC','Tfh')
map<-function(z,target,s,title,box=FALSE){
 zz<-if(target=='All')z[group!='Context'] else z[group==target]
 # Stable draw order avoids systematically placing one broad lineage on top.
 set.seed(314);zz<-zz[sample(.N)]
 bar<-if(s>1500)500 else 100
 p<-ggplot(z,aes(x,y))+geom_point(colour='#E5E5E5',size=.32)+
 geom_point(data=zz,aes(color=group),size=if(target=='All').68 else .85,show.legend=TRUE)+
 scale_color_manual(values=co,limits=names(co),drop=FALSE,name=NULL)+scale_y_reverse()+
 coord_fixed(xlim=c(-s/2,s/2),ylim=c(s/2,-s/2),expand=FALSE)+
 labs(title=title,subtitle=target)+theme_void(base_size=10)+
 theme(plot.title=element_text(size=10,hjust=.5),plot.subtitle=element_text(hjust=.5),
 panel.border=element_rect(fill=NA,color='grey85'),plot.margin=margin(5,5,5,5))+
 guides(color=guide_legend(override.aes=list(size=2.5)))+
 annotate('segment',x=-s*.44,xend=-s*.44+bar,y=s*.46,yend=s*.46,linewidth=.6)+
 annotate('label',x=-s*.44+bar/2,y=s*.40,label=paste(bar,'um'),size=2.5,linewidth=0,fill='white',label.padding=grid::unit(.08,'lines'))
 if(box)p<-p+annotate('rect',xmin=-s/4,xmax=s/4,ymin=-s/4,ymax=s/4,fill=NA,colour='grey30',linewidth=.35,linetype=2)
 p
}
save<-function(p,stem,w,h){
 ggsave(file.path(out,paste0(stem,'.pdf')),p,width=w,height=h,device=pdf,useDingbats=FALSE)
 ggsave(file.path(out,paste0(stem,'.png')),p,width=w,height=h,dpi=140)
}
arrange<-function(plots,ncol,title,caption){
 p<-wrap_plots(plots,ncol=ncol,guides='collect') & theme(legend.position='bottom')
 p+plot_annotation(title=title,caption=caption,theme=theme(plot.title=element_text(face='bold',size=16),plot.caption=element_text(size=10,hjust=0)))
}
ids<-unique(main[order(panel,stage),roi]);plots<-list();zoom<-list()
for(rid in ids){
 z<-main[roi==rid];tt<-paste(z$panel[1],tolower(z$stage[1]),sep=' | ')
 for(target in targets)plots[[length(plots)+1]]<-map(z,target,span,tt,box=target=='All')
 zoom[[length(zoom)+1]]<-map(z,'All',span/2,tt)
}
save(arrange(plots,6,'c | Representative TLS regions - PATIENT_11',
 'All: five highlighted cell groups over gray context. Dashed boxes: central 2x viewing windows.\nB excludes GC B; T excludes Tfh. Common physical scale; distinct sections.'),'Figure3c_six_columns',18,12)
save(arrange(zoom,2,'Combined-cell views | Central 2x magnification',
 'Fixed central crops of the same PATIENT_11 regions; no marker-based crop selection.\nFive highlighted groups plus gray context; cells outside the crop are not shown.'),'Figure3c_combined_zoom',10,10)
rp<-list();refindex<-list()
for(i in seq_along(refids)){
 z<-refs[roi==refids[i]];s<-spanfun(z)
 tt<-if(i==1)'2K PATIENT_12\nMature-labeled reference' else '2K PATIENT_12\nLymphoid reference'
 for(target in targets)rp[[length(rp)+1]]<-map(z,target,s,tt)
 refindex[[i]]<-data.table(roi=refids[i],title=tt,raw_cells=nrow(refraw[pathology_roi_id==refids[i]]),accepted_cells=nrow(z),span_um=s,status='Descriptive reference only; excluded from primary cohort')
}
save(arrange(rp,6,'Supplementary | Mature-labeled and lymphoid reference regions',
 'PATIENT_12 references only; not added to the primary TLS cohort. Tissue provenance requires confirmation.\nPhysical scale is identical within each row, but differs between rows; use scale bars. Lymphoid is not counted as TLS.'),'Supplementary_reference_candidates',18,7)
fwrite(main,file.path(out,'MAIN_CELLS.tsv'),sep='\t');fwrite(refs,file.path(out,'REFERENCE_CELLS.tsv'),sep='\t')
fwrite(rbindlist(refindex),file.path(out,'REFERENCE_INDEX.tsv'),sep='\t')
fwrite(rbindlist(list(main[,.(n=.N),by=.(roi,group)],refs[,.(n=.N),by=.(roi,group)])),file.path(out,'DISPLAY_COUNTS.tsv'),sep='\t')
fwrite(data.table(display=names(mp),source_palette_label=unname(mp),color=unname(co)),file.path(out,'PALETTE_CROSSWALK.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,'SESSION_INFO.txt'))

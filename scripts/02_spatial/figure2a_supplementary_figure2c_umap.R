source('/path/to/project/runs/test/20260821_xenium_testrun/scripts/70_fig2_planB_shared_helpers_20260826_v1.R')
base <- '/path/to/project/runs'
out <- file.path(base,'Figure2C_umap_clean_v3');stopifnot(!dir.exists(out));dir.create(out)
for(panel in c('5K','2K')) {
 obj<-readRDS(FINAL_RDS[[panel]])
 dt<-get_umap_dt(obj,panel)
 md<-as.data.table(obj[[]],keep.rownames='merged_cell_id')
 dt[,lineage:=md$annotation_final_lineage[match(merged_cell_id,md$merged_cell_id)]]
 stopifnot(!anyNA(dt$lineage))
 dt<-dt[lineage!='Doublet' & annotation_final!='Doublet']
 dt[,Major:=ifelse(lineage=='Flag','Other',lineage)]
 dt[,Fine:=ifelse(lineage=='Flag','Other',annotation_final)]
 writeLines(SeuratObject::Reductions(obj),file.path(out,paste0(panel,'_reductions.txt')))
 rm(obj,md);gc()
 for(level in c('Major','Fine')) {
  pal<-fread(file.path(base,'Figure2_individual_major_fine_v2_1',if(level=='Major')'MAJOR_PALETTE.tsv' else 'FINE_PALETTE_REVIEW.tsv'))
  colors<-setNames(pal$color,pal$label);stopifnot(all(dt[[level]]%in%names(colors)))
  lev<-names(colors)[names(colors)%in%unique(dt[[level]])]
  s<-sample_by_group(dt,level,if(level=='Major')30000L else 10000L,if(panel=='5K')20260826L else 20260827L)
  set.seed(20260914);s<-s[sample(.N)]
  s[,display:=factor(get(level),levels=lev)]
  stem<-paste0(if(level=='Major')'Fig2c' else 'EDFig2c',if(panel=='5K')'_i_' else '_ii_',panel,'_',level)
  p<-ggplot(s,aes(UMAP_1,UMAP_2,color=display))+ggrastr::geom_point_rast(size=.48,alpha=1,stroke=0,raster.dpi=600,show.legend=TRUE)+coord_fixed()+scale_color_manual(values=colors,limits=lev,drop=FALSE)+theme_void(base_size=12)+labs(title=paste0(if(level=='Major')'Fig. 2c' else 'Extended Data Fig. 2c',if(panel=='5K')'-i' else '-ii',' | ',panel),color=NULL)+guides(color=guide_legend(ncol=if(level=='Fine')2 else 1,override.aes=list(size=3,alpha=1)))+theme(plot.title=element_text(face='bold',size=16),plot.subtitle=element_text(size=11),plot.caption=element_text(size=9),legend.text=element_text(size=if(level=='Fine')9 else 12),legend.key.height=grid::unit(.23,'in'),plot.margin=margin(15,15,15,15))
  ggsave(file.path(out,paste0(stem,'.pdf')),p,device=cairo_pdf,width=if(level=='Fine')13 else 10,height=8,bg='white')
  ggsave(file.path(out,paste0(stem,'.png')),p,width=if(level=='Fine')13 else 10,height=8,dpi=180,bg='white')
  fwrite(s[,.(merged_cell_id,UMAP_1,UMAP_2,display)],file.path(out,paste0(stem,'_source.tsv.gz')),sep='\t')
  fwrite(merge(dt[,.N,by=level],s[,.N,by=level],by=level,suffixes=c('_available','_plotted')),file.path(out,paste0(stem,'_counts.tsv')),sep='\t')
 }
 rm(dt,s);gc()
}
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
writeLines('COMPLETE',file.path(out,'COMPLETE.txt'))

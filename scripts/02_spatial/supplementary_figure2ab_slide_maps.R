source('/path/to/project/runs/test/20260821_xenium_testrun/scripts/70_fig2_planB_shared_helpers_20260826_v1.R')
geom_spatial_points<-function(mapping,size=.12,alpha=1,show.legend=TRUE){
 if(HAS_GGRASTR)ggrastr::geom_point_rast(mapping=mapping,size=size,alpha=alpha,stroke=0,raster.dpi=600,show.legend=show.legend) else geom_point(mapping=mapping,size=size,alpha=alpha,stroke=0,show.legend=show.legend)
}
out<-'/path/to/project/runs/Figure2_individual_major_fine_v2_1'
stopifnot(!dir.exists(out));dir.create(out)
major<-c(Epithelial='#D55E00',Stromal='#E69F00',Myeloid='#228833',T='#377EB8',B='#984EA3',Endothelial='#332288',Neural='#8C6D31',Other='#BDBDBD')
fine<-c(PDAC_classical='#D55E00',PDAC_basal='#A32624',Ductal_tumor='#EF6548',Intestinal_like_tumor='#7F1838',Ductal_normal='#F3A397',Ductal_metaplastic='#C85D78',Acinar='#F6BD9B',Endocrine='#AE5670',T_cell='#377EB8',CD4_T='#225EA8',CD8_T='#53A8D3',Treg='#6258A6',Tfh='#168C92',NK='#56B4E9',B_cell='#984EA3',GC_B='#682078',Plasma='#CC79A7',Macrophage='#228833',Resident_macrophage='#165A35',Monocyte='#68A84F',cDC1='#247B79',cDC2='#44AA99',LAMP3_DC='#7BAF86',pDC='#44775B',Neutrophil='#999933',Basophil='#687A28',Eosinophil='#B8B66A',Mast='#8C564B',Fibroblast='#E69F00',myCAF='#AB6D13',iCAF='#E4B65B',apCAF='#945125',Pericyte='#705136',Smooth_muscle='#C6804C',FDC='#BA8B42',FRC_CCL19='#EDD08B',Endothelial='#332288',HEV='#6354B3',Lymphatic_EC='#AA88CC',Sinusoidal_EC_like='#796294',Schwann='#8C6D31',Neural_other='#C3A266',Other='#BDBDBD')
fwrite(data.table(level='major',label=names(major),color=unname(major)),file.path(out,'MAJOR_PALETTE.tsv'),sep='\t')
fwrite(data.table(level='fine',label=names(fine),color=unname(fine)),file.path(out,'FINE_PALETTE_REVIEW.tsv'),sep='\t')
maps<-list();checks<-list()
for(panel in c('5K','2K')){
 loaded<-load_panel_metadata(panel);md<-loaded$metadata
 fwrite(md[annotation_final_lineage=='Doublet' | annotation_final=='Doublet',.N,by=.(slide_key,annotation_final,annotation_final_lineage)],file.path(out,paste0(panel,'_EXCLUDED_DOUBLET.tsv')),sep='\t')
 md<-md[annotation_final_lineage!='Doublet' & annotation_final!='Doublet']
 md[,major_display:=ifelse(annotation_final_lineage=='Flag','Other',annotation_final_lineage)]
 md[,fine_display:=ifelse(annotation_final_lineage=='Flag','Other',annotation_final)]
 fwrite(md[,.N,by=.(annotation_final,annotation_final_lineage,major_display,fine_display)],file.path(out,paste0(panel,'_LABEL_CROSSWALK.tsv')),sep='\t')
 stopifnot(!anyNA(md$major_display),!anyNA(md$fine_display),all(md$major_display%in%names(major)),all(md$fine_display%in%names(fine)))
 slides<-RAW_SOURCES[panel_source==panel,slide_key]
 for(i in seq_along(slides)){
  sl<-slides[i];sr<-RAW_SOURCES[panel_source==panel & slide_key==sl];stopifnot(nrow(sr)==1)
  cf<-find_cells_file(sr$raw_dir[[1]]);xy<-read_raw_coordinates(cf);m<-md[slide_key==sl]
  stopifnot(!anyDuplicated(m$raw_cell_id),!anyDuplicated(xy$raw_cell_id))
  z<-merge(m,xy,by='raw_cell_id',all.x=TRUE,sort=FALSE)
  stopifnot(nrow(z)==nrow(m),all(is.finite(z$spatial_x)),all(is.finite(z$spatial_y)))
  checks[[length(checks)+1]]<-data.table(panel,slide=sl,n_metadata=nrow(m),n_joined=nrow(z),n_other=sum(z$major_display=='Other'),coordinates=cf)
  for(level in c('Major','Fine')){
   cl<-if(level=='Major')major else fine;col<-if(level=='Major')'major_display' else 'fine_display'
   lev<-names(cl)[names(cl)%in%unique(md[[col]])]
   z[,display:=factor(get(col),levels=lev)]
   ref<-paste0(if(level=='Major')'Fig. 2' else 'Extended Data Fig. 2',if(panel=='5K')'a-' else 'b-',c('i','ii')[i])
   stem<-paste0(if(level=='Major')'Fig2' else 'EDFig2',if(panel=='5K')'a_' else 'b_',c('i','ii')[i],'_',panel,'_Slide00',sl,'_',level)
   p<-ggplot(z,aes(spatial_x,spatial_y,color=display))+geom_spatial_points(mapping=aes(spatial_x,spatial_y,color=display),size=.12,alpha=1,show.legend=TRUE)+scale_color_manual(values=cl,limits=lev,drop=FALSE)+scale_y_reverse()+coord_fixed()+theme_void(base_size=11)+labs(title=paste0(ref,' | ',panel,' | Slide 00',sl),subtitle=paste0(level,' classification; Doublets excluded'),caption='Legend shows panel-wide classes, including classes absent from this slide.',color=if(level=='Major')'Major classification' else 'Fine annotation')+guides(color=guide_legend(ncol=if(level=='Fine')2 else 1,override.aes=list(size=2.5,alpha=1)))+theme(plot.title=element_text(size=14,face='bold'),plot.subtitle=element_text(size=10),plot.caption=element_text(size=8),legend.text=element_text(size=if(level=='Fine')8 else 11),legend.key.height=grid::unit(if(level=='Fine').22 else .32,'in'),plot.margin=margin(12,12,12,12))
   ggsave(file.path(out,paste0(stem,'.png')),p,width=if(level=='Fine')10 else 7,height=8,dpi=300,bg='white',limitsize=FALSE)
   ggsave(file.path(out,paste0(stem,'.pdf')),p,device=cairo_pdf,width=if(level=='Fine')10 else 7,height=8,bg='white',limitsize=FALSE)
   fwrite(z[,.N,by=.(annotation_final,annotation_final_lineage,display)],file.path(out,paste0(stem,'_COUNTS.tsv')),sep='\t')
   maps[[length(maps)+1]]<-data.table(figure=ref,panel,slide=sl,level,file=paste0(stem,'.png'))
  }
 }
 rm(loaded,md,z,xy,m);gc()
}
fwrite(rbindlist(maps),file.path(out,'FIGURE_NUMBER_MAP.tsv'),sep='\t')
fwrite(rbindlist(checks),file.path(out,'COORDINATE_QC.tsv'),sep='\t')
writeLines(c('Doublet exclusion for these figures only. Original data unchanged. Flag/Unresolved shown as Other.','All retained cells matched to raw coordinates. Exclusion counts saved by slide.','All legend keys forced visible, including classes absent on a slide.','Existing downstream statistics not changed.','Existing 5K/2K slides only; new 2K four patients not included.','Main Fig2c onward and Extended Data Fig2c unchanged. Roman suffixes identify slide subpanels.','Major epithelium includes benign cells; T includes NK; B includes plasma. No causal or ABO difference claim.'),file.path(out,'README.txt'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
writeLines('COMPLETE',file.path(out,'COMPLETE.txt'))

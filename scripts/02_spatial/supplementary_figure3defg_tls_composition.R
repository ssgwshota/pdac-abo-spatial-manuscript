library(data.table)
library(ggplot2)
library(patchwork)
root<-'output/pdf/Figure3_panelwise_rebuild_v1_0'
out<-file.path(root,'Figure3C_publication_v1');dir.create(out,recursive=TRUE,showWarnings=FALSE)
pal<-fread('outputs/figure2_rebuild/Figure2_individual_major_fine_v2_1/FINE_PALETTE_REVIEW.tsv')
colors<-setNames(pal$color,pal$label)
co<-setNames(unname(colors[c('B_cell','T_cell','GC_B','FDC','Tfh')]),c('B','T','GC B','FDC','Tfh'))
main<-fread(file.path(root,'Figure3C_six_columns_v2/MAIN_CELLS.tsv'))
refs<-fread(file.path(root,'PATIENT_12_references_v3/SOURCE_CELLS.tsv'))
ri<-fread(file.path(root,'PATIENT_12_references_v3/REFERENCE_INDEX.tsv'))
counts<-fread(file.path(root,'Figure3C_approved_A_v1/TLS_REGION_COMPOSITION.tsv'))
idx<-fread(file.path(root,'Figure3C_approved_A_v1/ROI_INDEX.tsv'))
stopifnot(!anyNA(co),!anyDuplicated(main[,.(roi,cell_id)]),!anyDuplicated(refs[,.(roi,cell_id)]),
 all(counts$label %in% names(colors)),all(abs(counts[,sum(percent),by=roi]$V1-100)<1e-8),
 all(counts[,.(n=sum(count),expected=unique(n_accepted)),by=roi][,n==expected]))
save<-function(p,stem,w,h){
 ggsave(file.path(out,paste0(stem,'.pdf')),p,width=w,height=h,device=pdf,useDingbats=FALSE)
 ggsave(file.path(out,paste0(stem,'.png')),p,width=w,height=h,dpi=140)
}
spanfun<-function(z)max(diff(range(z$x)),diff(range(z$y)))*1.15
mainspan<-max(main[,.(s=spanfun(.SD)),by=roi]$s)
spatial<-function(d,ids,titles,common=FALSE){
 ps<-list()
 for(i in seq_along(ids)){
 z<-d[roi==ids[i]];s<-if(common)mainspan else spanfun(z);bar<-if(s>1500)500 else 100
 for(target in c('All','B','T','GC B','FDC','Tfh')){
 zz<-if(target=='All')z[group!='Context'] else z[group==target]
 set.seed(314);zz<-zz[sample(.N)]
 ps[[length(ps)+1]]<-ggplot(z,aes(x,y))+geom_point(colour='#E5E5E5',size=.32)+
 geom_point(data=zz,aes(color=group),size=if(target=='All').68 else .85,show.legend=TRUE)+
 scale_color_manual(values=co,limits=names(co),drop=FALSE,name=NULL)+scale_y_reverse()+
 coord_fixed(xlim=c(-s/2,s/2),ylim=c(s/2,-s/2),expand=FALSE)+
 labs(title=titles[i],subtitle=target)+theme_void(base_size=10)+
 theme(plot.title=element_text(size=10,hjust=.5),plot.subtitle=element_text(hjust=.5),
 panel.border=element_rect(fill=NA,color='grey85'),plot.margin=margin(5,5,5,5))+
 guides(color=guide_legend(override.aes=list(size=2.5)))+
 annotate('segment',x=-s*.44,xend=-s*.44+bar,y=s*.46,yend=s*.46,linewidth=.6)+
 annotate('label',x=-s*.44+bar/2,y=s*.40,label=paste(bar,'um'),size=2.5,linewidth=0,fill='white',label.padding=grid::unit(.08,'lines'))
 }}
 wrap_plots(ps,ncol=6,guides='collect') & theme(legend.position='bottom')
}
mi<-unique(main[order(panel,stage),.(roi,panel,stage)])
p<-spatial(main,mi$roi,paste(mi$panel,tolower(mi$stage),sep=' | '),TRUE)+
 plot_annotation(title='c',subtitle='Representative TLS regions | PATIENT_11',theme=theme(plot.title=element_text(face='bold',size=16)))
save(p,'Figure3c',18,12)
p<-spatial(refs,ri$roi,gsub('\n','\n',ri$display,fixed=TRUE))+
 plot_annotation(title='Mature TLS and lymph node references | PATIENT_12',theme=theme(plot.title=element_text(face='bold',size=16)))
save(p,'Supplementary_PATIENT_12_references',18,10)
lev<-pal$label[pal$label %in% counts$label];counts[,label:=factor(label,levels=lev)]
for(assay in c('2K','5K'))for(metric in c('count','percent')){
 z<-copy(counts[panel==assay]);z[,bar:=factor(roi,levels=idx[panel==assay]$roi)]
 p<-ggplot(z,aes(bar,.data[[metric]],fill=label))+geom_col(width=.8,show.legend=TRUE)+
 scale_fill_manual(values=colors,limits=lev,drop=FALSE,name=NULL)+scale_x_discrete(labels=setNames(idx$bar_label,idx$roi))+
 scale_y_continuous(expand=expansion(mult=c(0,.04)),labels=if(metric=='count')scales::label_comma() else scales::label_number(suffix='%'))+
 labs(title=paste0(assay,' | TLS-region cellular composition'),subtitle=paste0(nrow(idx[panel==assay]),' regions; ',uniqueN(idx[panel==assay]$patient),' patients'),
 x=NULL,y=if(metric=='count')'Observed cell count' else 'Percentage of accepted cells')+
 guides(fill=guide_legend(ncol=7,byrow=TRUE))+theme_classic(base_size=11)+
 theme(axis.text.x=element_text(angle=55,hjust=1,size=9),legend.position='bottom',legend.text=element_text(size=9),
 legend.key.size=grid::unit(.32,'cm'),plot.title=element_text(face='bold'),plot.margin=margin(12,12,12,12))
 save(p,paste0('TLS_composition_',assay,'_',metric),14,8)
}
fwrite(main,file.path(out,'MAIN_CELLS.tsv'),sep='\t');fwrite(refs,file.path(out,'REFERENCE_CELLS.tsv'),sep='\t')
fwrite(ri,file.path(out,'REFERENCE_INDEX.tsv'),sep='\t');fwrite(idx,file.path(out,'ROI_INDEX.tsv'),sep='\t')
fwrite(counts,file.path(out,'TLS_REGION_COMPOSITION.tsv'),sep='\t');fwrite(pal,file.path(out,'UMAP_PALETTE.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,'SESSION_INFO.txt'))

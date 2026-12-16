library(data.table)
library(ggplot2)
out <- 'outputs/figure2_rebuild/Figure2D_box_v6'
dir.create(out,showWarnings=FALSE)
d <- fread('outputs/figure2_rebuild/Figure2D_clean_v3/source/step04_major_lineage_composition.tsv')
st <- fread('/path/to/local_project/remote_results/20260904_f02_formal_release_v1.0.0/01_source_tables/step04_major_lineage_paired_stats.tsv')
stopifnot(!anyDuplicated(d[,.(panel_source,patient_id,core_category,annotation_final_lineage)]),all(is.finite(d$fraction)))
qc <- d[,.(n_rows=.N,n_patients=uniqueN(patient_id),n_categories=uniqueN(core_category)),by=.(panel_source,annotation_final_lineage)]
stopifnot(all(qc$n_rows==2*qc$n_patients),all(qc$n_categories==2))
chk<-d[,.(total=sum(fraction)),by=.(panel_source,patient_id,core_category)]
stopifnot(all(abs(chk$total-1)<1e-8))
fwrite(qc,file.path(out,'PAIR_QC.tsv'),sep='\t')
for(i in seq_len(nrow(st))) {
 x<-d[panel_source==st$panel_source[i] & annotation_final_lineage==st$annotation_final_lineage[i]]
 w<-dcast(x,patient_id~core_category,value.var='fraction')
 stopifnot(nrow(w)==st$n_pairs[i],abs(median(w[['TLS-associated']]-w[['Tumor']])-st$median_paired_difference[i])<1e-8)
}
cols<-c(T='#377EB8',B='#984EA3',Endothelial='#332288',Epithelial='#D55E00')
d<-d[annotation_final_lineage%in%names(cols)]
st<-st[annotation_final_lineage%in%names(cols)]
for(v in c('d','st')) {
 x<-get(v);x[,annotation_final_lineage:=factor(annotation_final_lineage,levels=names(cols))];x[,panel_source:=factor(panel_source,levels=c('5K','2K'))];assign(v,x)
}
d[,core_category:=factor(core_category,levels=c('Tumor','TLS-associated'))]
st[,label:=sprintf('n = %d\nMedian difference: %+.2f pp\nq = %.3g',n_pairs,100*median_paired_difference,p_adj_BH)]
p<-ggplot(d,aes(core_category,100*fraction,group=patient_id))+geom_line(color='grey75',linewidth=.25,alpha=.55)+geom_boxplot(aes(group=core_category,fill=annotation_final_lineage),width=.38,alpha=.22,outlier.shape=NA,linewidth=.8,color='grey20')+scale_fill_manual(values=cols,guide='none')+geom_point(aes(color=annotation_final_lineage),size=1.1,alpha=.45)+facet_grid(panel_source~annotation_final_lineage)+scale_color_manual(values=cols,guide='none')+geom_text(data=st,aes(x=1.5,y=76,label=label),inherit.aes=FALSE,size=3.2,vjust=1)+scale_y_continuous(limits=c(0,78),breaks=c(0,20,40,60),expand=expansion(mult=c(.02,.02)))+scale_x_discrete(labels=c('Tumor','TLS-associated'))+labs(title='Fig. 2d',x=NULL,y='Fraction of biological annotated cells (%)')+theme_classic(base_size=11)+theme(strip.background=element_rect(fill='grey95',color='grey50'),strip.text=element_text(face='bold'),panel.spacing=grid::unit(.8,'lines'),axis.text.x=element_text(angle=25,hjust=1),plot.title=element_text(face='bold'),plot.margin=margin(10,10,10,10))
ggsave(file.path(out,'Figure2d_paired_composition.pdf'),p,device=pdf,width=10.5,height=7,useDingbats=FALSE)
ggsave(file.path(out,'Figure2d_paired_composition.png'),p,width=10.5,height=7,dpi=180)
fwrite(st,file.path(out,'DISPLAYED_STATS.tsv'),sep='\t')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))

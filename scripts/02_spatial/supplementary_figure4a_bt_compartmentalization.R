suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
out<-'output/pdf/Figure345_panel_finalization_20260915/F3-S01';dir.create(out,recursive=TRUE,showWarnings=FALSE)
src<-'output/pdf/Figure3_spatial_corrected_v1_0'
d<-fread(file.path(src,'PATIENT_SPATIAL_METRICS.tsv'))[endpoint=='BT_zoning'&radius_um==30]
t<-fread(file.path(src,'PATIENT_STAGE_TESTS.tsv'))[endpoint=='BT_zoning'&radius_um==30]
w<-dcast(d,panel+patient~stage,value.var='median_roi_log2_enrichment');w<-w[is.finite(EARLY)&is.finite(IMMATURE)]
p<-merge(d,w[,.(panel,patient)],by=c('panel','patient'));p<-p[stage%in%c('EARLY','IMMATURE')]
stopifnot(nrow(w[panel=='2K'])==4,nrow(w[panel=='5K'])==5)
p[,stage:=factor(stage,c('EARLY','IMMATURE'),c('Early','Immature'))]
plots<-list()
for(pa in c('2K','5K')){
 a<-p[panel==pa];tt<-t[panel==pa]
 plots[[pa]]<-ggplot(a,aes(stage,median_roi_log2_enrichment))+geom_hline(yintercept=0,linewidth=.3,color='grey75')+geom_line(aes(group=patient),color='grey70',linewidth=.4)+geom_point(color='#555555',size=2.5)+geom_boxplot(width=.32,outlier.shape=NA,fill=NA,linewidth=.65)+scale_y_continuous(limits=c(-.03,.5),breaks=seq(0,.5,.1))+labs(title=pa,subtitle=sprintf('Paired patients, n = %d\nP = %.3f; q = %.3f',tt$n_paired,tt$exact_signflip_p,tt$BH_FDR),x=NULL,y=if(pa=='2K')'B/T compartmentalization\nlog2(observed / expected), corrected' else NULL)+theme_classic(base_size=10)+theme(plot.title=element_text(size=12,face='bold'),plot.subtitle=element_text(size=9),plot.margin=margin(7,12,7,7))
}
fig<-wrap_plots(plots,ncol=2)
ggsave(file.path(out,'B_T_compartmentalization_30um.pdf'),fig,width=7.2,height=4.1,device=pdf,useDingbats=FALSE)
ggsave(file.path(out,'B_T_compartmentalization_30um.png'),fig,width=7.2,height=4.1,dpi=170)
fwrite(p,file.path(out,'SOURCE_DATA.tsv'),sep='\t');fwrite(t,file.path(out,'STATISTICS.tsv'),sep='\t')
files<-c(file.path(src,'PATIENT_SPATIAL_METRICS.tsv'),file.path(src,'PATIENT_STAGE_TESTS.tsv'),'outputs/figure345_panel_finalization_20260915/clean_F3_S01.R')
fwrite(data.table(file=files,md5=unname(tools::md5sum(files))),file.path(out,'PROVENANCE.tsv'),sep='\t')

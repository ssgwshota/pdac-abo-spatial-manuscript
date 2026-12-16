suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
src<-'outputs/figure345_final_decision_20260915/results'
out<-'output/pdf/Figure345_panel_finalization_20260915/F4-S01';dir.create(out,recursive=TRUE,showWarnings=FALSE)
d<-fread(file.path(src,'CAF_FRACTION_PAIRS.tsv'))
s<-fread(file.path(src,'CAF_FRACTION_SUMMARY.tsv'))
stopifnot(!anyDuplicated(d[,.(panel,patient_id)]),all(d$inside>=0 & d$inside<=1),all(d$distal>=0 & d$distal<=1))
for(pa in c('2K','5K'))stopifnot(nrow(d[panel==pa])==s[panel==pa]$n,abs(mean(d[panel==pa]$inside)-s[panel==pa]$mean_inside)<1e-10,abs(mean(d[panel==pa]$distal)-s[panel==pa]$mean_distal)<1e-10)
l<-melt(d,id.vars=c('panel','patient_id'),measure.vars=c('inside','distal'),variable.name='zone',value.name='fraction')
l[,zone:=factor(zone,c('inside','distal'),c('Inside TLS','Distal (>200 µm)'))]
upper<-max(40,ceiling(max(l$fraction)*100/10)*10)
plots<-lapply(c('2K','5K'),function(pa)ggplot(l[panel==pa],aes(zone,100*fraction))+
 geom_line(aes(group=patient_id),color='grey75',linewidth=.4)+geom_point(color='#777777',size=2,alpha=.75)+
 geom_boxplot(width=.35,fill=NA,linewidth=.7,outlier.shape=NA,color='#222222')+
 scale_y_continuous(limits=c(0,upper),expand=expansion(mult=c(0,.04)))+
 labs(title=pa,subtitle=paste0('Paired patients, n = ',s[panel==pa]$n),x=NULL,y=if(pa=='2K')'CAF fraction among retained cells (%)' else NULL)+
 theme_classic(base_size=10)+theme(plot.title=element_text(face='bold',size=12),plot.margin=margin(8,12,8,8)))
fig<-wrap_plots(plots,ncol=2)
ggsave(file.path(out,'CAF_fraction_inside_vs_distal.pdf'),fig,width=7.2,height=4.1,device=pdf,useDingbats=FALSE)
fwrite(l,file.path(out,'SOURCE_DATA.tsv'),sep='\t');fwrite(s,file.path(out,'SUMMARY.tsv'),sep='\t')
files<-c(file.path(src,c('CAF_FRACTION_PAIRS.tsv','CAF_FRACTION_SUMMARY.tsv','CAF_ALL_CELL_FRACTIONS.tsv')),'outputs/figure345_final_decision_20260915/close_analysis.R','outputs/figure345_panel_finalization_20260915/clean_F4_S01.R')
fwrite(data.table(file=files,md5=unname(tools::md5sum(files))),file.path(out,'PROVENANCE.tsv'),sep='\t')

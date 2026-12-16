suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
src <- 'output/pdf/Figure345_additions_20260915/Figure3/CD21_exact_field_registration_QC.tsv'
out <- 'output/pdf/Figure345_panel_finalization_20260915/F3-S03'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d<-fread(src)
stopifnot(nrow(d)==4,all(d$median_um<=d$p95_um),!anyDuplicated(d$roi))
d[,label:=paste(patient,c(early='Early TLS',immature='Immature TLS',mature='Mature TLS (reference)',lymphoid='Lymph node (reference)')[stage],sep=' | ')]
ord<-d[match(c('early','immature','mature','lymphoid'),stage),label]
d[,label:=factor(label,levels=rev(ord))]
l<-melt(d,id.vars=c('label','patient','stage'),measure.vars=c('median_um','p95_um'),variable.name='summary',value.name='residual')
l[,summary:=factor(summary,c('median_um','p95_um'),c('Median','95th percentile'))]
p<-ggplot(l,aes(residual,label))+geom_point(aes(shape=summary),size=3,color='#333333')+
 scale_shape_manual(NULL,values=c(16,5))+scale_x_continuous(limits=c(0,1.4),breaks=c(0,.5,1,1.4))+
 labs(x='Matched-feature residual (µm)',y=NULL)+theme_classic(base_size=10)+theme(legend.position='bottom',axis.text.y=element_text(color='black'),plot.margin=margin(8,8,8,8))
t<-ggplot(d,aes(y=label))+geom_text(aes(x=1,label=sprintf('%.3f',correlation)),size=3.4)+geom_text(aes(x=2,label=matched_features),size=3.4)+
 scale_x_continuous(position='top',breaks=c(1,2),labels=c('DAPI\ncorrelation','Matched\nfeatures'),limits=c(.45,2.55))+
 theme_void(base_size=10)+theme(axis.text.x=element_text(color='black',size=9),plot.margin=margin(8,8,8,0))
f<-(p+t+plot_layout(widths=c(3.4,1.8),guides='collect'))&theme(legend.position='bottom')
ggsave(file.path(out,'CD21_exact_field_registration_QC.pdf'),f,width=8.5,height=3.5,device=pdf,useDingbats=FALSE)
fwrite(d,file.path(out,'SOURCE_DATA.tsv'),sep='\t')
files<-c(src,'outputs/figure3_rebuild/cd21_local_registration_qc.py','outputs/figure345_panel_finalization_20260915/clean_F3_S03.R')
fwrite(data.table(file=files,md5=unname(tools::md5sum(files))),file.path(out,'PROVENANCE.tsv'),sep='\t')

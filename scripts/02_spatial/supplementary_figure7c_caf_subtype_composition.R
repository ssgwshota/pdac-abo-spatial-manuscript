suppressPackageStartupMessages({library(data.table);library(ggplot2)})
src<-'output/pdf/Figure345_additions_20260915/Figure4/CAF_subtype_composition_source.tsv'
out<-'output/pdf/Figure345_panel_finalization_20260915/F4-S02';dir.create(out,recursive=TRUE,showWarnings=FALSE)
a<-fread(src)[distance_zone%in%c('inside','distal')]
types<-c('Fibroblast','apCAF','iCAF','myCAF')
stopifnot(all(a$annotation_final%in%types),!anyDuplicated(a[,.(panel,patient_id,distance_zone,annotation_final)]))
check<-a[,.(total=sum(fraction)),by=.(panel,patient_id,distance_zone)]
stopifnot(all(abs(check$total-1)<1e-8))
eligible<-check[,.(nz=uniqueN(distance_zone)),by=.(panel,patient_id)][nz==2]
zones<-unique(merge(a,eligible[,.(panel,patient_id)],by=c('panel','patient_id'))[,.(panel,patient_id,distance_zone)])
grid<-zones[,.(annotation_final=types),by=.(panel,patient_id,distance_zone)]
d<-merge(grid,a,by=c('panel','patient_id','distance_zone','annotation_final'),all.x=TRUE)
d[is.na(fraction),`:=`(fraction=0,cells=0)]
stopifnot(all(abs(d[,sum(fraction),by=.(panel,patient_id,distance_zone)]$V1-1)<1e-8))
available<-unique(a[,.(panel,annotation_final)])
d[,available:=paste(panel,annotation_final)%in%paste(available$panel,available$annotation_final)]
d[available==FALSE,`:=`(fraction=NA_real_,cells=NA_real_)]
d[,annotation_final:=factor(annotation_final,types)]
d[,zone:=factor(distance_zone,c('inside','distal'),c('Inside TLS','Distal'))]
ns<-eligible[,.(n=.N),by=panel];d[,panel_label:=paste0(panel,' | n = ',ns$n[match(panel,ns$panel)])]
palette<-c(Fibroblast='#E69F00',apCAF='#945125',iCAF='#E4B65B',myCAF='#AB6D13')
missing<-unique(d[available==FALSE,.(panel_label,annotation_final)])
fig<-ggplot(d[available==TRUE],aes(zone,100*fraction))+
 geom_line(aes(group=patient_id),color='grey75',linewidth=.35)+
 geom_point(aes(color=annotation_final),size=1.8,alpha=.75)+
 geom_boxplot(width=.35,fill=NA,color='#333333',linewidth=.55,outlier.shape=NA)+
 facet_grid(panel_label~annotation_final)+scale_color_manual(values=palette,guide='none')+
 geom_text(data=missing,aes(x=1.5,y=50),label='Not separately annotated\nin this input',inherit.aes=FALSE,size=3,color='grey45')+
 scale_y_continuous(limits=c(0,100),breaks=seq(0,100,25),expand=expansion(mult=c(.02,.02)))+
 labs(x=NULL,y='Subtype fraction among CAFs (%)')+theme_classic(base_size=10)+
 theme(strip.background=element_blank(),strip.text=element_text(face='bold'),axis.text.x=element_text(size=9),panel.spacing=grid::unit(1,'lines'))
ggsave(file.path(out,'CAF_subtype_composition_inside_vs_distal.pdf'),fig,width=10,height=5.5,device=pdf,useDingbats=FALSE)
fwrite(d,file.path(out,'SOURCE_DATA.tsv'),sep='\t')
s<-d[available==TRUE,.(n=.N,mean_percent=mean(fraction)*100,median_percent=median(fraction)*100),by=.(panel,annotation_final,distance_zone)]
fwrite(s,file.path(out,'SUMMARY.tsv'),sep='\t');print(s)
files<-c(src,'outputs/figure4_immune_organization_addon_v1/emt_decompose.R','outputs/figure345_panel_finalization_20260915/clean_F4_S02.R')
fwrite(data.table(file=files,md5=unname(tools::md5sum(files))),file.path(out,'PROVENANCE.tsv'),sep='\t')

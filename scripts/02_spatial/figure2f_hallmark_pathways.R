library(data.table)
library(ggplot2)
out <- 'outputs/figure2_rebuild/Figure2H_publication_v1'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- fread('outputs/figure2_rebuild/Figure2H_ranked_v1/SOURCE_DATA.tsv')[main10==TRUE]
stopifnot(nrow(d)==36,uniqueN(d$pathway)==18)
d[,label:=gsub('_',' ',sub('HALLMARK_','',pathway))]
d[label=='EPITHELIAL MESENCHYMAL TRANSITION',label:='EPITHELIAL-MESENCHYMAL\nTRANSITION (EMT)']
ord<-d[,.(v=mean(NES)),by=label][order(v)]$label
d[,label:=factor(label,levels=ord)]
d[,assay:=factor(assay,levels=c('5K','2K'))]
p<-ggplot(d,aes(NES,label,fill=NES>0))+geom_col(width=.7)+
 geom_text(data=d[FDR<.05],aes(x=NES+ifelse(NES<0,-.12,.12)),label='*',size=4.5)+
 geom_vline(xintercept=0,linewidth=.4)+facet_grid(.~assay)+
 scale_fill_manual(values=c('FALSE'='#762A83','TRUE'='#B8860B'),guide='none')+
 scale_x_continuous(limits=c(-3,3),breaks=c(-2,0,2))+
 labs(title='h',subtitle='Tumor core enrichment (NES < 0)     |     TLS-associated core enrichment (NES > 0)',x='Normalized enrichment score (NES)',y=NULL,caption='* FDR < 0.05')+
 theme_classic(base_size=11)+theme(axis.text.y=element_text(size=9),strip.background=element_blank(),strip.text=element_text(face='bold',size=12),plot.title=element_text(face='bold',size=16),plot.subtitle=element_text(size=10),plot.caption=element_text(size=9,hjust=0),panel.spacing=grid::unit(.8,'cm'),plot.margin=margin(12,16,12,14))
ggsave(file.path(out,'Figure2h.pdf'),p,device=pdf,useDingbats=FALSE,width=11,height=10)
ggsave(file.path(out,'Figure2h.png'),p,width=11,height=10,dpi=180)
fwrite(d,file.path(out,'SOURCE_DATA.tsv'),sep='\t')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))

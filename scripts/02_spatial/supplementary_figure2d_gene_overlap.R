library(data.table);library(ggplot2)
out<-'outputs/figure2_rebuild/SupplementaryFigure2H_v1'
readgenes<-function(n){d<-fread(file.path(out,'source',n),header=FALSE);unique(d[V3=='Gene Expression',V2])}
a<-readgenes('5K_50572_features.tsv.gz');a2<-readgenes('5K_50580_features.tsv.gz')
b<-readgenes('2K_97832_features.tsv.gz');b2<-readgenes('2K_97870_features.tsv.gz')
stopifnot(setequal(a,a2),setequal(b,b2))
shared<-intersect(a,b)
tested<-fread('outputs/figure2_rebuild/Supp_GeneConcordance_v1/SOURCE_DATA.tsv')$gene
stopifnot(all(tested%in%shared),length(shared)==1095,length(a)==5001,length(b)==1999)
u<-union(a,b);fwrite(data.table(gene=u,in_5K=u%in%a,in_2K=u%in%b,in_shared_DEG=u%in%tested),file.path(out,'GENE_MEMBERSHIP.tsv'),sep='\t')
fwrite(data.table(gene=setdiff(shared,tested)),file.path(out,'SHARED_NOT_IN_CROSS_DEG.tsv'),sep='\t')
t<-seq(0,2*pi,length.out=401)
d<-rbind(data.table(x=-.6+cos(t),y=sin(t),assay='5K'),data.table(x=.6+cos(t),y=sin(t),assay='2K'))
p<-ggplot(d,aes(x,y,group=assay))+geom_polygon(aes(fill=assay,colour=assay),alpha=.30,linewidth=.8)+scale_fill_manual(values=c('5K'='#0072B2','2K'='#009E73'))+scale_colour_manual(values=c('5K'='#0072B2','2K'='#009E73'))+annotate('text',x=c(-.95,0,.95),y=0,label=c('3,906','1,095\nshared','904'),size=6)+annotate('text',x=c(-.9,.9),y=1.25,label=c('5K\n5,001 genes','2K\n1,999 genes'),size=5,fontface='bold')+coord_fixed(xlim=c(-1.8,1.8),ylim=c(-1.2,1.55),clip='off')+labs(title='Supplementary Fig. 2h',subtitle='Gene-expression features in the Xenium assay panels',caption='Gene symbols; control features excluded. Circle areas are schematic, not proportional.\nOf 1,095 shared panel genes, 1,086 appear in both differential-expression result tables.')+theme_void(base_size=12)+theme(legend.position='none',plot.title=element_text(face='bold',size=15),plot.subtitle=element_text(size=11),plot.caption=element_text(size=9,hjust=0),plot.margin=margin(15,15,15,15))
ggsave(file.path(out,'Supplementary_Fig2h.pdf'),p,device=pdf,useDingbats=FALSE,width=8,height=6)
ggsave(file.path(out,'Supplementary_Fig2h.png'),p,width=8,height=6,dpi=180)

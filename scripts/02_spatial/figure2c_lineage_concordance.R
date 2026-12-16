library(data.table);library(ggplot2)
out<-'outputs/figure2_rebuild/Figure2E_clean_v3';dir.create(out,showWarnings=FALSE)
d<-fread('outputs/figure2_rebuild/Figure2D_I_relettered_v1_2/results/step04_panel_effect_concordance.tsv')
st<-fread('/path/to/local_project/remote_results/20260904_f02_formal_release_v1.0.0/01_source_tables/step04_major_lineage_paired_stats.tsv')
for(pn in c('5K','2K'))stopifnot(max(abs(d[[pn]]-st[panel_source==pn]$median_paired_difference[match(d$annotation_final_lineage,st[panel_source==pn]$annotation_final_lineage)]))<1e-12)
d[,`:=`(x=100*`2K`,y=100*`5K`)]
cols<-c(T='#377EB8',B='#984EA3',Endothelial='#332288',Epithelial='#D55E00',Myeloid='#228833',Stromal='#E69F00',Neural='#8C6D31')
d[,lx:=x+.5];d[,ly:=y]
d[annotation_final_lineage=='T',`:=`(lx=x-1,ly=y+.3)]
d[annotation_final_lineage=='B',`:=`(lx=x+.7,ly=y-.4)]
d[annotation_final_lineage=='Endothelial',`:=`(lx=x-4.8,ly=y+.7)]
d[annotation_final_lineage=='Myeloid',`:=`(lx=x+1.0,ly=y+.4)]
d[annotation_final_lineage=='Neural',`:=`(lx=x-2.4,ly=y-.8)]
d[annotation_final_lineage=='Stromal',ly:=y-.5]
rho<-cor(d$x,d$y,method='spearman');stopifnot(all(sign(d$x)==sign(d$y)))
p<-ggplot(d,aes(x,y))+geom_hline(yintercept=0,color='grey88',linewidth=.35)+geom_vline(xintercept=0,color='grey88',linewidth=.35)+geom_abline(slope=1,intercept=0,linetype=2,color='grey60',linewidth=.4)+geom_point(aes(color=annotation_final_lineage),size=3)+geom_text(aes(x=lx,y=ly,label=annotation_final_lineage),hjust=0,size=3.4)+scale_color_manual(values=cols,guide='none')+coord_fixed(xlim=c(-18,8.5),ylim=c(-18,8.5))+scale_x_continuous(breaks=seq(-15,5,5))+scale_y_continuous(breaks=seq(-15,5,5))+labs(title='Fig. 2e',x='2K: median paired difference (pp)',y='5K: median paired difference (pp)')+annotate('text',x=-17,y=7,label='7/7 lineages: same direction',hjust=0,size=3.5)+theme_classic(base_size=11)+theme(plot.title=element_text(face='bold'),plot.margin=margin(12,15,12,12))
ggsave(file.path(out,'Figure2e_lineage_concordance.pdf'),p,device=pdf,useDingbats=FALSE,width=7,height=7)
ggsave(file.path(out,'Figure2e_lineage_concordance.png'),p,width=7,height=7,dpi=180)
fwrite(d,file.path(out,'SOURCE_DATA.tsv'),sep='\t');writeLines(paste('Descriptive Spearman rho:',rho),file.path(out,'CHECKS.txt'));capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))

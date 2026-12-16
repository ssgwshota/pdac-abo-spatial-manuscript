suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
src<-'outputs/figure345_final_decision_20260915/results';out<-'output/pdf/Figure345_panel_finalization_20260915/F5_batch';dir.create(out,recursive=TRUE,showWarnings=FALSE)
read<-function(n)fread(file.path(src,paste0(n,'.tsv')))
pal<-c(O_SFT='#1F77B4',O_NAT='#76B7E5',NonO_SFT='#2CA25F',NonO_NAT='#8AA62F')
colscale<-function()scale_color_manual(NULL,values=pal,breaks=names(pal),labels=c('O-SFT','O-NAT','Non-O-SFT','Non-O-NAT'),drop=FALSE)
th<-theme_classic(base_size=10)+theme(plot.title=element_text(size=11,face='bold'),plot.subtitle=element_text(size=9),legend.position='bottom',plot.margin=margin(8,12,8,8))
p<-read('PATIENT_STATE_PAIRS')[min_cells==30&program=='Effector_common3'];t<-read('PAIRED_EFFECTOR_CONTRAST');a<-read('PRIMARY_ASSOCIATION');ac<-read('ACCESS_PATIENTS');g<-read('COMPONENT_GENE_PAIRS')
stopifnot(!anyDuplicated(p[,.(panel,radius_um,patient_id)]),all(abs(p$delta-(p$near-p$inside))<1e-8),!anyDuplicated(ac[,.(panel,radius_um,patient_id)]))
# A patient-level component plot is valid here because there is one core per patient.
stopifnot(!anyDuplicated(g[,.(panel,radius_um,patient_id,gene)]))
g<-merge(g,unique(p[,.(panel,patient_id,group4)]),by=c('panel','patient_id'),all.x=TRUE);stopifnot(!anyNA(g$group4))
g[,gene:=factor(gene,c('GZMB','GZMK','PRF1'))];ac[,group4:=factor(group4,names(pal))]
allfig<-list();plots<-list();lim<-range(c(p$inside,p$near))
for(pa in c('2K','5K'))for(rad in c(50,100)){
 z<-p[panel==pa&radius_um==rad];tt<-t[panel==pa&radius_um==rad];stopifnot(nrow(z)==tt$n,abs(mean(z$delta)-tt$mean_delta)<1e-8)
 w<-melt(z,id.vars=c('patient_id','group4'),measure.vars=c('inside','near'),variable.name='zone',value.name='score');w[,zone:=factor(zone,c('inside','near'),c('Inside TLS','Outside TLS,\nnear tumour cells'))]
 plots[[length(plots)+1]]<-ggplot(w,aes(zone,score))+geom_line(aes(group=patient_id),color='grey75',linewidth=.4)+geom_point(aes(color=group4),size=2,alpha=.8)+geom_boxplot(width=.32,fill=NA,outlier.shape=NA,linewidth=.6)+colscale()+coord_cartesian(ylim=lim)+labs(title=paste(pa,rad,'µm',if(rad==50)'| Primary' else '| Sensitivity'),subtitle=sprintf('n = %d; P = %.4f; q = %.4f',tt$n,tt$p,tt$q),x=NULL,y='CD8 common-three-gene score')+th
}
allfig[['F5-S02_CD8_compartment_state']]<-wrap_plots(plots,ncol=2,guides='collect')&theme(legend.position='bottom')
plots<-list();lim<-range(g$delta)
for(pa in c('2K','5K'))for(rad in c(50,100)){
 z<-g[panel==pa&radius_um==rad]
 plots[[length(plots)+1]]<-ggplot(z,aes(gene,delta))+geom_hline(yintercept=0,color='grey60',linewidth=.35)+geom_point(aes(color=group4),position=position_jitter(width=.06,height=0,seed=13),size=2,alpha=.8)+geom_boxplot(width=.35,fill=NA,outlier.shape=NA,linewidth=.6)+colscale()+coord_cartesian(ylim=lim)+labs(title=paste(pa,rad,'µm',if(rad==50)'| Primary' else '| Sensitivity'),subtitle=paste('Paired patients, n =',uniqueN(z$patient_id)),x=NULL,y='Outside near - inside TLS\nCD8 gene expression (log2 CPM)')+th
}
allfig[['F5-S03_CD8_component_genes']]<-wrap_plots(plots,ncol=2,guides='collect')&theme(legend.position='bottom')
plots<-list()
for(pa in c('2K','5K'))for(rad in c(50,100)){
 z<-p[panel==pa&radius_um==rad];tt<-a[panel==pa&radius_um==rad];stopifnot(nrow(z)==tt$n,abs(cor(z$adopted_T_prolif,z$near,method='spearman')-tt$rho)<1e-8)
 plots[[length(plots)+1]]<-ggplot(z,aes(adopted_T_prolif,near,color=group4))+geom_point(size=2.5)+colscale()+coord_cartesian(xlim=range(p$adopted_T_prolif),ylim=range(p$near))+
 labs(title=paste(pa,rad,'µm',if(rad==50)'| Primary' else '| Sensitivity'),subtitle=sprintf('n = %d; rho = %.2f; P = %.3f; q = %.3f',tt$n,tt$rho,tt$p,tt$q),x='TLS-internal whole-T proliferation score',y='Tumour-proximal CD8 common3 score')+th
}
allfig[['F5-S04_proliferation_CD8_association']]<-wrap_plots(plots,ncol=2,guides='collect')&theme(legend.position='bottom')
plots<-list()
for(pa in c('2K','5K'))for(rad in c(50,100)){
 z<-ac[panel==pa&radius_um==rad];nn<-z[,.(n=.N),by=group4]
 plots[[length(plots)+1]]<-ggplot(z,aes(group4,100*near_fraction))+geom_point(aes(color=group4),position=position_jitter(width=.06,height=0,seed=15),size=2.5)+colscale()+scale_y_continuous(limits=c(0,108),breaks=seq(0,100,25))+geom_text(data=nn,aes(y=104,label=paste0('n=',n)),size=2.8)+scale_x_discrete(drop=FALSE,labels=c('O\nSFT','O\nNAT','Non-O\nSFT','Non-O\nNAT'))+labs(title=paste(pa,rad,'µm',if(rad==50)'| Primary' else '| Sensitivity'),subtitle=paste('Patients with tumour targets, n =',nrow(z)),x=NULL,y='Outside-TLS CD8 near tumour cells (%)')+th
}
allfig[['F5-S05_CD8_proximity_all_counts']]<-wrap_plots(plots,ncol=2,guides='collect')&theme(legend.position='bottom')
for(nm in names(allfig))ggsave(file.path(out,paste0(nm,'.pdf')),allfig[[nm]],width=8.2,height=6.4,device=pdf,useDingbats=FALSE)
pdf(file.path(out,'Figure5_remaining_supplementary_review.pdf'),width=8.2,height=6.4,useDingbats=FALSE);for(nm in names(allfig))print(allfig[[nm]]+plot_annotation(title=nm,theme=theme(plot.title=element_text(size=11))));dev.off()
fwrite(p,file.path(out,'STATE_SOURCE.tsv'),sep='\t');fwrite(g,file.path(out,'GENE_SOURCE.tsv'),sep='\t');fwrite(ac,file.path(out,'PROXIMITY_SOURCE.tsv'),sep='\t');fwrite(t,file.path(out,'STATE_STATISTICS.tsv'),sep='\t');fwrite(a,file.path(out,'ASSOCIATION_STATISTICS.tsv'),sep='\t')
files<-c(file.path(src,paste0(c('PATIENT_STATE_PAIRS','PAIRED_EFFECTOR_CONTRAST','PRIMARY_ASSOCIATION','ACCESS_PATIENTS','COMPONENT_GENE_PAIRS'),'.tsv')),'outputs/figure345_panel_finalization_20260915/clean_F5_batch.R')
fwrite(data.table(file=files,md5=unname(tools::md5sum(files))),file.path(out,'PROVENANCE.tsv'),sep='\t')

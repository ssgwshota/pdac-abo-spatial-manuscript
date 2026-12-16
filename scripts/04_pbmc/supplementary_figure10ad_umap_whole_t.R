library(data.table)
library(ggplot2)
library(patchwork)
out <- Sys.getenv('PRJ2_FIG6_OUT', unset='output/pdf/Figure6_PBMC_UMAP_sensitivity_v1')
umap_input <- Sys.getenv('PRJ2_FIG6_UMAP_INPUT', unset=out)
dir.create(out,recursive=TRUE,showWarnings=FALSE)
src <- '/path/to/local_project/remote_results/20260906_f06_pbmc_ctl_state_execution_v0.1.0/02_tables/PBMC_WHOLE_LINEAGE_STATE_MODULE_EFFECTS.tsv'
d <- fread(src)
stopifnot(nrow(d)==6,max(abs(p.adjust(d$p_adjusted,'BH')-d$BH_new_state_family))<1e-10,
 max(abs(d$ci95_low-(d$estimate_adjusted-qt(.975,d$df_residual)*d$se_adjusted)))<1e-10)
d[,ord:=match(module_id,c('STATE_CYTOTOXIC_ASSOC','STATE_MEMORY_PRECURSOR_ASSOC','STATE_TERMINAL_EFFECTOR_ASSOC'))*2+match(population,c('CD4T','CD8T'))]
setorder(d,ord);d[,y:=rev(seq_len(.N))]
d[,label:=paste(sub(' RNA module','',module_label),population,sep=' / ')]
p <- ggplot(d,aes(estimate_adjusted,y))+
 geom_vline(xintercept=0,colour='grey65',linetype=2,linewidth=.4)+
 geom_segment(aes(x=ci95_low,xend=ci95_high,yend=y),linewidth=.65)+geom_point(size=2.8)+
 scale_y_continuous(breaks=d$y,labels=d$label,limits=c(.5,7))+
 scale_x_continuous(limits=c(-.55,.85),breaks=c(-.5,0,.5))+
 labs(x='Adjusted standardized score difference (O minus Non-O)',y=NULL)+
 theme_classic(base_size=10)+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
t <- ggplot(d,aes(y=y))+
 geom_text(aes(x=0,label=sprintf('%.3f',p_adjusted)),hjust=0,size=3)+
 geom_text(aes(x=1,label=sprintf('%.3f',BH_new_state_family)),hjust=0,size=3)+
 annotate('text',x=c(0,1),y=6.8,label=c('P','q'),hjust=0,size=3,fontface='bold')+
 scale_y_continuous(limits=c(.5,7))+scale_x_continuous(limits=c(0,1.7),expand=c(0,0))+theme_void()
fig <- p+t+plot_layout(widths=c(3,1))+plot_annotation(
 title='Healthy PBMC: whole-CD4/CD8 T-cell sensitivity analysis',
 subtitle='O: 46 donors | Non-O: 101 donors | Pointwise 95% confidence intervals',
 caption='Donor pseudobulk; >=20 cells per lineage. Adjusted for age, sex and dataset version; BH across all 6 endpoints.\nFixed modules: cytotoxic (GZMB, PRF1, NKG7); memory/precursor (TCF7, LEF1, IL7R, CCR7);\nterminal-effector (FGFBP2, GNLY, CX3CR1, KLRG1). These are RNA-associated states, not functional assays.',
 theme=theme(plot.title=element_text(size=13),plot.subtitle=element_text(size=10),plot.caption=element_text(size=8,hjust=0)))
ggsave(file.path(out,'PBMC_whole_T_sensitivity.pdf'),fig,width=10,height=4.6,device=pdf,useDingbats=FALSE)
fwrite(d,file.path(out,'SENSITIVITY_SOURCE.tsv'),sep='\t')
writeLines(c(paste('Source:',src),paste('MD5:',tools::md5sum(src)),
 'Reused all six existing Healthy-only results; verified t CI and six-endpoint BH. No new model fits.'),file.path(out,'SENSITIVITY_VALIDATION.txt'))
if(file.exists(file.path(umap_input,'UMAP_DISPLAY_SOURCE.tsv.gz'))) {
 u <- fread(file.path(umap_input,'UMAP_DISPLAY_SOURCE.tsv.gz'))
 n <- fread(file.path(umap_input,'DONOR_DISPLAY_COUNTS.tsv'))
 stopifnot(uniqueN(u$donor_id)==235,sum(n$display_cells)==nrow(u))
 u[,status_group:=factor(status_group,levels=c('Healthy','COVID'))]
 u[,ABO_group:=factor(ABO_group,levels=c('O','NonO'),labels=c('O','Non-O'))]
 u[,ABO_raw:=factor(ABO_raw,levels=c('O','A','B','AB'))]
 cols <- c(O='#1F77B4','Non-O'='#2CA25F',A='#2CA25F',B='#9467BD',AB='#A6761D',Healthy='#555555',COVID='#C48C42')
 base <- function(k,title) ggplot(u,aes(x=UMAP1,y=UMAP2,colour=.data[[k]]))+
  geom_point(size=.12,alpha=.8,stroke=0)+coord_equal()+
  scale_colour_manual(values=cols,drop=FALSE)+labs(title=title,colour=NULL,x='UMAP 1',y='UMAP 2')+
  theme_classic(base_size=10)+theme(axis.text=element_blank(),axis.ticks=element_blank(),legend.position='bottom',plot.title=element_text(size=12))+
  guides(colour=guide_legend(override.aes=list(size=3,alpha=1)))
 cap <- sprintf('Existing integrated UMAP; identical displayed cells and coordinates in every panel. Up to 600 cells/donor, seed 20260916.\nDisplayed %s cells from 235 donors (Healthy 147; COVID 88). Visualization only; no group comparison inferred from UMAP.',format(nrow(u),big.mark=','))
 all <- base('status_group','Cohort')+base('ABO_group','O vs Non-O')+base('ABO_raw','ABO blood group')+
  plot_annotation(title='PBMC cohorts used in the ABO analyses',caption=cap,theme=theme(plot.caption=element_text(size=8,hjust=0)))
 ggsave(file.path(out,'PBMC_UMAP_cohort_ABO.pdf'),all,width=12,height=4.7,device=pdf,useDingbats=FALSE)
 split <- base('ABO_group','ABO within each cohort')+facet_wrap(~status_group,nrow=1)+
  labs(caption=cap)+theme(plot.caption=element_text(size=8,hjust=0))
 ggsave(file.path(out,'PBMC_UMAP_ABO_by_cohort.pdf'),split,width=9,height=4.8,device=pdf,useDingbats=FALSE)
 fwrite(n[,.(donors=.N,total_cells=sum(total_cells),display_cells=sum(display_cells)),by=.(status_group,ABO,ABO_group)],file.path(out,'UMAP_GROUP_COUNTS.tsv'),sep='\t')
}
capture.output(sessionInfo(),file=file.path(out,'SESSION.txt'))

# Supplementary Figure 2e: concordance of epithelial pseudobulk log2 fold changes
# (TLS-associated vs tumour cores) between the 5K and 2K panels.
# Input: a table with one row per shared gene and the columns gene, logFC_5K,
# logFC_2K, FDR_5K and FDR_2K.
#
# Usage: Rscript supplementary_figure2e_gene_concordance.R <concordance.tsv> <output_dir>
args<-commandArgs(trailingOnly=TRUE);stopifnot(length(args)==2)
library(data.table)
library(ggplot2)
out<-args[2]
dir.create(out,recursive=TRUE,showWarnings=FALSE)
src<-args[1]
d<-fread(src)
stopifnot(!anyDuplicated(d$gene),all(is.finite(d$logFC_5K)),all(is.finite(d$logFC_2K)))
same<-sum(sign(d$logFC_5K)==sign(d$logFC_2K));rho<-cor(d$logFC_5K,d$logFC_2K,method='spearman')
lim<-ceiling(max(abs(c(d$logFC_5K,d$logFC_2K)))*2)/2
p<-ggplot(d,aes(logFC_5K,logFC_2K))+geom_hline(yintercept=0,linetype=2,colour='grey65',linewidth=.35)+geom_vline(xintercept=0,linetype=2,colour='grey65',linewidth=.35)+geom_abline(slope=1,intercept=0,linetype=3,colour='grey45',linewidth=.4)+geom_point(size=1.3,alpha=.45,colour='grey20')+coord_fixed(xlim=c(-lim,lim),ylim=c(-lim,lim))+labs(title='i',subtitle=sprintf('%s shared analyzed genes | Spearman rho = %.3f\nSame direction: %s/%s (%.1f%%)',format(nrow(d),big.mark=','),rho,same,nrow(d),100*same/nrow(d)),x='5K log2 fold change (TLS-associated / Tumor)',y='2K log2 fold change (TLS-associated / Tumor)')+theme_classic(base_size=11)+theme(plot.title=element_text(face='bold',size=16),plot.subtitle=element_text(size=10),plot.margin=margin(12,14,12,14))
p<-p+labs(title=NULL,caption='Dotted diagonal: equal log2 fold change; dashed lines: zero.\nEach point represents a gene, not a patient.')+theme(plot.caption=element_text(size=9,hjust=0))
ggsave(file.path(out,'Shared_gene_concordance.pdf'),p,device=pdf,useDingbats=FALSE,width=7,height=7)
ggsave(file.path(out,'Shared_gene_concordance.png'),p,width=7,height=7,dpi=180)
fwrite(d,file.path(out,'SOURCE_DATA.tsv'),sep='\t')
fwrite(data.table(n=nrow(d),rho=rho,same_direction=same,FDR05_5K=sum(d$FDR_5K<.05),FDR05_2K=sum(d$FDR_2K<.05)),file.path(out,'QC.tsv'),sep='\t')
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))

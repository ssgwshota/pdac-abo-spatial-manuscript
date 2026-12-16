library(data.table)
library(ggplot2)
library(patchwork)
src <- '/path/to/local_project/remote_results/20260906_f06_pbmc_ctl_state_execution_v0.1.0/02_tables/PBMC_STEP02_EFFECTS_WITH_CI.tsv'
out <- Sys.getenv('PRJ2_FIG6_OUT', unset='output/pdf/Figure6_related_PBMC_composition_v1')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- fread(src)
stopifnot(nrow(d)==16,all(grepl('PASS_REPRODUCED',d$verification_status)))
stopifnot(max(abs(d$computed_estimate-d$estimate_adjusted_asin))<1e-10,
 max(abs(d$ci95_low_asin-(d$estimate_adjusted_asin-qt(.975,d$df_residual)*d$se_adjusted_asin)))<1e-10)
d[, qcheck:=p.adjust(p_adjusted,'BH'),by=.(cohort,endpoint_family)]
stopifnot(max(abs(d$qcheck-d$BH_focused_followup))<1e-10)
metrics <- c('CD4_CTL_abs','CD8_CTL_abs','NK_CD56dim_abs','CD8T_abs','CTL_total_abs','CD4_CTL_within_CD4','CD8_CTL_within_CD8','NK_dim_within_NK')
labels <- c('CD4 CTL / PBMC','CD8 CTL / PBMC','CD56dim NK / PBMC','CD8 T / PBMC','Total CTL / PBMC','CD4 CTL / CD4 T','CD8 CTL / CD8 T','CD56dim NK / NK')
fwrite(d,file.path(out,'SOURCE_DATA.tsv'),sep='\t')
for(s in c('Healthy','COVID')) {
 z <- copy(d[cohort==s]); z[,ord:=match(metric,metrics)];setorder(z,ord)
 z[,y:=rev(seq_len(.N))];z[,label:=labels[ord]]
 p <- ggplot(z,aes(estimate_adjusted_asin,y))+
  geom_vline(xintercept=0,linetype=2,colour='grey65',linewidth=.4)+
  geom_segment(aes(x=ci95_low_asin,xend=ci95_high_asin,yend=y),linewidth=.65,colour='#333333')+
  geom_point(size=2.8,colour='#333333')+
  scale_y_continuous(breaks=z$y,labels=z$label,limits=c(.5,9))+
  scale_x_continuous(limits=c(-.065,.18),breaks=c(-.05,0,.05,.10,.15))+
  labs(x='Adjusted difference (O minus Non-O)\nArcsine-square-root fraction scale',y=NULL)+
  theme_classic(base_size=10)+theme(axis.line.y=element_blank(),axis.ticks.y=element_blank())
 t <- ggplot(z,aes(y=y))+
  geom_text(aes(x=0,label=sprintf('%.2f / %.2f',100*median_fraction_O,100*median_fraction_NonO)),hjust=0,size=3)+
  geom_text(aes(x=1.7,label=sprintf('%.3f',p_adjusted)),hjust=0,size=3)+
  geom_text(aes(x=2.5,label=sprintf('%.3f',BH_focused_followup)),hjust=0,size=3)+
  annotate('text',x=c(0,1.7,2.5),y=8.8,label=c('Median %: O / Non-O','P','q'),hjust=0,size=3,fontface='bold')+
  scale_y_continuous(limits=c(.5,9))+scale_x_continuous(limits=c(0,3.2),expand=c(0,0))+theme_void()
 fig <- p+t+plot_layout(widths=c(2.1,1.8))+plot_annotation(
  title=paste(s,'PBMC: ABO-associated cell composition'),
  subtitle=sprintf('Donors: O = %d, Non-O = %d | Adjusted estimates and pointwise 95%% CIs',z$n_O[1],z$n_NonO[1]),
  caption='Adjusted for age, sex and dataset version. Medians are unadjusted descriptive percentages.\nq: existing BH correction in each 4-endpoint family within each cohort (rows 1-4 and 5-8).\nPBMC denotes captured PBMC, not absolute blood cell counts. Rows overlap and do not sum to 100%.',
  theme=theme(plot.title=element_text(size=13),plot.subtitle=element_text(size=10),plot.caption=element_text(size=8,hjust=0)))
 ggsave(file.path(out,paste0('PBMC_',s,'_composition.pdf')),fig,width=10,height=4.8,device=pdf,useDingbats=FALSE)
}
writeLines(c(paste('Source:',src),paste('MD5:',tools::md5sum(src)),
 '16/16 estimates, confidence intervals and existing family-wise BH values verified.',
 'No new association tests; original endpoint families retained, including CTL_total_abs in the derived family.'),file.path(out,'VALIDATION.txt'))
capture.output(sessionInfo(),file=file.path(out,'SESSION.txt'))

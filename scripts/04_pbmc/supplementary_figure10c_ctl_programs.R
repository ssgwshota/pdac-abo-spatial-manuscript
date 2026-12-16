library(data.table)
library(ggplot2)
library(patchwork)
src <- '/path/to/local_project/remote_results/20260906_f06_pbmc_ctl_state_execution_v0.1.0/02_tables/PBMC_STEP03B_PROGRAM_EFFECTS_WITH_CI.tsv'
out <- Sys.getenv('PRJ2_FIG6_OUT', unset='output/pdf/Figure6_related_PBMC_v1')
dir.create(out, recursive=TRUE, showWarnings=FALSE)
d <- fread(src)
stopifnot(nrow(d)==18, all(grepl('PASS_REPRODUCED',d$verification_status)))
stopifnot(max(abs(d$estimate_adjusted-d$computed_estimate))<1e-10)
stopifnot(max(abs(d$ci95_low-(d$estimate_adjusted-qt(.975,d$df_residual)*d$se_adjusted)))<1e-10)
programs <- c('Antigen_presentation','Cytotoxic_effector','Activation_effector')
pops <- c('CD4_CTL','CD8_CTL','CTL_total')
fwrite(d,file.path(out,'SOURCE_DATA.tsv'),sep='\t')
for (s in c('Healthy','COVID')) {
 z <- copy(d[status_group==s])
 z[, ord:=match(program,programs)*3+match(population,pops)]
 setorder(z,ord)
 z[, y:=rev(seq_len(.N))]
 z[, label:=paste(gsub('_',' ',program),gsub('_',' ',population),sep=' / ')]
 p <- ggplot(z,aes(x=estimate_adjusted,y=y))+
  geom_vline(xintercept=0,colour='grey65',linetype=2,linewidth=.4)+
  geom_segment(aes(x=ci95_low,xend=ci95_high,yend=y),linewidth=.65,colour='#333333')+
  geom_point(size=2.8,colour='#333333')+
  scale_y_continuous(breaks=z$y,labels=z$label,limits=c(.5,10))+
  scale_x_continuous(limits=c(-.6,1),breaks=c(-.5,0,.5,1))+
  labs(x='Adjusted score difference (O minus Non-O)',y=NULL)+
  theme_classic(base_size=10)+theme(axis.ticks.y=element_blank(),axis.line.y=element_blank())
 t <- ggplot(z,aes(y=y))+
  geom_text(aes(x=0,label=sprintf('%d / %d',n_O,n_NonO)),hjust=0,size=3)+
  geom_text(aes(x=1.1,label=sprintf('%.3f',p_adjusted)),hjust=0,size=3)+
  geom_text(aes(x=2,label=sprintf('%.3f',BH_adjusted)),hjust=0,size=3)+
  annotate('text',x=c(0,1.1,2),y=9.8,label=c('n: O / Non-O','P','q'),hjust=0,size=3,fontface='bold')+
  scale_y_continuous(limits=c(.5,10))+scale_x_continuous(limits=c(0,2.7),expand=c(0,0))+
  theme_void()
 fig <- p+t+plot_layout(widths=c(2.6,1.3))+plot_annotation(
  title=paste(s,'PBMC: ABO-associated CTL programs'),
  subtitle='Donor-level estimates and pointwise 95% confidence intervals',
  caption='Adjusted for age, sex and dataset version. q: BH correction across 9 endpoints within each stratum.\nCTL populations are annotation-defined; these are expression scores, not functional killing assays.',
  theme=theme(plot.title=element_text(size=13),plot.subtitle=element_text(size=10),plot.caption=element_text(size=8,hjust=0)))
 ggsave(file.path(out,paste0('PBMC_',s,'_programs.pdf')),fig,width=10,height=4.8,device=pdf,useDingbats=FALSE)
}
writeLines(c(paste('Source:',src),paste('MD5:',tools::md5sum(src)),
 'All 18 previously audited endpoints retained. No new association tests performed.',
 'Existing estimates and pointwise t confidence intervals checked; no donor observations reconstructed.'),file.path(out,'VALIDATION.txt'))
capture.output(sessionInfo(),file=file.path(out,'SESSION.txt'))

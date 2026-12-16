suppressPackageStartupMessages({library(data.table);library(ggplot2);library(patchwork)})
src <- 'output/pdf/Figure345_additions_20260915/Figure3'
out <- 'output/pdf/Figure345_panel_finalization_20260915/F3-S02'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
d <- fread(file.path(src,'BT_paired_differences.tsv'))[is.finite(EARLY)&is.finite(IMMATURE)]
l <- fread(file.path(src,'BT_leave_one_patient_out.tsv'))
stopifnot(all(abs(d$delta-(d$IMMATURE-d$EARLY))<1e-10))
for(i in seq_len(nrow(l))){
 r<-l[i]; a<-d[panel==r$panel & radius_um==r$radius_um]
 stopifnot(nrow(a)==r$n_full,abs(mean(a$delta)-r$full_mean)<1e-10,
 abs(mean(a[patient!=r$omitted_patient]$delta)-r$leave_one_out_mean)<1e-10)
}
for(pa in unique(d$panel)){
 sets<-d[panel==pa,.(ids=paste(sort(patient),collapse=',')),by=radius_um]
 stopifnot(length(unique(sets$ids))==1)
}
s<-l[,.(n=unique(n_full),full_mean=unique(full_mean),loo_min=min(leave_one_out_mean),loo_max=max(leave_one_out_mean)),by=.(panel,radius_um)]
plots<-lapply(c('2K','5K'),function(pa){
 ggplot()+geom_hline(yintercept=0,color='grey65',linewidth=.35)+
 geom_line(data=l[panel==pa],aes(radius_um,leave_one_out_mean,group=omitted_patient,color='One patient omitted'),linewidth=.4)+
 geom_point(data=l[panel==pa],aes(radius_um,leave_one_out_mean,color='One patient omitted'),size=2)+
 geom_line(data=s[panel==pa],aes(radius_um,full_mean,color='All paired patients'),linewidth=.85)+
 geom_point(data=s[panel==pa],aes(radius_um,full_mean,color='All paired patients'),size=3)+
 scale_color_manual(NULL,values=c('All paired patients'='#222222','One patient omitted'='#ADADAD'))+
 scale_x_continuous(breaks=c(20,30,50),labels=c('20','30\n(primary)','50'),limits=c(17,53))+
 scale_y_continuous(limits=c(-.01,.26),breaks=seq(0,.25,.05))+
 labs(title=pa,subtitle=paste0('Paired patients, n = ',unique(s[panel==pa]$n)),x='Neighborhood radius (µm)',y=if(pa=='2K')'Mean paired difference in B/T compartmentalization\nImmature - Early (log2 enrichment)' else NULL)+
 theme_classic(base_size=10)+theme(plot.title=element_text(face='bold',size=12),plot.subtitle=element_text(size=9),legend.position='bottom',plot.margin=margin(7,12,7,7))
})
fig<-wrap_plots(plots,ncol=2,guides='collect')&theme(legend.position='bottom')
ggsave(file.path(out,'B_T_radius_patient_sensitivity.pdf'),fig,width=7.2,height=4.3,device=pdf,useDingbats=FALSE)
fwrite(d,file.path(out,'PAIRED_SOURCE_DATA.tsv'),sep='\t')
fwrite(l,file.path(out,'LEAVE_ONE_OUT_SOURCE_DATA.tsv'),sep='\t')
fwrite(s,file.path(out,'SUMMARY.tsv'),sep='\t')
files<-c(file.path(src,c('BT_paired_differences.tsv','BT_leave_one_patient_out.tsv')),'outputs/figure345_panel_finalization_20260915/clean_F3_S02.R')
fwrite(data.table(file=files,md5=unname(tools::md5sum(files))),file.path(out,'PROVENANCE.tsv'),sep='\t')
print(s)

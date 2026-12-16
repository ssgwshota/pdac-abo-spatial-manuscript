library(jsonlite);library(ggplot2);library(survival)
out <- 'output/pdf/Figure6_parallel_20260916'
dir.create(out,recursive=TRUE,showWarnings=FALSE)
bulk <- fromJSON('outputs/figure6_rebuild_20260915/fixed3_source_v2.json')$records
x <- read.delim('outputs/roi_corrected_reanalysis_20260913/results/R07/01_common_gene_scores/01_patient_Epithelial_PDACC_metabolic_3gene_score.tsv')
matched <- merge(x,subset(bulk,primary & xenium_overlap=='TRUE'),by.x='patient_id',by.y='sample_id')
stopifnot(!anyDuplicated(matched[c('patient_id','panel_source')]),all(gsub('NonO','Non-O',matched$group4)==matched$group))
pal <- c('O_SFT'='#1F77B4','O_NAT'='#76B7E5','Non-O_SFT'='#2CA25F','Non-O_NAT'='#8AA62F')
stats <- do.call(rbind,lapply(split(matched,matched$panel_source),function(z){
 r <- cor(z$fixed3_score,z$score,method='spearman')
 loo <- sapply(seq_len(nrow(z)),function(i)cor(z$fixed3_score[-i],z$score[-i],method='spearman'))
 data.frame(panel_source=z$panel_source[1],n=nrow(z),rho=r,LOPO_min=min(loo),LOPO_max=max(loo))
}))
labels <- setNames(sprintf('%s: n = %d, Spearman rho = %.2f',stats$panel_source,stats$n,stats$rho),stats$panel_source)
p <- ggplot(matched,aes(fixed3_score,score,color=group))+geom_point(size=2.5,alpha=.85)+
 facet_wrap(~panel_source,labeller=labeller(panel_source=labels))+scale_color_manual(values=pal,limits=names(pal),labels=c('O-SFT','O-NAT','Non-O-SFT','Non-O-NAT'))+
 labs(x='Whole-tissue bulk fixed3 score',y='Xenium PDAC-classical fixed3 score',color=NULL)+theme_classic(base_size=10)+theme(legend.position='bottom',strip.background=element_blank(),strip.text=element_text(size=10))
ggsave(file.path(out,'Matched_bulk_Xenium_fixed3.pdf'),p,width=7.6,height=3.7,device=pdf,useDingbats=FALSE)
write.table(matched,file.path(out,'MATCHED_SOURCE.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(stats,file.path(out,'MATCHED_RANK_QC.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
missing <- do.call(rbind,lapply(c('2K','5K'),function(panel)data.frame(panel_source=panel,patient_id=setdiff(subset(bulk,primary & xenium_overlap=='TRUE')$sample_id,subset(matched,panel_source==panel)$patient_id))))
write.table(missing,file.path(out,'MATCHED_SCORE_UNAVAILABLE.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
o <- fromJSON('outputs/figure6_rebuild_20260915/os_audit_source_20260916.json')$records
o <- merge(o,bulk[c('sample_id','fixed3_score','primary')],by='sample_id')
stopifnot(nrow(o)==84,sum(o$OS_event)==24,all(o$primary))
o$ABO <- factor(o$ABO,levels=c('Non-O','O'));o$treatment<-factor(o$treatment,levels=c('SFT','NAT'))
models<-list();results<-list();phs<-list()
for (nm in c('TLS12','fixed3_score','stress')) {
 o$z <- as.numeric(scale(o[[nm]]))
 fit <- coxph(Surv(OS_time_months,OS_event)~z+ABO+treatment,data=o,ties='efron',x=TRUE,model=TRUE)
 s<-summary(fit);ph<-cox.zph(fit)
 models[[nm]]<-fit
 results[[nm]]<-data.frame(indicator=nm,n=nrow(o),events=sum(o$OS_event),HR=s$conf.int['z','exp(coef)'],lower=s$conf.int['z','lower .95'],upper=s$conf.int['z','upper .95'],P=s$coefficients['z','Pr(>|z|)'])
 phs[[nm]]<-data.frame(indicator=nm,term=rownames(ph$table),ph$table,row.names=NULL)
}
r <- do.call(rbind,results);r$q_BH_three<-p.adjust(r$P,'BH')
stopifnot(abs(r$HR[r$indicator=='TLS12']-.6314851067)<1e-7)
r$label<-c('TLS12 chemokine','HK2 / PKM / SLC2A1','Hypoxia / EMT / glycolysis')
r$label<-factor(r$label,levels=rev(r$label))
r$text<-sprintf('%.2f (%.2f-%.2f)   P = %.3f; q = %.3f',r$HR,r$lower,r$upper,r$P,r$q_BH_three)
p2<-ggplot(r,aes(HR,label))+geom_vline(xintercept=1,linetype=2,color='grey60',linewidth=.4)+
 geom_segment(aes(x=lower,xend=upper,yend=label),linewidth=.7)+geom_point(size=2.6,color='#34495E')+
 geom_text(aes(x=4.3,label=text),hjust=0,size=3.1)+scale_x_log10(limits=c(.3,23),breaks=c(.5,1,2,3))+
 labs(x='Adjusted hazard ratio per 1 SD (95% CI)',y=NULL,tag='b',subtitle='Initial-treatment OS | n = 84, events = 24',caption='Initial-treatment time scale without delayed entry; see figure6ab_delayed_entry_survival.R for the reported model')+
 theme_classic(base_size=10)+theme(plot.tag=element_text(face='bold'),axis.line.y=element_blank(),axis.ticks.y=element_blank(),plot.caption=element_text(hjust=0,color='grey35'))
ggsave(file.path(out,'Figure6b_continuous_OS_audit.pdf'),p2,width=8.6,height=3.1,device=pdf,useDingbats=FALSE)
write.table(r,file.path(out,'Figure6b_COX_RESULTS.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(do.call(rbind,phs),file.path(out,'Figure6b_PH_DIAGNOSTICS.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
o$z<-NULL
write.table(o,file.path(out,'Figure6b_SOURCE.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
saveRDS(models,file.path(out,'Figure6b_models.rds'))
capture.output(sessionInfo(),file=file.path(out,'SESSION.txt'))
print(stats);print(r);print(do.call(rbind,phs))

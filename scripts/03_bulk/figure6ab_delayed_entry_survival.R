# Figure 6a,b: bulk-score associations with overall survival, with delayed entry
# at resection (Cox models adjusted for ABO and treatment; fixed-median TLS12
# groups, Cox score test).
# Inputs:
#   FIG6_SOURCE  table with one row per patient: sample_id, ABO (Non-O/O),
#                treatment (SFT/NAT), OS_event, OS_time_months, TLS12,
#                fixed3_score, stress
#   FIG6_ENTRY   JSON with records: sample_id, entry_days, exit_days,
#                postoperative_days, date_end_days, entry_matches_duration_difference
#
# Usage: FIG6_SOURCE=<source.tsv> FIG6_ENTRY=<entry.json> PRJ2_FIG6_OUT=<output_dir> \
#        PRJ2_FIG6_OS_FOREST_LETTER=a PRJ2_FIG6_TLS_KM_LETTER=b Rscript figure6ab_delayed_entry_survival.R
library(jsonlite);library(survival);library(ggplot2);library(survminer);library(grid);library(gridExtra)
out<-Sys.getenv('PRJ2_FIG6_OUT',unset='figure6ab_output');dir.create(out,recursive=TRUE,showWarnings=FALSE)
forest_tag<-Sys.getenv('PRJ2_FIG6_OS_FOREST_LETTER',unset='b')
km_tag<-Sys.getenv('PRJ2_FIG6_TLS_KM_LETTER',unset='c')
forest_file<-Sys.getenv('PRJ2_FIG6_OS_FOREST_FILENAME',unset='Figure6b_delayed_entry.pdf')
km_file<-Sys.getenv('PRJ2_FIG6_TLS_KM_FILENAME',unset='Figure6c_delayed_entry.pdf')
base<-read.delim(Sys.getenv('FIG6_SOURCE'))
ent<-fromJSON(Sys.getenv('FIG6_ENTRY'))$records
d<-merge(base,ent[c('sample_id','entry_days','exit_days','postoperative_days','date_end_days','entry_matches_duration_difference')],by='sample_id')
stopifnot(nrow(d)==84,sum(d$OS_event)==24,all(d$entry_matches_duration_difference),all(d$entry_days>=0 & d$exit_days>d$entry_days),all(d$date_end_days==d$exit_days))
d$ABO<-factor(d$ABO,levels=c('Non-O','O'));d$treatment<-factor(d$treatment,levels=c('SFT','NAT'))
models<-list();res<-list();phs<-list()
for(version in c('legacy_months','exact_days','delayed_entry'))for(nm in c('TLS12','fixed3_score','stress')){
 d$z<-as.numeric(scale(d[[nm]]));d$start<-if(version=='delayed_entry')d$entry_days else 0
 d$stop<-if(version=='legacy_months')d$OS_time_months else d$exit_days
 f<-coxph(Surv(start,stop,OS_event)~z+ABO+treatment,data=d,ties='efron',x=TRUE,model=TRUE)
 s<-summary(f);id<-paste(version,nm,sep=':');models[[id]]<-f
 res[[id]]<-data.frame(version=version,indicator=nm,n=f$n,events=f$nevent,HR=s$conf.int['z','exp(coef)'],lower=s$conf.int['z','lower .95'],upper=s$conf.int['z','upper .95'],P=s$coefficients['z','Pr(>|z|)'])
 ph<-cox.zph(f);phs[[id]]<-data.frame(version=version,indicator=nm,term=rownames(ph$table),ph$table,row.names=NULL)
}
r<-do.call(rbind,res);r$q<-ave(r$P,r$version,FUN=function(x)p.adjust(x,'BH'))
z<-subset(r,version=='delayed_entry');z$label<-factor(c('TLS12 chemokine','HK2 / PKM / SLC2A1','Hypoxia / EMT / glycolysis'),levels=rev(c('TLS12 chemokine','HK2 / PKM / SLC2A1','Hypoxia / EMT / glycolysis')))
z$text<-sprintf('%.2f (%.2f-%.2f)  P=%.3f; q=%.3f',z$HR,z$lower,z$upper,z$P,z$q)
px<-max(z$upper)*1.25
p<-ggplot(z,aes(HR,label))+geom_vline(xintercept=1,linetype=2,color='grey65')+geom_segment(aes(x=lower,xend=upper,yend=label),linewidth=.7)+geom_point(size=2.6,color='#34495E')+geom_text(aes(x=px,label=text),hjust=0,size=3.1)+scale_x_log10(limits=c(min(.3,min(z$lower)*.9),px*5.8),breaks=c(.5,1,2,3))+
 labs(tag=forest_tag,subtitle='Delayed entry at resection | n = 84, events = 24',x='Adjusted hazard ratio per 1 SD (95% CI)',y=NULL,caption='Sensitivity analysis; initial-treatment time scale retained')+theme_classic(base_size=10)+theme(axis.line.x=element_blank(),axis.line.y=element_blank(),axis.ticks.y=element_blank(),plot.tag=element_text(face='bold'),plot.caption=element_text(hjust=0))
ggsave(file.path(out,forest_file),p,width=8.6,height=3.1,device=pdf,useDingbats=FALSE)
d$TLS_group<-factor(ifelse(d$TLS12>=.0493421250761263,'TLS-high','TLS-low'),levels=c('TLS-high','TLS-low'))
d$entry_months<-d$entry_days/30.4375;d$exit_months<-d$exit_days/30.4375
fit<-survfit(Surv(entry_months,exit_months,OS_event)~TLS_group,data=d,conf.type='log')
groupfit<-coxph(Surv(entry_days,exit_days,OS_event)~TLS_group,data=d,ties='efron',x=TRUE)
groupP<-summary(groupfit)$sctest['pvalue']
km<-ggsurvplot(fit,data=d,palette=c('#A6364F','#5267A8'),conf.int=TRUE,conf.int.alpha=.14,size=.85,censor.shape=124,censor.size=2.5,
 xlim=c(0,60),break.time.by=12,ylim=c(0,1),break.y.by=.25,xlab='Time from initial treatment (months)',ylab='Overall survival probability',legend.title='',legend.labs=c('TLS-high (n = 42)','TLS-low (n = 42)'),legend='top',ggtheme=theme_classic(base_size=11))
km$plot<-km$plot+labs(tag=km_tag,subtitle='Delayed entry at resection')+annotate('text',x=3,y=.14,hjust=0,label=sprintf('Cox score P = %.3f',groupP),size=3.8)+theme(plot.tag=element_text(face='bold'),plot.margin=margin(8,18,5,8))
xs<-km$plot$scales$get_scales('x');xs$expand<-expansion(mult=0)
times<-seq(0,60,12)
risk<-do.call(rbind,lapply(levels(d$TLS_group),function(g){v<-d[d$TLS_group==g,];data.frame(group=g,month=times,n_risk=sapply(times,function(t)sum((if(t==0)v$entry_months<=0 else v$entry_months<t)&v$exit_months>=t)))}))
# Audit delayed-entry risk sets at every actual event time against survfit.
sf<-summary(fit,censored=TRUE)
for(i in seq_along(sf$time)){g<-sub('TLS_group=','',as.character(sf$strata[i]));t<-sf$time[i];v<-d[d$TLS_group==g,];stopifnot(sum(v$entry_months<t & v$exit_months>=t)==sf$n.risk[i])}
risk$group<-factor(risk$group,levels=c('TLS-low','TLS-high'))
tab<-ggplot(risk,aes(month,group,label=n_risk))+geom_text(size=3.4)+scale_x_continuous(limits=c(0,60),breaks=times,expand=expansion(mult=0))+labs(title='Number at risk (after entry)',x=NULL,y=NULL)+theme_cleantable(base_size=10)+theme(panel.background=element_blank(),panel.grid=element_blank(),plot.margin=margin(5,18,8,8),axis.text.y=element_text(margin=margin(r=10)))+coord_cartesian(clip='off')
g1<-ggplotGrob(km$plot);g2<-ggplotGrob(tab);stopifnot(length(g1$widths)==length(g2$widths));w<-unit.pmax(g1$widths,g2$widths);g1$widths<-w;g2$widths<-w
pdf(file.path(out,km_file),width=6.8,height=5.5,useDingbats=FALSE)
grid.arrange(g1,g2,textGrob('Patients enter the risk set at resection; fixed TLS12 median groups',x=.02,hjust=0,gp=gpar(fontsize=8)),ncol=1,heights=c(.70,.26,.04));dev.off()
wt<-function(x,n)write.table(x,file.path(out,n),sep='\t',row.names=FALSE,quote=FALSE)
wt(r,'COX_COMPARISON.tsv');wt(do.call(rbind,phs),'PH_DIAGNOSTICS.tsv');wt(d,'SOURCE_DATA.tsv');wt(risk,'NUMBER_AT_RISK.tsv')
wt(data.frame(n=84,events=24,score_test_P=groupP,cutpoint=.0493421250761263),'KM_GROUP_STATISTICS.tsv')
saveRDS(list(models=models,survfit=fit,groupfit=groupfit),file.path(out,'MODELS.rds'))
writeLines('PASS all84 date-duration/end-point checks; PASS delayed risk sets at survfit times; unchanged patients and fixed TLS grouping',file.path(out,'VALIDATION.txt'))
capture.output(sessionInfo(),file=file.path(out,'SESSION.txt'));print(r);print(risk);print(groupP)

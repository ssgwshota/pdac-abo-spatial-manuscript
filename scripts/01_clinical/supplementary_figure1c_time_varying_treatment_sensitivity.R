# Supplementary Figure 1c: time-varying interaction ratio with a time-varying
# treatment main effect, tt(NAT), added to the model of Supplementary Figure 1b.
# Run after supplementary_figure1b_time_varying_reproduction.R with the same
# SUPPFIG1_OUT; writes CURVE_COMPARISON.tsv for both models.
#
# Usage (run in this directory):
#   SUPPFIG1_CLINICAL=<clinical.csv> SUPPFIG1_OUT=<output_root> \
#   Rscript supplementary_figure1c_time_varying_treatment_sensitivity.R
library(survival)
library(ggplot2)
src <- Sys.getenv('SUPPFIG1_CLINICAL')
code <- Sys.getenv('SUPPFIG1_RMST_SCRIPT', unset='supplementary_figure1ab_rmst_time_varying.R')
stopifnot(file.exists(src),file.exists(code))
out <- file.path(Sys.getenv('SUPPFIG1_OUT'),'TV_treatment_sensitivity')
stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
writeLines(c('Sensitivity model: add tt(NAT) only. No other model search.', 'Freeze original cohort, references, time origin, log1p basis, Efron ties.', 'Report full existing grid and 12/24/36/60 months; pointwise CI; no clinical cutoff.'),file.path(out,'ANALYSIS_CONTRACT.txt'))
Sys.setenv(V4PRJ2_F01_RMST_TV_EXECUTE='0');source(code)
d <- .f1rt_endpoint_cohort(.f1rt_build_primary(read.csv(src,check.names=FALSE,fileEncoding='UTF-8-BOM')))
stopifnot(nrow(d)==395,sum(d$event)==205)
d$nonO <- as.numeric(d$ABO=='Non-O');d$NAT<-as.numeric(d$TRT=='NAT');d$ABO_NAT<-d$nonO*d$NAT
ww <- character()
fit <- withCallingHandlers(coxph(Surv(time_months,event)~nonO+NAT+ABO_NAT+tt(nonO)+tt(ABO_NAT)+tt(NAT),data=d,ties='efron',tt=function(x,t,...)x*log1p(pmax(t,0))),warning=function(w){ww<<-c(ww,conditionMessage(w));invokeRestart('muffleWarning')})
b<-coef(fit);V<-vcov(fit);stopifnot(all(is.finite(b)),all(is.finite(V)),all(diag(V)>0))
old<-read.delim(file.path(Sys.getenv('SUPPFIG1_OUT'),'Time_varying_same_model_reproduction','REPRODUCED_CURVES.tsv'))
old<-old[grepl(' / ',old$estimand,fixed=TRUE),]
t<-old$time_months;L<-log1p(t)
eta<-b['ABO_NAT']+b['tt(ABO_NAT)']*L
se<-sqrt(V['ABO_NAT','ABO_NAT']+2*L*V['ABO_NAT','tt(ABO_NAT)']+L^2*V['tt(ABO_NAT)','tt(ABO_NAT)'])
new<-data.frame(time_months=t,HR=exp(eta),CI95_lower=exp(eta-1.959964*se),CI95_upper=exp(eta+1.959964*se))
old<-old[names(new)];old$model<-'Original: constant treatment main effect';new$model<-'Sensitivity: time-varying treatment main effect'
both<-rbind(old,new)
write.table(both,file.path(out,'CURVE_COMPARISON.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
co<-data.frame(term=names(b),summary(fit)$coefficients,check.names=FALSE,row.names=NULL)
write.table(co,file.path(out,'COEFFICIENTS.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
write.table(V,file.path(out,'COVARIANCE.tsv'),sep='\t',quote=FALSE,col.names=NA)
saveRDS(list(coefficients=b,vcov=V,loglik=fit$loglik,iterations=fit$iter,n=395,events=205),file.path(out,'AGGREGATE_MODEL_PARAMETERS.rds'))
p<-ggplot(both[both$time_months<=120,],aes(time_months,HR))+geom_ribbon(aes(ymin=CI95_lower,ymax=CI95_upper),fill='#999999',alpha=.25)+geom_hline(yintercept=1,linetype='dashed',colour='#666666')+geom_line(colour='#333333',linewidth=.8)+facet_wrap(~model,ncol=1)+scale_y_log10()+scale_x_continuous(breaks=seq(0,120,24))+labs(x='Time since initial treatment (months)',y='Ratio of hazard ratios for Non-O vs O (NAT/SFT)',title='Time-varying interaction: model sensitivity',caption='n = 395; deaths = 205. Shading: pointwise 95% CI.\nBoth models use log(1 + time); no causal treatment interpretation.')+theme_classic(base_size=11)+theme(strip.background=element_blank(),strip.text=element_text(size=10),plot.caption=element_text(hjust=0,size=8))
saveRDS(p,file.path(out,'plot.rds'))
ggsave(file.path(out,'MODEL_COMPARISON.png'),p,width=7,height=6,dpi=300,bg='white')
ggsave(file.path(out,'MODEL_COMPARISON.pdf'),p,width=7,height=6,device=pdf,useDingbats=FALSE)
writeLines(c(paste('Fit warnings:',if(length(ww))paste(ww,collapse='; ')else 'none'),paste('Iterations:',fit$iter),'Finite coefficients/covariance: PASS. This is not a comprehensive diagnostic or resolution of all PH assumptions.','Exploratory sensitivity only.'),file.path(out,'FIT_CHECK.txt'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(co[co$term %in% c('ABO_NAT','tt(ABO_NAT)','tt(NAT)'),]);print(both[both$time_months %in% c(12,24,36,60),],row.names=FALSE)

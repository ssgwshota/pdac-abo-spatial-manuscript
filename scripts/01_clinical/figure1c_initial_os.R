options(stringsAsFactors=FALSE)
suppressPackageStartupMessages({library(survival); library(survminer); library(ggplot2)})
args <- commandArgs(TRUE)
stopifnot(length(args)==2)
## ---- settings ------------------------------------------------------------
## Path to your local copy of the clinical table (one row per patient).
src <- "/path/to/clinical_table.csv"
## sha256 of the table used for the manuscript. Set to NA to skip this check.
expected_sha256 <- "3dc0fe7462eb43d9a1c6880e637eba802977f66ca9929858b4b808c018683c12"
## ---------------------------------------------------------------------------
out <- args[1]; code <- args[2]
stopifnot(!dir.exists(out))
dir.create(out,recursive=TRUE)
for (s in c('code','results','figures','manuscript','provenance')) dir.create(file.path(out,s))
file.copy(code,file.path(out,'code',basename(code)))
sha <- digest::digest(file=src,algo='sha256')
if (!is.na(expected_sha256)) stopifnot(sha==expected_sha256)
d <- read.csv(src,check.names=FALSE,fileEncoding='UTF-8-BOM')
stopifnot(nrow(d)==397,!anyDuplicated(d$ID),all(d[['NAT=1']] %in% 0:1),all(d[['死亡=1']] %in% 0:1))
stopifnot(all(d$ABO %in% c('O','A','B','AB','不明')))
initial <- as.numeric(d[['Survival from initial tratment (days)']])
post <- as.numeric(d[['Overall (days)']])
sft <- d[['NAT=1']]==0 & d$ABO %in% c('O','A','B','AB') & !is.na(initial)
delta <- initial[sft]-post[sft]
date_delta <- as.numeric(as.Date(d[['Operation day']][sft],'%Y/%m/%d')-as.Date(d[['初回治療日（NAT or Surgery）']][sft],'%Y/%m/%d'))
stopifnot(sum(delta!=0)==1,all(delta[delta!=0]==35),all(delta==date_delta))
eligible <- d$ABO == 'O' & !is.na(initial)
x <- data.frame(months=initial[eligible]/30.4375,event=d[['死亡=1']][eligible],group=factor(ifelse(d[['NAT=1']][eligible]==0,'SFT','NAT'),levels=c('SFT','NAT')))
stopifnot(all(table(x$group)>0),all(is.finite(x$months)),all(x$months>0))
write.table(data.frame(group=levels(x$group),n=as.integer(table(x$group)),events=as.integer(tapply(x$event,x$group,sum))),file.path(out,'results','cohort_counts.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(data.frame(source_O=sum(d$ABO == 'O'),missing_initial_OS=sum(d$ABO == 'O' & is.na(initial)),included=nrow(x)),file.path(out,'results','inclusion_audit.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
fit <- survfit(Surv(months,event)~group,data=x)
lr <- survdiff(Surv(months,event)~group,data=x)
p <- pchisq(lr$chisq,1,lower.tail=FALSE)
write_tsv <- function(z,f) write.table(z,file.path(out,'results',f),sep='\t',row.names=FALSE,quote=FALSE)
med <- as.data.frame(summary(fit)$table)
med$group <- sub('group=','',rownames(med)); rownames(med)<-NULL
write_tsv(med,'median_os.tsv')
write_tsv(data.frame(chi_square=lr$chisq,df=1,p_value=p,endpoint='OS from initial treatment',followup='all observed follow-up'),'logrank.tsv')
times <- seq(0,120,12)
risk <- do.call(rbind,lapply(levels(x$group),function(g) data.frame(group=g,month=times,n_risk=vapply(times,function(t)sum(x$months[x$group==g]>=t),integer(1)))))
write_tsv(risk,'number_at_risk.tsv')
km <- ggsurvplot(fit,data=x,palette=c('#6495ed','#ffa500'),size=0.85,conf.int=FALSE,censor.shape=124,censor.size=3,
 risk.table=TRUE,risk.table.title='Number at risk',risk.table.height=0.25,risk.table.y.text=TRUE,risk.table.y.text.col=FALSE,risk.table.fontsize=3.5,
 xlim=c(0,120),break.time.by=12,ylim=c(0,1),break.y.by=0.25,
 xlab='Time from initial treatment (months)',ylab='Overall survival probability',legend.title='Treatment context',legend.labs=c('SFT','NAT'),legend='top',
 pval=if(p<0.001) 'Log-rank P < 0.001' else sprintf('Log-rank P = %.3f',p),pval.coord=c(6,0.14),pval.size=4,
 ggtheme=theme_classic(base_size=11),tables.theme=theme_cleantable(base_size=10))
km$plot <- km$plot+theme(plot.margin=margin(8,18,5,8),legend.text=element_text(size=11))
plot_x <- km$plot$scales$get_scales('x')
table_x <- km$table$scales$get_scales('x')
plot_x$expand <- expansion(mult=0)
table_x$expand <- expansion(mult=0)
km$table$coordinates$clip <- 'off'
km$table <- km$table+theme(plot.margin=margin(5,18,8,8),axis.text.y=element_text(margin=margin(r=10)))
draw <- function(stem,w,h,res){
 a <- ggplotGrob(km$plot); b <- ggplotGrob(km$table)
 stopifnot(length(a$widths)==length(b$widths))
 widths <- grid::unit.pmax(a$widths,b$widths)
 a$widths <- widths; b$widths <- widths
 combined <- gridExtra::arrangeGrob(a,b,ncol=1,heights=c(0.75,0.25))
 ggsave(file.path(out,'figures',paste0(stem,'.pdf')),plot=combined,
        device=grDevices::cairo_pdf,width=w,height=h,units='in',bg='white')
 ggsave(file.path(out,'figures',paste0(stem,'.png')),plot=combined,
        device=ragg::agg_png,width=w,height=h,units='in',dpi=res,bg='white')
}
draw('Figure1C_manuscript',6.8,5.5,400)
draw('Figure1C_presentation',9,7,200)
shown <- km$table$data
stopifnot(all(c('strata','time','n.risk') %in% names(shown)))
for(i in seq_len(nrow(risk))){
 z <- shown$n.risk[sub('^group=','',as.character(shown$strata))==risk$group[i] & shown$time==risk$month[i]]
 stopifnot(length(z)==1,z==risk$n_risk[i])
}
writeLines(c('# Figure 1A: clinical definition resolved','',
 'User confirmed: NAT means planned neoadjuvant treatment. S-1 used solely for surgical waiting-time adjustment is not NAT.',
 'One registered NAT=0 case received preoperative S-1 for waiting-time adjustment. Its initial-treatment OS exceeds postoperative OS by 35 days, exactly matching the recorded date difference.',
 'Retain the source classification and endpoint values. Universal equality of the two OS endpoints is not a valid requirement for this cohort.',
 'The treatment note explains the discrepancy; the exact S-1 start date has not been independently verified against medication records.',
 'Source data unchanged. No exclusions or recoding for this case. Prior STOP audit is retained as historical provenance.',
 paste('Input SHA256:',sha)),file.path(out,'provenance','CLINICAL_DEFINITION_RESOLUTION.md'))
legend <- paste0('Figure 1C | Overall survival by treatment context among patients with blood group O. Kaplan–Meier curves compare SFT (n=',sum(x$group=='SFT'),') with NAT (n=',sum(x$group=='NAT'),'). Overall survival is measured from the recorded initial treatment date. NAT denotes planned neoadjuvant treatment; S-1 administered solely for surgical waiting-time adjustment is not classified as NAT. Missing initial-treatment OS is excluded without substitution from postoperative OS. Tick marks indicate censoring; the table gives numbers at risk every 12 months. The log-rank test uses all observed follow-up; 0–120 months is a display window only. Confidence intervals are omitted from the panel for readability.')
writeLines(legend,file.path(out,'manuscript','FIGURE_LEGEND.md'))
writeLines(c('# Figure 1C interpretation','',sprintf('Among patients with blood group O and observed initial-treatment OS, survival was compared between SFT (n=%d) and NAT (n=%d); unadjusted log-rank P=%.7g.',sum(x$group=='SFT'),sum(x$group=='NAT'),p),
'This observational, unadjusted comparison does not establish treatment efficacy, an O-specific treatment benefit, or ABO-by-treatment interaction. A full interaction model belongs to the Figure 1D analysis.',
'[Figure](../figures/Figure1C_manuscript.pdf)', '[Legend](FIGURE_LEGEND.md)', '[Medians](../results/median_os.tsv)'),file.path(out,'manuscript','INTERPRETATION.md'))
capture.output(sessionInfo(),file=file.path(out,'provenance','sessionInfo.txt'))
writeLines(c('PASS: input hash and cohort counts','PASS: one explained 35-day time-origin difference','PASS: risk table checked against direct counts','No historical P-value or survival-direction gate'),file.path(out,'results','VALIDATION.txt'))
files<-list.files(out,recursive=TRUE,full.names=TRUE)
write.table(data.frame(path=substring(files,nchar(out)+2),sha256=vapply(files,function(f)digest::digest(file=f,algo='sha256'),character(1))),file.path(out,'provenance','MANIFEST.tsv'),sep='\t',quote=FALSE,row.names=FALSE)
writeLines('COMPLETED; visual review pending',file.path(out,'STATUS.txt'))
cat('OUTPUT:',out,'\nP:',format(p,digits=16),'\n')

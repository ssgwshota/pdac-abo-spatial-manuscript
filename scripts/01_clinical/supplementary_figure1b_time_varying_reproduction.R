# Supplementary Figure 1b: time-varying interaction ratio, treatment main effect constant.
# Refits the time-varying Cox model with the functions of
# supplementary_figure1ab_rmst_time_varying.R and checks the curves against the
# table exported by that script (02_results/TIME_VARYING_EFFECT_CURVE.tsv).
#
# Usage (run in this directory):
#   SUPPFIG1_CLINICAL=<clinical.csv> SUPPFIG1_TV_CURVE=<TIME_VARYING_EFFECT_CURVE.tsv> \
#   SUPPFIG1_OUT=<new_output_root> Rscript supplementary_figure1b_time_varying_reproduction.R
library(survival)
src <- Sys.getenv('SUPPFIG1_CLINICAL')
code <- Sys.getenv('SUPPFIG1_RMST_SCRIPT', unset='supplementary_figure1ab_rmst_time_varying.R')
curve <- Sys.getenv('SUPPFIG1_TV_CURVE')
paths <- c(src,code,curve)
stopifnot(all(file.exists(paths)))
hashes <- vapply(paths,function(p)digest::digest(file=p,algo='sha256'),character(1))
out <- file.path(Sys.getenv('SUPPFIG1_OUT'),'Time_varying_same_model_reproduction')
stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
Sys.setenv(V4PRJ2_F01_RMST_TV_EXECUTE='0');source(code)
d <- .f1rt_endpoint_cohort(.f1rt_build_primary(read.csv(src,check.names=FALSE,fileEncoding='UTF-8-BOM')))
stopifnot(nrow(d)==395,sum(d$event)==205)
old <- read.delim(curve)
warnings <- character()
tv <- withCallingHandlers(.f1rt_time_varying(d,times=sort(unique(old$time_months))),warning=function(w){warnings <<- c(warnings,conditionMessage(w));invokeRestart('muffleWarning')})
stopifnot(identical(tv$status,'COMPLETED'))
new <- tv$curves
stopifnot(identical(old$estimand,new$estimand),identical(old$time_months,new$time_months))
err <- max(abs(as.matrix(old[c('HR','CI95_lower','CI95_upper')])-as.matrix(new[c('HR','CI95_lower','CI95_upper')])))
stopifnot(err<1e-8)
co <- data.frame(term=names(coef(tv$fit)),summary(tv$fit)$coefficients,check.names=FALSE,row.names=NULL)
write.table(co,file.path(out,'COEFFICIENTS.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
write.table(vcov(tv$fit),file.path(out,'COVARIANCE.tsv'),sep='\t',col.names=NA,quote=FALSE)
write.table(new,file.path(out,'REPRODUCED_CURVES.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
# Aggregate model parameters only: avoid serializing patient-level x/y or environments.
saveRDS(list(coefficients=coef(tv$fit),vcov=vcov(tv$fit),loglik=tv$fit$loglik,iterations=tv$fit$iter,n=tv$n,events=tv$events,formula='Surv(time_months,event) ~ nonO + NAT + ABO_NAT + tt(nonO) + tt(ABO_NAT)',time_basis='log1p(pmax(t,0))',ties='efron'),file.path(out,'AGGREGATE_MODEL_PARAMETERS.rds'))
writeLines(c('PASS: same input and original function; all 56 exported rows reproduced.',paste('Maximum absolute error:',format(err,digits=17)),paste('Model warnings:',if(length(warnings))paste(warnings,collapse='; ') else 'none'),
 'This is a newly reproduced fit, NOT retrieval of the historical fitted object.',
 'Nominal Wald P values are directly calculated from reproduced fit; exploratory.',
 'Selection-history uncertainty and constant treatment main effect remain unresolved.'),file.path(out,'VERIFICATION.txt'))
write.table(data.frame(path=paths,sha256=hashes),file.path(out,'INPUT_PROVENANCE.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(co[co$term %in% c('ABO_NAT','tt(ABO_NAT)'),]);cat(readLines(file.path(out,'VERIFICATION.txt')),sep='\n')

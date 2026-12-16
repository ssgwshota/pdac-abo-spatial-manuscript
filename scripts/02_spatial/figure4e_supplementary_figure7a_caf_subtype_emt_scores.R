# Figure 4e and Supplementary Figure 7a: EMT scores by CAF subtype and
# TLS-referenced zone, paired differences and exact sign-flip tests.
# Inputs are read from two locations set by environment variables:
#   EMT_SOURCE_DIR   results of the CAF pseudobulk step (GENESET_SNAPSHOT.tsv,
#                    PAIRED_VALUES.tsv, corrected/<panel>/CAF/...)
#   EMT_HELPER_SCRIPT  script defining safe_utf8, normalize_name,
#                    extract_metadata and extract_counts (to be added)
#   EMT_ANNOTATION_DIR directory with step02e_final_annotation_<panel>.rds
#
# Usage: Rscript figure4e_supplementary_figure7a_caf_subtype_emt_scores.R <existing_output_dir>
args<-commandArgs(TRUE);out<-args[1];dir.create(file.path(out,'results'));dest<-file.path(out,'results')
suppressPackageStartupMessages({library(data.table);library(Matrix);library(edgeR);library(SeuratObject)})
src<-Sys.getenv('EMT_SOURCE_DIR')
oldcode<-Sys.getenv('EMT_HELPER_SCRIPT')
helpers<-c('safe_utf8','normalize_name','extract_metadata','extract_counts');for(e in parse(oldcode))if(is.call(e)&&identical(e[[1]],as.name('<-'))&&is.symbol(e[[2]])&&as.character(e[[2]])%in%helpers)eval(e)
gs<-unique(fread(file.path(src,'GENESET_SNAPSHOT.tsv'))$gene_symbol)
ref<-fread(file.path(src,'PAIRED_VALUES.tsv'))[subset=='CAF'&variant=='full_panel']
values<-list();comps<-list();contrib<-list()
for(panel in c('2K','5K')){
 d<-file.path(src,'corrected',panel,'CAF');pb<-readRDS(file.path(d,'pseudobulk_counts.rds'));sm<-fread(file.path(d,'sample_metadata.tsv'));a<-fread(file.path(d,'CELL_MEMBERSHIP.tsv.gz'))
 stopifnot(identical(colnames(pb),sm$sample_id));sel<-sm$cell_count>=20;m<-pb[,sel,drop=FALSE];md<-sm[sel];g<-intersect(gs,rownames(m));lc<-cpm(calcNormFactors(DGEList(m)),log=TRUE,prior.count=2)
 panel_key<-panel;rp<-ref[panel==panel_key];pp<-rp$patient_id
 ii<-match(paste(pp,'inside',sep='__'),colnames(lc));dd<-match(paste(pp,'distal',sep='__'),colnames(lc));stopifnot(!anyNA(c(ii,dd)))
 delta<-lc[g,ii,drop=FALSE]-lc[g,dd,drop=FALSE]
 stopifnot(max(abs(colMeans(delta)-rp$delta))<1e-8)
 for(j in seq_along(pp))contrib[[length(contrib)+1]]<-data.table(panel=panel,patient_id=pp[j],gene=g,delta=delta[,j],contribution_to_mean=delta[,j]/length(g))
 comp<-a[,.(cells=.N),by=.(patient_id,distance_zone,annotation_final)];comp[,fraction:=cells/sum(cells),by=.(patient_id,distance_zone)];comp[,panel:=panel];comps[[panel]]<-comp
 obj<-readRDS(file.path(Sys.getenv('EMT_ANNOTATION_DIR'),paste0('step02e_final_annotation_',panel,'.rds')));counts<-extract_counts(obj,panel)$matrix;rm(obj);gc()
 for(st in sort(unique(a$annotation_final))){
  b<-a[annotation_final==st];idx<-match(b$seurat_cell_id,colnames(counts));stopifnot(!anyNA(idx),!anyDuplicated(idx));b[,sample_id:=paste(patient_id,distance_zone,sep='__')];lev<-unique(b$sample_id)
  agg<-sparseMatrix(i=seq_len(nrow(b)),j=match(b$sample_id,lev),x=1,dims=c(nrow(b),length(lev)));z<-counts[,idx,drop=FALSE]%*%agg;colnames(z)<-lev
  meta<-b[,.(cell_count=.N),by=.(sample_id,patient_id,distance_zone)];meta<-meta[match(lev,sample_id)];keep<-meta$cell_count>=20
  if(sum(keep)<2)next
  z<-z[,keep,drop=FALSE];meta<-meta[keep];if(any(colSums(z)==0))next
  lcst<-cpm(calcNormFactors(DGEList(z)),log=TRUE,prior.count=2);gg<-intersect(gs,rownames(z))
  meta[,`:=`(panel=panel,subtype=st,score=colMeans(lcst[gg,,drop=FALSE]),n_genes=length(gg))];values[[length(values)+1]]<-meta
 }
 rm(counts);gc()
}
v<-rbindlist(values);fwrite(v,file.path(dest,'SUBTYPE_ZONE_SCORES.tsv'),sep='\t');fwrite(rbindlist(comps),file.path(dest,'CAF_SUBTYPE_COMPOSITION.tsv'),sep='\t')
cc<-rbindlist(contrib);fwrite(cc,file.path(dest,'GENE_PATIENT_DELTAS.tsv'),sep='\t');ss<-cc[,.(n=.N,mean_delta=mean(delta),mean_contribution=mean(contribution_to_mean),fraction_negative=mean(delta<0)),by=.(panel,gene)];fwrite(ss,file.path(dest,'GENE_CONTRIBUTIONS.tsv'),sep='\t')
w<-dcast(v,panel+subtype+patient_id~distance_zone,value.var='score');if(!'inside'%in%names(w))w[,inside:=NA_real_];if(!'distal'%in%names(w))w[,distal:=NA_real_];w<-w[is.finite(inside)&is.finite(distal)];w[,delta:=inside-distal];fwrite(w,file.path(dest,'SUBTYPE_PAIRS.tsv'),sep='\t')
test<-function(d){if(length(d)<4)return(NA_real_);stopifnot(length(d)<=20);s<-as.matrix(expand.grid(rep(list(c(-1,1)),length(d))));mean(abs(drop(s%*%d)/length(d))>=abs(mean(d))-1e-12)}
t<-w[,.(n=.N,mean_delta=mean(delta),p=test(delta)),by=.(panel,subtype)];t[,q:=p.adjust(p,'BH',n=length(unique(v[panel==.BY$panel]$subtype))),by=panel];fwrite(t,file.path(dest,'SUBTYPE_EXPLORATORY_TESTS.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(dest,'SESSION_INFO.txt'));writeLines('COMPLETE',file.path(dest,'STATUS.txt'))

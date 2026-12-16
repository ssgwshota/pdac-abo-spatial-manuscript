args<-commandArgs(TRUE);out<-args[1];dest<-file.path(out,'results');dir.create(dest,showWarnings=FALSE)
suppressPackageStartupMessages(library(data.table));setDTthreads(2)
root<-'/path/to/project/runs/20260913_ROI_corrected_reanalysis_v1_0'
r5<-file.path(root,'05_TLS_inside_celltype_gene_expression/20260913_191636_JST_pid3547480')
r8<-file.path(root,'20_R08F_cellcentric_local_niche_classification/20260913_191717_JST_pid2720380')
write<-function(x,n)fwrite(x,file.path(dest,paste0(n,'.tsv')),sep='\t')
programs<-list(Proliferation13=c('BIRC5','CCNA2','CCNB1','CCNB2','CDK1','CENPF','FOXM1','MKI67','PCNA','RRM2','STMN1','TOP2A','UBE2C'),Cytotoxic_R05=c('CD8A','CD8B','NKG7','GNLY','GZMB','GZMK','PRF1','CTSW'))
write(rbindlist(lapply(names(programs),function(p)data.table(program=p,gene=programs[[p]]))),'PROGRAM_SPEC')
d<-fread(file.path(r5,'03_TLS_inside_subtype_gene_level/02_patient_TLS_inside_subtype_gene_logCPM.tsv'))[lineage=='T']
comp<-fread(file.path(r5,'01_TLS_inside_composition/02_patient_subtype_fraction_within_lineage.tsv'))[lineage=='T'];write(comp,'T_SUBTYPE_COMPOSITION')
write(unique(d[,.(panel_source,subtype,patient_id,group4,n_cells)]),'SOURCE_ELIGIBILITY')
# Source expression tables may already exclude subtypes failing four-group gates.
# Missing subtype tables are unavailable, not biological absence.
vals<-list();covs<-list()
for(p in names(programs))for(pa in c('2K','5K'))for(st in unique(d[panel_source==pa]$subtype)){
 z<-d[panel_source==pa & subtype==st & gene%in%programs[[p]] & n_cells>=30]
 have<-intersect(programs[[p]],unique(z$gene));coverage<-length(have)/length(programs[[p]])
 covs[[length(covs)+1]]<-data.table(panel=pa,subtype=st,program=p,n_measured=length(have),n_requested=length(programs[[p]]),genes=paste(have,collapse=';'),missing=paste(setdiff(programs[[p]],have),collapse=';'))
 if(!nrow(z))next
 write(z,paste('GENES',pa,st,p,sep='_'))
 # Primary interpretable extension requires all 13 proliferation genes; cytotoxic
 # measured-subset score is exploratory and must retain coverage labeling.
 z[,zscore:=if(.N>1 && sd(logCPM)>0)(logCPM-mean(logCPM))/sd(logCPM) else NA_real_,by=gene]
 s<-z[,.(score=if(all(is.finite(zscore))&&.N==length(have))mean(zscore) else NA_real_,n_genes=.N,n_cells=unique(n_cells)[1]),by=.(panel_source,subtype,patient_id,group4)]
 s[,`:=`(program=p,coverage=coverage,complete_gene_set=coverage==1)]
 vals[[length(vals)+1]]<-s
}
write(rbindlist(covs),'COVERAGE');v<-rbindlist(vals);write(v,'SUBTYPE_PROGRAM_VALUES')
write(v[,.(n=sum(is.finite(score)),mean_score=mean(score,na.rm=TRUE),median_score=median(score,na.rm=TRUE)),by=.(panel_source,subtype,program,coverage,complete_gene_set,group4)],'SUBTYPE_GROUP_SUMMARY')
rm(d);gc()
# Radius-based proximity, not physical contact or tumor-specific killing.
n<-fread(file.path(r8,'01_local_neighborhood/02_cell_local_composition.tsv.gz'),select=c('panel_source','patient_id','group4','core_id','distance_zone','focal_class','radius_um','neighbor_count','count_Epithelial','frac_Epithelial'))[focal_class=='T']
core<-n[,.(n_T=.N,n_T_with_neighbors=sum(neighbor_count>0),mean_epithelial_neighbors=mean(count_Epithelial),fraction_T_with_epithelial_neighbor=mean(count_Epithelial>0),mean_epithelial_neighbor_fraction=if(any(neighbor_count>0))mean(frac_Epithelial[neighbor_count>0]) else NA_real_),by=.(panel_source,patient_id,group4,core_id,distance_zone,radius_um)]
write(core,'T_EPITHELIAL_PROXIMITY_CORE')
# Equal-core summaries avoid silent cell-count weighting; retain counts.
pat<-core[,.(n_cores=.N,n_T=sum(n_T),fraction_T_with_epithelial_neighbor=mean(fraction_T_with_epithelial_neighbor),mean_epithelial_neighbor_fraction=mean(mean_epithelial_neighbor_fraction,na.rm=TRUE)),by=.(panel_source,patient_id,group4,distance_zone,radius_um)]
write(pat,'T_EPITHELIAL_PROXIMITY_PATIENT');write(pat[,.(patients=.N,eligible_n30=sum(n_T>=30)),by=.(panel_source,group4,distance_zone,radius_um)],'PROXIMITY_ELIGIBILITY')
writeLines(c('COMPLETE_DESCRIPTIVE','No new hypothesis tests; no cell-level independent replicates.','Cytotoxic_R05 includes CD8 identity genes and is not a functional killing assay.','Subtype scores standardized within subtype/panel, not additive attribution of the lineage score.','Epithelial broad class includes nonmalignant cells; proximity is not malignant-specific contact.','Source-filtered subtype eligibility can limit attribution; absence of expression table is not absence of cells.'),file.path(dest,'STATUS.txt'))
writeLines(capture.output(sessionInfo()),file.path(dest,'SESSION_INFO.txt'))

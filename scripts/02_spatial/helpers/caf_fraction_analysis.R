suppressPackageStartupMessages({library(data.table);library(Matrix);library(edgeR)})
setDTthreads(2);set.seed(150926)
base<-'outputs/figure345_final_decision_20260915';out<-file.path(base,'results');dir.create(out,showWarnings=FALSE)
write<-function(x,n)fwrite(x,file.path(out,paste0(n,'.tsv')),sep='\t')
prolif<-c('BIRC5','CCNA2','CCNB1','CCNB2','CDK1','CENPF','FOXM1','MKI67','PCNA','RRM2','STMN1','TOP2A','UBE2C');eff<-c('GZMB','GZMK','PRF1')
adopt<-fread('output/pdf/Figure5C_publication_v1/Figure5c_patient_values.tsv')[,.(panel=panel_source,patient_id,group4,adopted_T_prolif=score)]
vals<-list();pairs<-list();access<-list();caf<-list();genes<-list()
for(pa in c('2K','5K')){
 src<-file.path(base,'source',paste0('results_',pa));ti<-readRDS(file.path(src,'T_subtype_zone_pseudobulk.rds'))
 for(rad in c(50,100))for(gate in c(30,15)){
  ne<-readRDS(file.path(src,paste0('CD8_outside_near',rad,'_pseudobulk.rds')))
  stopifnot(identical(colnames(ti$counts),ti$metadata$sample_id),identical(colnames(ne$counts),ne$metadata$sample_id),identical(rownames(ti$counts),rownames(ne$counts)))
  a<-which(ti$metadata$cell_subset=='CD8_T'&ti$metadata$bin=='inside'&ti$metadata$n_cells>=gate);b<-which(ne$metadata$bin=='near_malignant'&ne$metadata$n_cells>=gate)
  md<-rbind(copy(ti$metadata[a]),copy(ne$metadata[b]));md[,compartment:=ifelse(bin=='inside','inside','near')]
  m<-cbind(ti$counts[,a,drop=FALSE],ne$counts[,b,drop=FALSE]);stopifnot(ncol(m)==nrow(md),all(colSums(m)>0))
  lc<-cpm(calcNormFactors(DGEList(m)),log=TRUE,prior.count=2)
  for(p in c('Proliferation13','Effector_common3')){
   gg<-if(p=='Proliferation13')prolif else eff;stopifnot(all(gg%in%rownames(lc)))
   xx<-lc[gg,,drop=FALSE];ss<-apply(xx,1,sd);stopifnot(all(ss>0));zz<-sweep(sweep(xx,1,rowMeans(xx),'-'),1,ss,'/')
   v<-copy(md);v[,`:=`(radius_um=rad,min_cells=gate,program=p,score=colMeans(zz))];vals[[length(vals)+1]]<-v
   gl<-as.data.table(as.table(xx));setnames(gl,c('gene','sample_id','logCPM'));gl[,`:=`(panel=pa,radius_um=rad,min_cells=gate,program=p)];genes[[length(genes)+1]]<-gl
  }
 }
 den<-fread(file.path(src,'ALL_CELL_DENOMINATORS.tsv'));tm<-fread(file.path(src,'T_CELL_SPATIAL_MEMBERSHIP.tsv'))
 tumor<-c('Ductal_tumor','Intestinal_like_tumor','PDAC_basal','PDAC_classical')
 core<-den[,.(total_cells=sum(cells),malignant_cells=sum(cells[annotation_final%in%tumor])),by=.(panel=panel_source,patient_id,core_id,group4)]
 core<-merge(core,adopt[panel==pa],by=c('panel','patient_id','group4'),all=FALSE)
 for(rad in c(50,100)){
  z<-tm[annotation_final=='CD8_T'&distance_zone!='inside',.(outside_CD8=.N,near_CD8=sum(is.finite(nearest_malignant_um)&nearest_malignant_um<=rad)),by=.(patient_id,core_id)]
  a<-merge(core,z,by=c('patient_id','core_id'),all.x=TRUE);a[is.na(outside_CD8),`:=`(outside_CD8=0L,near_CD8=0L)]
  a[,`:=`(radius_um=rad,target_available=malignant_cells>0)]
  a[malignant_cells==0,near_CD8:=NA_integer_];a[,near_fraction:=ifelse(malignant_cells>0&outside_CD8>0,near_CD8/outside_CD8,NA_real_)]
  access[[length(access)+1]]<-a
 }
 cf<-den[,.(all_cells=sum(cells),CAF_cells=sum(cells[annotation_final_lineage=='Stromal'&annotation_final%in%c('Fibroblast','apCAF','iCAF','myCAF')])),by=.(panel=panel_source,patient_id,group4,core_id,distance_zone)]
 # Use explicit CAF final labels; lineage strings are audited below, not assumed.
 cf<-den[,.(all_cells=sum(cells),CAF_cells=sum(cells[annotation_final%in%c('Fibroblast','apCAF','iCAF','myCAF')])),by=.(panel=panel_source,patient_id,group4,core_id,distance_zone)]
 cf[,CAF_fraction:=CAF_cells/all_cells];caf[[pa]]<-cf
 write(den[,.(cells=sum(cells)),by=.(annotation_final,annotation_final_lineage)],paste0('LABELS_',pa))
}
v<-rbindlist(vals);write(v,'JOINT_NORMALIZED_SCORES');write(rbindlist(genes),'JOINT_LOGCPM')
w<-dcast(v,panel+patient_id+group4+core_id+radius_um+min_cells+program~compartment,value.var='score');w<-w[is.finite(inside)&is.finite(near)];w[,delta:=near-inside];write(w,'CORE_STATE_PAIRS')
# Equal core per patient; preserve all core rows in source data.
p<-w[,.(inside=mean(inside),near=mean(near),delta=mean(delta),n_cores=.N),by=.(panel,patient_id,group4,radius_um,min_cells,program)]
p<-merge(p,adopt,by=c('panel','patient_id','group4'),all.x=TRUE);stopifnot(!anyNA(p$adopted_T_prolif));write(p,'PATIENT_STATE_PAIRS')
rho<-function(x,y)if(length(x)>=3&&sd(x)>0&&sd(y)>0)cor(x,y,method='spearman')else NA_real_
desc<-function(x,y){n<-length(x);r<-rho(x,y);ll<-sapply(seq_len(n),function(i)rho(x[-i],y[-i]));data.table(n=n,rho=r,loo_min=if(any(is.finite(ll)))min(ll,na.rm=TRUE)else NA_real_,loo_max=if(any(is.finite(ll)))max(ll,na.rm=TRUE)else NA_real_)}
stats<-list();pdiff<-list()
for(pa in c('2K','5K'))for(rad in c(50,100)){
 a<-p[panel==pa&radius_um==rad&min_cells==30&program=='Effector_common3'];x<-a$adopted_T_prolif;y<-a$near;n<-length(x);r<-rho(x,y)
 permutation<-replicate(19999,rho(x,sample(y)));pv<-(1+sum(abs(permutation)>=abs(r)-1e-12))/(length(permutation)+1)
 boot<-replicate(5000,{i<-sample.int(n,n,replace=TRUE);rho(x[i],y[i])});ci<-quantile(boot,c(.025,.975),na.rm=TRUE)
 st<-desc(x,y);st[,`:=`(panel=pa,radius_um=rad,p=pv,bootstrap_low=ci[1],bootstrap_high=ci[2])];stats[[length(stats)+1]]<-st
 dd<-a$delta;signs<-as.matrix(expand.grid(rep(list(c(-1,1)),n)));pv2<-mean(abs(drop(signs%*%dd)/n)>=abs(mean(dd))-1e-12)
 bd<-replicate(5000,mean(sample(dd,n,replace=TRUE)));ci2<-quantile(bd,c(.025,.975))
 pdiff[[length(pdiff)+1]]<-data.table(panel=pa,radius_um=rad,n=n,mean_delta=mean(dd),median_delta=median(dd),p=pv2,bootstrap_low=ci2[1],bootstrap_high=ci2[2],loo_min=min((sum(dd)-dd)/(n-1)),loo_max=max((sum(dd)-dd)/(n-1)))
}
st<-rbindlist(stats);st[,q:=p.adjust(p,'BH')];write(st,'PRIMARY_ASSOCIATION');pt<-rbindlist(pdiff);pt[,q:=p.adjust(p,'BH')];write(pt,'PAIRED_EFFECTOR_CONTRAST')
ss<-p[program=='Effector_common3',desc(adopted_T_prolif,near),by=.(panel,radius_um,min_cells)];write(ss,'CELL_GATE_SENSITIVITY')
fixed<-p[program=='Effector_common3'&min_cells==30,.(both_radii=uniqueN(radius_um)==2),by=.(panel,patient_id)][both_radii==TRUE]
fp<-merge(p[program=='Effector_common3'&min_cells==30],fixed[,.(panel,patient_id)],by=c('panel','patient_id'));write(fp,'FIXED_RADIUS_PATIENTS');write(fp[,desc(adopted_T_prolif,near),by=.(panel,radius_um)],'FIXED_RADIUS_ASSOCIATION')
cross<-p[program=='Effector_common3'&min_cells==30,.(n_panels=uniqueN(panel)),by=.(radius_um,patient_id)][n_panels==2];write(cross,'CROSS_PANEL_SHARED_PATIENTS')
write(p[program=='Effector_common3',.(n=uniqueN(patient_id)),by=.(panel,radius_um,min_cells,group4)],'STATE_DENOMINATORS')
ac<-rbindlist(access);write(ac,'ACCESS_ALL_CORES_INCLUDING_ZEROS')
ap<-ac[target_available==TRUE,.(outside_CD8=sum(outside_CD8),near_CD8=sum(near_CD8),near_fraction=if(any(is.finite(near_fraction)))mean(near_fraction,na.rm=TRUE)else NA_real_,adopted_T_prolif=first(adopted_T_prolif),n_cores=.N),by=.(panel,patient_id,group4,radius_um)]
write(ap,'ACCESS_PATIENTS');write(ap[,.(n=.N,n_zero_near=sum(near_CD8==0),n_below30=sum(near_CD8<30),median_near=as.numeric(median(near_CD8)),median_fraction=median(near_fraction,na.rm=TRUE)),by=.(panel,radius_um,group4)],'ACCESS_GROUP_DESCRIPTIVE')
write(ap[is.finite(near_fraction),desc(adopted_T_prolif,near_fraction),by=.(panel,radius_um)],'ACCESS_ASSOCIATION_DESCRIPTIVE')
cf<-rbindlist(caf);write(cf,'CAF_ALL_CELL_FRACTIONS');cp<-cf[,.(CAF_fraction=mean(CAF_fraction)),by=.(panel,patient_id,distance_zone)]
cw<-dcast(cp,panel+patient_id~distance_zone,value.var='CAF_fraction');cw<-cw[is.finite(inside)&is.finite(distal)];cw[,delta:=inside-distal];write(cw,'CAF_FRACTION_PAIRS')
write(cw[,.(n=.N,mean_inside=mean(inside),mean_distal=mean(distal),mean_delta=mean(delta)),by=panel],'CAF_FRACTION_SUMMARY')
inputs<-list.files(file.path(base,'source'),recursive=TRUE,full.names=TRUE);write(data.table(file=inputs,md5=unname(tools::md5sum(inputs))),'INPUT_MANIFEST')
writeLines(capture.output(sessionInfo()),file.path(out,'SESSION_INFO.txt'));writeLines('COMPLETE_CLOSURE_ANALYSIS',file.path(out,'STATUS.txt'));print(st);print(pt)

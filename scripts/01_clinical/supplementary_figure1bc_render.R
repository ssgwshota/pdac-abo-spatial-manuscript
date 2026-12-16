# Supplementary Figure 1b,c: forest displays at 12, 24, 36 and 60 months.
# Input: CURVE_COMPARISON.tsv written by
# supplementary_figure1c_time_varying_treatment_sensitivity.R.
#
# Usage: SUPPFIG1_OUT=<output_root> Rscript supplementary_figure1bc_render.R
library(ggplot2)
library(gridExtra)
out <- file.path(Sys.getenv('SUPPFIG1_OUT'),'SuppFig1BC')
stopifnot(!dir.exists(out));dir.create(out,recursive=TRUE)
d<-read.delim(file.path(Sys.getenv('SUPPFIG1_OUT'),'TV_treatment_sensitivity','CURVE_COMPARISON.tsv'))
for(panel in c('B','C')){
 key<-if(panel=='B')'Original: constant treatment main effect' else 'Sensitivity: time-varying treatment main effect'
 s<-d[d$model==key & d$time_months %in% c(12,24,36,60),]
 stopifnot(nrow(s)==4);s<-s[order(s$time_months),];s$y<-4:1
 th<-theme_classic(base_size=12)+theme(plot.margin=margin(8,6,8,6),axis.title=element_text(size=11))
 forest<-ggplot(s,aes(HR,y))+geom_vline(xintercept=1,linetype='dashed',colour='#888888',linewidth=.5)+geom_segment(aes(x=CI95_lower,xend=CI95_upper,yend=y),colour='#333333',linewidth=.8)+geom_point(shape=18,size=3.5,colour='#333333')+scale_x_log10(limits=c(.1,2.3),breaks=c(.1,.25,.5,1,2),labels=c('0.1','0.25','0.5','1','2'))+scale_y_continuous(limits=c(.5,4.8),breaks=4:1,labels=paste(s$time_months,'months'),expand=c(0,0))+labs(x='Ratio of hazard ratios (log scale)',y=NULL)+th
 tab<-ggplot(s,aes(1,y))+geom_text(aes(label=sprintf('%.2f (%.2f-%.2f)',HR,CI95_lower,CI95_upper)),size=3.7)+annotate('text',x=1,y=4.55,label='RHR (95% CI)',fontface='bold',size=3.7)+scale_y_continuous(limits=c(.5,4.8),expand=c(0,0))+scale_x_continuous(limits=c(0,2))+theme_void()+theme(plot.margin=margin(8,6,8,6))
 g1<-ggplotGrob(forest);g2<-ggplotGrob(tab);hh<-grid::unit.pmax(g1$heights,g2$heights);g1$heights<-hh;g2$heights<-hh
 heading<-grid::textGrob(paste0(tolower(panel),'  ABO association across treatment contexts\n',if(panel=='B')'Treatment main effect: constant' else 'Treatment main effect: time-varying'),x=.02,hjust=0,gp=grid::gpar(fontsize=13,fontface='bold',lineheight=1.3))
 footer<-grid::textGrob('RHR: HR for Non-O vs O in NAT / that in SFT.\nPointwise 95% CI at selected times; n = 395, deaths = 205.',x=.02,hjust=0,gp=grid::gpar(fontsize=9,lineheight=1.25))
 p<-arrangeGrob(g1,g2,ncol=2,widths=c(2.3,1),top=heading,bottom=footer,padding=grid::unit(1,'line'))
 ggsave(file.path(out,paste0('SuppFig_1',panel,'.pdf')),p,width=7,height=6,device=pdf,useDingbats=FALSE)
 saveRDS(p,file.path(out,paste0('SuppFig_1',panel,'_grob.rds')))
 write.table(s,file.path(out,paste0('SuppFig_1',panel,'_source_data.tsv')),sep='\t',quote=FALSE,row.names=FALSE)
}
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))

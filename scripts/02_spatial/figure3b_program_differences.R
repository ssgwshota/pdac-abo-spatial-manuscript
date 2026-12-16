library(data.table)
library(ggplot2)
out <- 'outputs/figure3_rebuild/Figure3B_publication_v1'
dir.create(out, recursive=TRUE, showWarnings=FALSE)
d <- fread('outputs/figure3_rebuild/Figure3B_review_v2/SOURCE_DATA.tsv')
ord <- c('TLS_6_indicator','TLS_12_chemokine','Tfh_8','PRJ2_GCB','PRJ2_FDC','PRJ2_LAMP3DC')
labels <- c('TLS 6-marker','12-chemokine TLS','Tfh-8','GC B cell','FDC','LAMP3 DC')
d[, program := factor(labels[match(signature_id,ord)], levels=rev(labels))]
d[, patient := factor(patient_id_project, levels=sort(unique(patient_id_project)))]
d[, panel := factor(panel, levels=c('2K','5K'))]
stopifnot(nrow(d)==132, !anyDuplicated(d[,.(panel,signature_id,patient_id_project)]),
          all(d$n_eligible_cores==1), all(is.finite(d$paired_difference)),
          max(abs(d$paired_difference-(d$mean_inside-d$mean_same_core_nonTLS)))<1e-8)
lim <- ceiling(max(abs(d$paired_difference))*10)/10
p <- ggplot(d,aes(patient,program,fill=paired_difference,size=abs(paired_difference))) +
  geom_point(shape=21,stroke=.35,colour='grey50') + facet_grid(panel~.) +
  scale_x_discrete(drop=FALSE) +
  scale_fill_gradient2(low='#762A83',mid='white',high='#B8860B',midpoint=0,
                       limits=c(-lim,lim),name='Paired score\ndifference') +
  scale_size_area(max_size=9,name='Absolute paired\nscore difference') +
  labs(title='b',subtitle='TLS-region scores relative to the remainder of the same core',
       x='Patient',y=NULL,caption='Blank positions indicate unavailable comparisons.') +
  theme_minimal(base_size=11) +
  theme(panel.grid.minor=element_blank(),panel.grid.major=element_line(colour='grey94',linewidth=.3),
        axis.text.x=element_text(angle=55,hjust=1),strip.text=element_text(face='bold'),
        panel.spacing=grid::unit(.8,'cm'),plot.title=element_text(face='bold',size=16),
        plot.caption=element_text(size=9,hjust=0),plot.margin=margin(12,14,12,12))
if(any(d$paired_difference==0)) p <- p + geom_point(data=d[paired_difference==0],
  aes(patient,program),inherit.aes=FALSE,shape=21,fill='white',colour='grey50',size=1.5)
ggsave(file.path(out,'Figure3b.pdf'),p,device=pdf,useDingbats=FALSE,width=11,height=6.8)
ggsave(file.path(out,'Figure3b.png'),p,width=11,height=6.8,dpi=180)
fwrite(d,file.path(out,'SOURCE_DATA.tsv'),sep='\t')
s <- fread('outputs/figure3_rebuild/Figure3B_review_v2/SOURCE_STATISTICS.tsv')
fwrite(s,file.path(out,'SOURCE_STATISTICS.tsv'),sep='\t')
writeLines(capture.output(sessionInfo()),file.path(out,'SESSION_INFO.txt'))

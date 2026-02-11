library(ggplot2)
library(ggview)



setwd('/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/07.ExpressionProfileChangeTarget/')
dfin = read.csv('z01.PcauClusterPtetClusterRateAmount.tsv',sep = '\t')

head(dfin)

dfin$PtetCluster = factor(dfin$PtetCluster,levels = c('none','Early peak',
                                                      'Intermediate peak',
                                                      'Late peak',
                                                      'Late induction',
                                                      'Early repression',
                                                      'Late repression'))

pdf('zz04.PcauGeneChangeToPtetClusterGeneNumberRation.pdf',width = 7,height = 10)
ggplot(dfin,aes(PtetCluster,Amount,fill=Rate))+
  geom_col()+facet_wrap(~PcauCluster,ncol=2,scale='free_y')+
  labs(x='P. tetraurelia cluster',y='Gene number')+
  theme(axis.text.x = element_text(size = 15,angle = 90,vjust = 1,hjust = 1),
        axis.text.y = element_text(size = 15),
        strip.text = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 15),
        axis.title = element_text(size = 20),
        legend.position = 'top')
dev.off()

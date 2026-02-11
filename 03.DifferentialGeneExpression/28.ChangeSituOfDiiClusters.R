library(ggplot2)
library(ggsci)
library(ggview)

setwd('F:/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/06.ExpressionProfileChangeSituOnClusterLevel//')

dfin = read.csv('z01.PcauGeneSituAndPtetGene.tsv',sep = '\t')



dfcountedAll = data.frame('PcauCluster' = c(),
                       'Situ'=c(),
                       'Amount'=c(),
                       'Percentage'=c())
for (pcaucluster in unique(dfin$PcauCluster)){
  df = dfin[dfin$PcauCluster==pcaucluster,]
  dfcounted = as.data.frame(table(df$Situ))
  dfcounted$Percentage = dfcounted$Freq / (sum(dfcounted$Freq))
  dfcounted$PcauCluster = rep(pcaucluster,n=length(dfcounted))
  colnames(dfcounted) = c('Situ','Frequency','Percentage','PcauCluster')
  dfcountedAll = rbind(dfcountedAll,dfcounted)
  
}

pdf('z02.ChangedSituOnEveryCluster.pdf',width = 5.5,height = 2.5)
ggplot(dfcountedAll[dfcountedAll$PcauCluster !='IDC6',],aes(PcauCluster,100*Percentage,fill=Situ))+
  geom_col(width=0.6)+
  scale_fill_manual(values = c('Kept'='#236E9F',
                               'SpeciesSpecific'='#B3713E',
                               'All Changed'='#942D49'))+
  scale_y_continuous(expand=c(0,0))+
  theme_classic()+
  theme(legend.position = 'top',
        legend.key.height = unit(0.2,'cm'),
        axis.text.x = element_text(size = 15,angle = 30,vjust = 1,hjust = 1),
        legend.text = element_text(size = 15),
        axis.text.y = element_text(size = 15),
        axis.title = element_text(size = 20),
        legend.title = element_blank())+
  labs(x='P. caudatum expression profile',y='Percentage (%)')
  dev.off()

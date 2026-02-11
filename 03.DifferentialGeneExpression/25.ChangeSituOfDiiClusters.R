library(ggplot2)
library(ggsci)
library(ggview)

setwd('F:/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/05.ChangeSituOnInducedAndRepressedLevel/')

dfin = read.csv('z01.PcauGeneSituAndPtetGene.tsv',sep = '\t')

  
dfinMerged = dfin
dfinMerged$PcauCluster[dfinMerged$PcauCluster %in% c("IDC1",
                                                     "IDC2",
                                                     'IDC3',
                                                      'IDC4',
                                                     'IDC5')] <- "Induced"
dfinMerged$PcauCluster[dfinMerged$PcauCluster %in% c("RPC1",
                                                     "RPC2",
                                                     'RPC3',
                                                     'RPC4')] <- "Repressed"


dfcountedAll = data.frame('PcauCluster' = c(),
                       'Situ'=c(),
                       'Amount'=c(),
                       'Percentage'=c())
for (pcaucluster in unique(dfinMerged$PcauCluster)){
  df = dfinMerged[dfinMerged$PcauCluster==pcaucluster,]
  dfcounted = as.data.frame(table(df$Situ))
  dfcounted$Percentage = dfcounted$Freq / (sum(dfcounted$Freq))
  dfcounted$PcauCluster = rep(pcaucluster,n=length(dfcounted))
  colnames(dfcounted) = c('Situ','Frequency','Percentage','PcauCluster')
  dfcountedAll = rbind(dfcountedAll,dfcounted)
  
}


pdf('zz01.ChagenSituOnInducedAndRepressdLevel.pdf',width = 5,height = 5)
ggplot(dfcountedAll, aes(x = "", y = Percentage, fill = Situ)) +
  geom_bar(stat = "identity", width = 1) +
  coord_polar(theta = "y") +
  theme_void() +
  scale_fill_manual(values = c('Kept'='#236E9F',
                               'SpeciesSpecific'='#B3713E',
                               'All Changed'='#942D49'))+
  facet_wrap(~PcauCluster,ncol = 2)+
  theme(legend.position = "top",
        strip.text = element_text(size = 15),
        legend.text = element_text(size = 15),
        legend.title = element_text(size = 20))
dev.off()

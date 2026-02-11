setwd('F:/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/03.HierarchicalClustering/01.Induced/05.HighesTPMofGenesInIDC123456/')

dfcluster = read.csv('../01.Cluster/z01.InducedGeneDEtypeClusterMaxLFCCounts.tsv',sep = '\t')
head(dfcluster)


dfcluster$HighestTPM <- apply(dfcluster[, -c(1,2,3,4)], 1, max, na.rm = TRUE)
head(dfcluster)

dfcluster$LowestTPM <- apply(dfcluster[, -c(1,2,3,4)], 1, min, na.rm = TRUE)
head(dfcluster)

dfcluster$MeanTPM <- apply(dfcluster[, -c(1,2,3,4)], 1, mean, na.rm = TRUE)
head(dfcluster)

dfcluster$LowestTPM <- apply(dfcluster[, -c(1,2,3,4)], 1, min, na.rm = TRUE)
head(dfcluster)

dfclusterSon = dfcluster[,c('Gene','clustered_id','HighestTPM','LowestTPM','MeanTPM')]
head(dfclusterSon)

library(ggplot2)
library(ggpubr)
library(ggview)
library(patchwork)

pdf('zz01.HighestTPMbarplot.pdf',width = 2.5,height = 7.1)
ggplot(dfclusterSon,aes(HighestTPM,fill=clustered_id))+
  geom_histogram(binwidth = 0.2,color='white')+
  scale_fill_manual(values =c(
    IDC1 = "#4A7BB7",
    IDC2 = "#80B1D3", 
    IDC3 = "#FD8D3C",
    IDC4 = "#2E8B57", 
    IDC5 = "#B3CDE3", 
    IDC6 = "#8DD3C7"))+
  facet_wrap(~clustered_id,scale='free_y',ncol=1)+
  guides(fill='none')+
  scale_x_continuous(transform = 'log10')+
  scale_y_continuous(position = 'right')+
  theme_bw()+theme(axis.title = element_blank(),
                   strip.text = element_blank(),
                   axis.text = element_text(size = 15),
                   strip.background = element_blank())
dev.off()

pairs_list <- combn(unique(dfcluster$clustered_id), 2, simplify = FALSE)

psinifHigh = ggplot(dfclusterSon,aes(clustered_id,HighestTPM))+
  geom_violin()+geom_boxplot(width=0.3)+
  scale_y_continuous(transform = 'log10')+
  stat_compare_means(comparisons = pairs_list,label = 'p.signif')

ggplot(dfclusterSon,aes(LowestTPM))+
  geom_histogram(binwidth = 0.1,color='white')+
  facet_wrap(~clustered_id,scale='free_y',ncol=1)+
  scale_x_continuous(transform = 'log10')

psinifLow = ggplot(dfclusterSon,aes(clustered_id,LowestTPM))+
  geom_violin()+geom_boxplot(width=0.3)+
  scale_y_continuous(transform = 'log10')+
  stat_compare_means(comparisons = pairs_list,label = 'p.signif')


ggplot(dfclusterSon,aes(MeanTPM))+
  geom_histogram(binwidth = 0.1,color='white')+
  facet_wrap(~clustered_id,scale='free_y',ncol=1)+
  scale_x_continuous(transform = 'log10')

psinifMean = ggplot(dfclusterSon,aes(clustered_id,MeanTPM))+
  geom_violin()+geom_boxplot(width=0.3)+
  scale_y_continuous(transform = 'log10')+
  stat_compare_means(comparisons = pairs_list,label = 'p.signif')

pdf('zz02.SingifTestOfHigherstLowestMeanTPM.pdf',width = 10,height = 7.5)
psinifHigh+psinifLow+psinifMean
dev.off()

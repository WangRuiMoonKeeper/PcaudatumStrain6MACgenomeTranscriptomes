setwd('F:/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/02.ResolveCounts/')

library(reshape2)
library(ggplot2)
library(ggview)

dfin = read.csv('z02.DEtypeMaxLFCallAveragedTPMNoWaved.tsv',sep = '\t')
head(dfin)


numeric_cols <- names(dfin)[4:ncol(dfin)]

dfin$medianTPM <- apply(dfin[, numeric_cols], 1, median, na.rm = TRUE)
head(dfin)

dfin$GeneTPMtype <- cut(dfin$medianTPM,
                   breaks = c(-Inf, 1, 400, Inf),
                   labels = c("Low", "Middle", "High"),
                   right = FALSE)

pdf('zz01.TPMdistributionOfDiffDEGenes.pdf',width = 7.5,height = 5)
ggplot(dfin[,c('GeneID','medianTPM','DEtype')],aes(x=DEtype,y=medianTPM+0.1,fill=DEtype))+
  geom_violin()+geom_boxplot(width=0.2,fill='white')+
  scale_y_continuous(transform = 'log10')+
  geom_hline(yintercept = c(1,400),linetype = 'dotted')+
  scale_fill_brewer(palette = 'Spectral')+
  labs(x='Gene DE type',y='TPM')+guides(fill='none')+
  theme_classic()+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 20))
dev.off()
  
dfinsubset = (dfin[,c('GeneID','DEtype','GeneTPMtype')])

freq_table <- table(dfinsubset$DEtype, dfinsubset$GeneTPMtype)
freq_table
row_prop <- prop.table(freq_table, margin = 1) * 100
row_prop



setwd('F:/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/02.ResolveCounts/')
library(clusterProfiler)
library(DOSE)
library(ggplot2)




gene2GO.background.full = read.csv('../03.HierarchicalClustering/01.Induced/02.GOenrich/z01.PcaudatumGODBNew.txt',sep = '\t',header = T)
bg.TERM_to_GENE<-gene2GO.background.full[,c(1,2)]
bg.TERM_to_Name<-gene2GO.background.full[,c(1,4)]


df_resultAll = data.frame()
for (TPMtype in c('High','Low')){
  result<-
    enricher(
      gene = unique(dfinsubset[dfinsubset$DEtype=='Non-DE' & dfinsubset$GeneTPMtype==TPMtype,]$GeneID),
      pvalueCutoff = 0.05,
      pAdjustMethod = "BH",
      minGSSize = 10,
      maxGSSize = 500,
      qvalueCutoff = 0.2,
      TERM2GENE=bg.TERM_to_GENE,
      TERM2NAME = bg.TERM_to_Name)
  df_result<-as.data.frame(result)
  df_result$GeneRatio = parse_ratio(df_result$GeneRatio)
  df_result$BgRatio = parse_ratio(df_result$BgRatio)
  df_result$RichFactor = df_result$GeneRatio/df_result$BgRatio
  df_result$TPMtype = TPMtype
  df_resultAll = rbind(df_resultAll,df_result)
  }


pdf('zz02.GOenrichmentOfNonDEGenes.pdf',width = 12,height = 12)
ggplot(df_resultAll,aes(RichFactor,Description,size = Count,color=p.adjust))+
  geom_point(alpha=0.5)+scale_size(range = c(1,10))+
  scale_color_gradient(high = 'red',low = '#005c7a')+
  theme_bw()+
  theme(axis.text = element_text(size = 15),
        legend.title = element_text(size = 20),
        legend.text = element_text(size = 20),
        strip.text = element_text(size = 15),
        axis.title = element_text(size = 20))+
  facet_wrap(~TPMtype,space = "free_y",scales = 'free')
dev.off()




















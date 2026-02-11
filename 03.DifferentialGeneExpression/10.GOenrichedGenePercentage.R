setwd('F:/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/02.ExtractDEgenes/05.GOenrichmentForDEgenes/')

dfenrich = read.csv('z01.GOFunctionEnrichmentBP.tsv',sep = '\t')
Enriched_genes <- unlist(strsplit(dfenrich$geneID, "/"))

colnames(dfenrich)

dfDEtype = read.csv('../01.DEgenesAmount/z01.GeneDEtypeInEveryTime.tsv',
                        sep='\t')
head(dfDEtype)

dfGeneGO = read.csv('../../03.HierarchicalClustering/01.Induced/02.GOenrich/Pcaudatum.GeneIDandOG.tsv',
                    sep = '\t')
head(dfGeneGO)

dfresultAll = data.frame()
for (DEtype in c('Induced','Repressed')){
  for (TimePoint in unique(dfDEtype$TimePoint)){
    dfDEtype_TimePoint = dfDEtype[dfDEtype$TimePoint == TimePoint &
                                    dfDEtype$DEtype == DEtype,]
    dfDEtype_TimePoint_GO = dfDEtype_TimePoint[dfDEtype_TimePoint$GeneID %in% dfGeneGO$GeneID,]
    dfDEtype_TimePoint_GOenriched = dfDEtype_TimePoint[dfDEtype_TimePoint$GeneID %in% Enriched_genes,]
    dfresult = data.frame('DEtype'=DEtype,
                          'TimePoint'=TimePoint,
                          'AllGeneAmount'=length(dfDEtype_TimePoint$GeneID),
                          'GOannotatedGeneAmount'=length(dfDEtype_TimePoint_GO$GeneID),
                          'GOenrichedGeneAmount'=length(dfDEtype_TimePoint_GOenriched$GeneID))
    dfresultAll = rbind(dfresultAll,dfresult)
  }
}
head(dfresultAll)
dfresultAll$NoGOannotation = dfresultAll$AllGeneAmount - dfresultAll$GOannotatedGeneAmount
dfresultAll$GOannotatedNoenrich = dfresultAll$GOannotatedGeneAmount - dfresultAll$GOenrichedGeneAmount

dfggplot = dfresultAll[,-4]

library(reshape2)
dfggplotlong = melt(dfggplot,id.vars = c('DEtype','TimePoint','AllGeneAmount'),
                    variable.name = 'Type',value.name = 'Amount')
head(dfggplotlong)

dfggplotlong$Type = factor(dfggplotlong$Type,
                           levels = rev(c('NoGOannotation',
                                      'GOannotatedNoenrich',
                                      'GOenrichedGeneAmount')))

library(ggplot2)
library(ggsci)
library(ggview)

dfggplotlong$TimePoint = factor(dfggplotlong$TimePoint,
                                levels = c('Time4h','Time10h','Time12h','Time13h','Time14h','Time15h',
                                                                           'Time16h','Time17h','Time18h','Time23h',
                                                                           'Time48h','Time72h','Time96h','Time120h'))

pdf('zz02.GOenrichedGenePercentage.pdf',width = 7,height = 4.5)
ggplot(dfggplotlong,aes(TimePoint,100*Amount/AllGeneAmount,fill=Type))+
  geom_col(width=0.8)+facet_wrap(~DEtype,ncol=1)+
  scale_fill_uchicago()+
  labs(y='Percentage (%)',x='Time point')+
  theme(axis.text=element_text(size = 15),
        axis.text.x = element_text(angle = 20,vjust = 1,hjust = 1),
        legend.text = element_text(size = 15),
        legend.position = 'top',
        strip.background = element_blank(),
        strip.text = element_text(size = 15),
        axis.title = element_text(size = 20))
dev.off()

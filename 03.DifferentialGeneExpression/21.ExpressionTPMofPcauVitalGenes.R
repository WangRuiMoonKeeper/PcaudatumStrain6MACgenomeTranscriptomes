library(reshape2)
library(ggplot2)
library(ggalt)
library(egg)
library(ggview)

setwd('/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/04.PtetAndPcauPublishedGenes/01.PublishedGeneMyTime/')

dfTPM = read.csv('/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/02.ResolveCounts/z02.DEtypeMaxLFCallAveragedTPMNoWaved.tsv',sep = '\t') 
dfGeneName = read.csv('../z01.ExtractPcauPtetGeneExpressionWRedited.tsv',sep='\t')[,c(1,2)]


selectedGene = c("PGM" ,"PGML1","PGML2","PGML3",
                 "DCL2" ,"DCL3" ,"DCL5" ,"NOWA",
                 "PTIWI09","PTIWI10","EZL1","EZL3",
                 "PtCAF-1" ,'Eed','Suz12',"Ku80", 
                 'GTSF1',"SPT5m","TFIIS",'SPO11',
                 'Spt16.1','LIG4','EMA1','DIE5')

dfGeneNameselected = dfGeneName[dfGeneName$GeneName %in% selectedGene & 
                                  dfGeneName$GeneNum %in% dfTPM$GeneID,]

dfTPMselected = dfTPM[dfTPM$GeneID %in% dfGeneNameselected$GeneNum,][,c(3:18)]


dfggplot = merge(dfTPMselected,dfGeneNameselected,by.x = 'GeneID',by.y = 'GeneNum')
dfggplot = unique(dfggplot)

dfggplotlong = melt(dfggplot,id.vars = c('GeneID','GeneName'),variable.name = 'Time',value.name = 'TPM')
head(dfggplotlong)

dfggplotlong$GeneName = factor(dfggplotlong$GeneName,levels = selectedGene)

pdf('z01.TPMofPtetPublishedPcauGenes.pdf',width = 10,height = 10)
ggplot(dfggplotlong)+
  geom_bar(aes(Time,TPM),alpha=0.75,color='white',fill='#5963aa',
           stat = 'identity')+
  facet_wrap(~GeneName,ncol = 4,scales = 'free_y')+
  geom_xspline(data = dfggplotlong,aes(Time,TPM,group=GeneID),
               spline_shape = -0.5)+
  theme_article()+
  guides(color='none')+
  theme(axis.text = element_text(colour = '#4D4D4D'),
        legend.position = 'top',
        axis.text.x = element_text(angle = 30,vjust = 1,size = 5,
                                   hjust = 1,colour = '#4D4D4D'))
dev.off()

library(ggplot2)
library(reshape2)
library(egg)
library(ggalt)

setwd('/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/04.PtetAndPcauPublishedGenes/')

dfin = read.csv('z01.ExtractPcauPtetGeneExpressionWRedited.tsv',sep = '\t')
dfin$Time = factor(dfin$Time,levels = c('VEG','MEI','FRG','DEV1','DEV2/3',
                                        'DEV4'))

dfin$GeneName = factor(dfin$GeneName,levels = c("PGM" ,"PGML1","PGML2","PGML3",
                                                "DCL2" ,"DCL3" ,"DCL5" ,"NOWA",
                                                "PTIWI09","PTIWI10","EZL1","EZL3",
                                                "PtCAF-1" ,'Eed','Suz12',"Ku80", 
                                                'GTSF1',"SPT5m","TFIIS",'SPO11',
                                                'Spt16.1','LIG4','EMA1','DIE5',
                                                "SPT5v",
                                                'Spt16.2','Spt4m','Spt4v',
                                                'MSH5','MSH4',
                                               'SMC4','DevPF','ISWI'))

selectedGene = c("PGM" ,"PGML1","PGML2","PGML3",
                 "DCL2" ,"DCL3" ,"DCL5" ,"NOWA",
                 "PTIWI09","PTIWI10","EZL1","EZL3",
                 "PtCAF-1" ,'Eed','Suz12',"Ku80", 
                 'GTSF1',"SPT5m","TFIIS",'SPO11',
                 'Spt16.1','LIG4','EMA1','DIE5')


#pdf('z01.ExpressionModelOfPtetPcauGenes.pdf',width = 10,height = 15)
pdf('z01.ExpressionModelOfPtetPcauGenesMultiGene1Pic.pdf',width = 10,height = 10)
ggplot(dfin[dfin$GeneName %in% selectedGene,])+
  geom_bar(aes(Time,NormalizedCounts,fill=Species),alpha=0.75,color='white',
           stat = 'identity',position = 'dodge')+
  facet_wrap(~GeneName,ncol = 4)+
  geom_xspline(aes(Time,NormalizedCounts,color=Species,group=GeneNum),
               spline_shape = -0.5)+
  scale_fill_manual(values = c('P. caudatum'='#5963aa',
                               'P. tetraurelia'='#d8e35a',
                               'P. tetraurelia-1'='#d8e35a',
                               'P. tetraurelia-2'='#e2bd78',
                               'P. tetraurelia-3'='#c0c1c1'))+
  scale_color_manual(values = c('P. caudatum'='#5963aa',
                                'P. tetraurelia'='#d8e35a',
                                'P. tetraurelia-1'='#d8e35a',
                                'P. tetraurelia-2'='#e2bd78',
                                'P. tetraurelia-3'='#c0c1c1'))+
  labs(x='Tranversed time point',y='Tranversed expression level')+
  theme_article()+
  scale_y_continuous(breaks = c(0,0.5,1),expand = c(0,0),limits = c(0,1.2))+
  guides(color='none')+
  theme(axis.text = element_text(colour = '#4D4D4D'),
        legend.position = 'top',
        axis.text.x = element_text(angle = 30,vjust = 1,
                                   hjust = 1,colour = '#4D4D4D'))
dev.off()


setwd('/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/03.HierarchicalClustering/01.Induced/02.GOenrich/')

library(ggplot2)
dfin = read.csv('z01.GOFunctionEnrichment.tsv',sep = '\t')


#pdf('z03.GOenrichment.pdf',width = 6,height = 8)
pdf('z03.GOenrichmentIDC1256.pdf',width = 20,height = 20)
ggplot(dfin[dfin$Class %in% c('IDC1','IDC2','IDC5','IDC6'),],aes(RichFactor,Description))+
  geom_point(aes(size=Count,color=p.adjust))+
  scale_size(range = c(0.2,10))+
  scale_color_gradient(high = 'red',low = '#005c7a')+
  scale_y_discrete(position = "right")+
  facet_wrap(~Class,ncol = 1,scales = 'free_y',space = 'free_y')+
  theme_bw()+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 15),
        legend.key.height = unit(0.75,'cm'),
        legend.background = element_blank(),
        strip.text = element_text(size = 15),
        legend.title = element_blank())
dev.off()

pdf('z03.GOenrichmentIDC4.pdf',width = 10,height = 20)
ggplot(dfin[dfin$Class %in% c('IDC4'),],aes(RichFactor,Description))+
  geom_point(aes(size=Count,color=p.adjust))+
  scale_size(range = c(0.2,10))+
  scale_color_gradient(high = 'red',low = '#005c7a')+
  scale_y_discrete(position = "right")+
  facet_wrap(~Class,ncol = 1,scales = 'free_y',space = 'free_y')+
  theme_bw()+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 15),
        legend.key.height = unit(0.75,'cm'),
        legend.background = element_blank(),
        strip.text = element_text(size = 15),
        legend.title = element_blank())
dev.off()

pdf('z03.GOenrichmentIDC3.pdf',width = 10,height = 20)
ggplot(dfin[dfin$Class %in% c('IDC3'),],aes(RichFactor,Description))+
  geom_point(aes(size=Count,color=p.adjust))+
  scale_size(range = c(0.2,10))+
  scale_color_gradient(high = 'red',low = '#005c7a')+
  scale_y_discrete(position = "right")+
  facet_wrap(~Class,ncol = 1,scales = 'free_y',space = 'free_y')+
  theme_bw()+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 20),
        legend.text = element_text(size = 15),
        legend.key.height = unit(0.75,'cm'),
        legend.background = element_blank(),
        strip.text = element_text(size = 15),
        legend.title = element_blank())
dev.off()

library(ggplot2)
library(ggalluvial)
library(ggsci)
library(ggview)


setwd('/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/07.ExpressionProfileChangeTarget/')
dfin = read.csv('z02.PcauClusterPtetClusterTimeAmountPercentage.tsv',sep = '\t')


dfin$PtetCluster = factor(dfin$PtetCluster,levels = c('none','Early peak',
                                                      'Intermediate peak',
                                                      'Late peak',
                                                      'Late induction',
                                                      'Early repression',
                                                      'Late repression'))

#pdf('z01.PcauClusterPtetClusterTimePercentage.pdf',width = 12.5,height = 10)
pdf('z03.PcauClusterPtetClusterTimePercentage.pdf',width = 5.5,height = 3)
ggplot(dfin[dfin$PcauCluster != 'IDC6',],aes(PcauCluster,Percentage,fill=PtetCluster,
                stratum=PtetCluster,alluvium=PtetCluster))+
  geom_flow(curve_type = "linear", alpha=0.75)+
  geom_stratum(alpha=1, color=NA) +
  geom_alluvium(curve_type = "linear", fill=NA, color="#f4e2de")+
  scale_fill_cosmic()+
  scale_y_continuous(expand = c(0,0))+
  labs(x='P. caudatum expression cluster',y='Percentage (%)' )+
  theme_bw()+
  theme(legend.key.height = unit(0.25,'cm'),
        legend.title = element_blank(),
        axis.title = element_text(size = 20),
        axis.text = element_text(size = 15),
        axis.text.x = element_text(angle = 30,vjust = 1,hjust = 1),
        legend.text = element_text(size = 15),
        legend.position = 'top',
        legend.box = 'horizontal')
dev.off()  





  
library(dplyr)
library(networkD3)
library(webshot)
dfin = read.csv('z01.PcauClusterPtetClusterRateAmount.tsv',sep = '\t')
dfin$Rate = factor(dfin$Rate,levels = c('0<Rate<=0.3','0.3<Rate<=0.6',
                                        '0.6<Rate<=1.0'))
dfin$PcauCluster = factor(dfin$PcauCluster,levels = c("IDC1", "IDC2", 
                                                      "IDC3", "IDC4", 
                                                      "IDC5",'IDC6',
                                                      'RPC1','RPC2',
                                                      'RPC3','RPC4'))
dfin$PtetCluster = factor(dfin$PtetCluster,levels = c('Early peak','Intermediate peak','Late peak','Late induction',
                                                      'Early repression','Late repression','none'))


df_summarized <- dfin %>%
  group_by(PcauCluster,PtetCluster) %>%
  summarize(sum_value = sum(Amount))
dfsankey  = df_summarized[order(df_summarized$PcauCluster,df_summarized$PtetCluster),]
dfsankey$IDsource = c(0,0,0,0,0,0,0,
                      1,1,1,1,1,1,1,
                      2,2,2,2,2,2,2,
                      3,3,3,3,3,3,3,
                      4,4,4,4,4,4,4,
                      5,5,5,5,5,5,5,
                      6,6,6,6,6,6,6,
                      7,7,7,7,7,7,7,
                      8,8,8,8,8,8,8,
                      9,9,9,9,9,9,9)
dfsankey$IDtarget = c(10,11,12,13,14,15,16,
                      10,11,12,13,14,15,16,
                      10,11,12,13,14,15,16,
                      10,11,12,13,14,15,16,
                      10,11,12,13,14,15,16,
                      10,11,12,13,14,15,16,
                      10,11,12,13,14,15,16,
                      10,11,12,13,14,15,16,
                      10,11,12,13,14,15,16,
                      10,11,12,13,14,15,16)
dfsankey$ColorLink = c('#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F',
                       '#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F',
                       '#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F',
                       '#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F',
                       '#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F',
                       '#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F',
                       '#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F',
                       '#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F',
                       '#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F',
                       '#FF4848','#E79900','#E7E900','#83CC00','#00A195',
                       '#006FB9','#00289F')
colnames(dfsankey) = c('Source','Target','value','SourceID','TargetID','ColorLink')


df_summarized2 <- dfin %>%
  group_by(PtetCluster,Rate) %>%
  summarize(sum_value = sum(Amount))
dfsankey2  = df_summarized2[order(df_summarized2$PtetCluster,
                                  df_summarized2$Rate),]
dfsankey2$IDsource = c(10,10,10,11,11,11,12,12,12,13,13,13,14,14,14,15,15,15,
                       16,16,16)
dfsankey2$IDtarget = c(17,18,19,
                       17,18,19,
                       17,18,19,
                       17,18,19,
                       17,18,19,
                       17,18,19,
                       17,18,19)
dfsankey2$ColorLink = c("#A0C25F","#FC6F5B","#1E6272",
                        "#A0C25F","#FC6F5B","#1E6272",
                        "#A0C25F","#FC6F5B","#1E6272",
                        "#A0C25F","#FC6F5B","#1E6272",
                        "#A0C25F","#FC6F5B","#1E6272",
                        "#A0C25F","#FC6F5B","#1E6272",
                        "#A0C25F","#FC6F5B","#1E6272")
colnames(dfsankey2) = c('Source','Target','value','SourceID','TargetID','ColorLink') 

dfsankeyfinal = rbind(dfsankey,dfsankey2)


dfnodes = data.frame(name = c("IDC1", "IDC2", "IDC3", "IDC4", "IDC5",'IDC6',
                              'RPC1','RPC2','RPC3','RPC4',
                 'Early peak','Intermediate peak','Late peak','Late induction',
                 'Early repression','Late repression','none',
                 '0<Rate<=0.3','0.3<Rate<=0.6',
                 '0.6<Rate<=1.0'))

dfnodes$ColorNodes = c('grey','grey','grey','grey','grey','grey',
                       'grey','grey','grey','grey',
                       '#FF4848','#E79900','#E7E900','#83CC00',
                       '#00A195','#006FB9','#00289F',
                       "#A0C25F","#FC6F5B","#1E6272")

color2project = paste(c(unique(dfsankeyfinal$ColorLink),unique(dfnodes$ColorNodes)),collapse = '","')
my_color <- paste0('d3.scaleOrdinal().domain(["',color2project,'"]).range(["',color2project,'"])')


sankey=sankeyNetwork(Links = dfsankeyfinal, Nodes = dfnodes,Source = "SourceID",
                       Target = "TargetID",Value = "value",colourScale = JS(my_color),iterations = 0,
                     NodeGroup = 'ColorNodes',LinkGroup = 'ColorLink',
                       NodeID = "name", units = "TWh",fontFamily ="Arial",
                       fontSize= 15, nodeWidth = 30,nodePadding=20)
saveNetwork(sankey,"z02.sankey.html")
webshot("z02.sankey.html" , "z02.sankey.pdf")
webshot("z02.sankey.html" , "z01.sankey.png")


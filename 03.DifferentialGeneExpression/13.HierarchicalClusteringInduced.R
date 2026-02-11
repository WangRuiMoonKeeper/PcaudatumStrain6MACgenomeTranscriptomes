library(gplots)
library(pheatmap)
library(reshape2)
library(ggplot2)
library(ggalt)
library(ggview)

setwd('/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/03.HierarchicalClustering/01.Induced/01.Cluster/')
dfin = read.csv('../../../02.ResolveCounts/z02.DEtypeMaxLFCallAveragedTPMNoWaved.tsv',sep = '\t',
                header = T,row.names = 'GeneID')
df1 = dfin[dfin$DEtyp=='Induced',][3:17]
m1 = as.matrix(df1)

rowcluster_result = hclust(as.dist((1-cor(t(m1), method="pearson"))),
                           method="ward.D2")

clustered_id = cutree(rowcluster_result,k=6)
dfclustered_id = as.data.frame(clustered_id)

dfclusternum_adjustnum = data.frame('clusternum'=c(1,2,3,4,5,6),
                                   'adjustnum'=c(1,3,2,4,5,6))
for (num in 1:6){
  dfclustered_id$clustered_id[dfclustered_id$clustered_id==num] = 
    paste('IDC',dfclusternum_adjustnum[num,]$adjustnum,sep = '')
}

dfincopy = dfin
dfincopy$Gene = row.names(dfincopy)
dfclustered_idcopy = dfclustered_id
dfclustered_idcopy$Gene = row.names(dfclustered_idcopy)
df_merged = merge(dfclustered_idcopy,dfincopy,by='Gene')
write.table(file = 'z01.InducedGeneDEtypeClusterMaxLFCCounts.tsv',
            df_merged,sep = '\t',row.names = F)

colnames(m1) = c('Vegetative','4h','10h','12h','13h','14h','15h','16h',
                 '17h','18h','23h','48h','72h','96h','120h')


manual_order = c(dfclustered_idcopy[dfclustered_idcopy$clustered_id=='IDC1',]$Gene,
                 dfclustered_idcopy[dfclustered_idcopy$clustered_id=='IDC2',]$Gene,
                 dfclustered_idcopy[dfclustered_idcopy$clustered_id=='IDC3',]$Gene,
                 dfclustered_idcopy[dfclustered_idcopy$clustered_id=='IDC4',]$Gene,
                 dfclustered_idcopy[dfclustered_idcopy$clustered_id=='IDC5',]$Gene,
                 dfclustered_idcopy[dfclustered_idcopy$clustered_id=='IDC6',]$Gene)
        
dend = reorder(as.dendrogram(rowcluster_result), 
               wts=order(match(manual_order, rownames(m1))),agglo.FUN = max)
row_cluster <- as.hclust(dend)

dftimetype = data.frame('Period' = c('Vegetative','Before crescent','Crescent',
                                     'Meiosis','Meiosis','Meiosis','Meiosis',
                                     'Synkaryon division',
                                     'Synkaryon division','Synkaryon division',
                                     'New Mac development','New Mac development',
                                     'New Mac development',
                                     'Cell fission','Cell fission'),
                        row.names = colnames(m1))
ann_colors = list(
  clustered_id = c(
    IDC1 = "#4A7BB7",
    IDC2 = "#80B1D3", 
    IDC3 = "#FD8D3C",
    IDC4 = "#2E8B57", 
    IDC5 = "#B3CDE3", 
    IDC6 = "#8DD3C7"),
                  Period = c('Vegetative' = 'grey','Before crescent'='#4A7BB7',
                             'Crescent' = '#80B1D3',
                             'Meiosis'='#FD8D3C','Synkaryon division'='#2E8B57',
                             'New Mac development'='#B3CDE3',
                             'Cell fission'='#8DD3C7'))


#pdf('z02.InducedPheatpmapcom.pdf',height = 12,width = 8)
png('z02.InducedPheatmap.png',height = 24,width = 24,units = 'cm',res = 1200)
pheatmap(m1,
         show_rownames = F,
         cluster_cols = F,
         cluster_rows = row_cluster,
         annotation_row = dfclustered_id,
         treeheight_row = 100,
         annotation_col = dftimetype,
         annotation_names_row = F,
         annotation_names_col = F,
         angle_col = 90,fontsize_col = 15,
         #legend = T,
         scale = 'row',
         annotation_colors = ann_colors,
         annotation_legend = F,
         show_colnames = T,gaps_row = 6,cutree_rows = 6,
         color = colorRampPalette(rev(c(
           "#AA0000",
           "#E25014",
           "#F19870",
           "#F8F6F7",
           "#7496EF",
           "#1451E7",
           "#331C85"
         )))(50))
dev.off()

dfinlfc = read.csv('../../../02.ResolveCounts/z03.DEtypeAndLFC.tsv',
                   sep = '\t',row.names = 'GeneID')
dfinlfc$Gene = rownames(dfinlfc)
dfclustered_id$Gene = rownames(dfclustered_id)
dfclusteridlfc = merge(dfinlfc,dfclustered_id,by='Gene')

summarySE <- function(data = NULL, measurevar, groupvars = NULL,
                      na.rm = FALSE, conf.interval = 0.95, .drop = TRUE) {
  library(plyr)
  
  length2 <- function(x, na.rm = FALSE) {
    if (na.rm)
      sum(!is.na(x)) else length(x)
  }
  
  datac <- ddply(data, groupvars, .drop = .drop, .fun = function(xx,
                                                                 col) {
    c(N = length2(xx[[col]], na.rm = na.rm),
      mean = mean(xx[[col]],na.rm = na.rm), sd = sd(xx[[col]], na.rm = na.rm))
  }, measurevar)
  
  datac <- rename(datac, c(mean = measurevar))
  
  datac$se <- datac$sd/sqrt(datac$N)  # Calculate standard error of the mean
  
  ciMult <- qt(conf.interval/2 + 0.5, datac$N - 1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}

dfwide = dfclusteridlfc[,-c(2,3)]
colnames(dfwide) = c('Gene','Vegetative','4h','10h','12h',
                     '13h','14h','15h','16h','17h','18h','23h','48h',
                     '72h','96h','120h','clustered_id')
dflong = melt(dfwide,id.vars = c('Gene','clustered_id'))
dfwc = summarySE(dflong,measurevar = 'value',
                 groupvars = c('variable','clustered_id'))
dfwc$clustered_id = factor(dfwc$clustered_id)

#pdf('z03.InducedAveragedLFCofEveryClusters.pdf',width = 3,height = 8)
pdf('z03.InducedAveragedLFC.pdf',width = 5,height = 7.5)
ggplot(dfwc,aes(variable,value,fill=clustered_id))+
  scale_fill_manual(values =c(
    IDC1 = "#4A7BB7",
    IDC2 = "#80B1D3", 
    IDC3 = "#FD8D3C",
    IDC4 = "#2E8B57", 
    IDC5 = "#B3CDE3", 
    IDC6 = "#8DD3C7"))+
  scale_color_manual(values = c(
    IDC1 = "#4A7BB7",
    IDC2 = "#80B1D3", 
    IDC3 = "#FD8D3C",
    IDC4 = "#2E8B57", 
    IDC5 = "#B3CDE3", 
    IDC6 = "#8DD3C7"))+
  geom_bar(stat='identity',width = 0.5)+
  geom_point(aes(color=clustered_id),size=1.5)+
  geom_line(aes(group=clustered_id),color='black',linewidth=0.5)+
  #geom_xspline(aes(group=clustered_id,color=clustered_id),
  #             spline_shape = -0.5)+
  geom_errorbar(aes(ymin = value -ci, ymax = value + ci), width = 0.5,linewidth=0.3)+
  egg::theme_article()+labs(x='Time',y='log2 fold change')+guides(fill='none',color='none')+
  facet_wrap(~clustered_id,nrow = 6)+
  geom_hline(aes(yintercept = 1),colour = "#FF0000", linetype = "dashed" )+
  scale_y_continuous(position = 'right')+
  theme(axis.title = element_blank(),
        axis.text.x  = element_text(angle = 90,colour = '#4D4D4D',size = 15),
        axis.text.y = element_text(colour = '#4D4D4D',size = 15),
        strip.text = element_blank())

dev.off()

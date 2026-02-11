library(tidyverse)
library(DESeq2)
library(tidyr)
library(ggplot2)
library(ggview)
library("RColorBrewer")
library(pheatmap)

setwd("/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/01.DEseq2/01.SampleClustering/")

#Constuct a data frame explain the infomation of every sample
dfsample= data.frame('sample'=c('vegetative_g1','vegetative_g2','vegetative_g3',
                                'vegetative_g4','vegetative_g5','vegetative_g6',
                                'Time4h_g1','Time4h_g2','Time4h_g3',
                                'Time10h_g1','Time10h_g2','Time10h_g3',
                                'Time12h_g1','Time12h_g2','Time12h_g3',
                                'Time13h_g1','Time13h_g2','Time13h_g3',
                                'Time14h_g1','Time14h_g2','Time14h_g3',
                                'Time15h_g1','Time15h_g2','Time15h_g3',
                                'Time16h_g1','Time16h_g2','Time16h_g3',
                                'Time17h_g1','Time17h_g2','Time17h_g3',
                                'Time18h_g1','Time18h_g2','Time18h_g3',
                                'Time23h_g1','Time23h_g2','Time23h_g3',
                                'Time48h_g1','Time48h_g2','Time48h_g3',
                                'Time72h_g1','Time72h_g2','Time72h_g3',
                                'Time96h_g1','Time96h_g2','Time96h_g3',
                                'Time120h_g1','Time120h_g2','Time120h_g3'))
dfanno <- separate(dfsample, sample, into = c("Time", "Group"), sep = "_")
rownames(dfanno) = dfsample$sample
dfanno$Time = as.factor(dfanno$Time)
dfanno$Group = as.factor(dfanno$Group)


#Read Featurecounts output file, desert useless rows 
dfin = read.csv("../z00.ZeroSolvedPcaudatum_conjungation.tsv",
                sep = '\t',
                skip = 1)

dfuseful = dfin[7:54]
rownames(dfuseful) =  dfin$Geneid
colnames(dfuseful) = dfsample$sample

matrix_useful = as.matrix(dfuseful)


#Deliever the matrix and information data frame to DESeq2 
ddspre = DESeqDataSetFromMatrix(countData = matrix_useful,
                                colData = dfanno,design = ~Time+Group)
ddspre$Time <- relevel(ddspre$Time, ref = "vegetative")
keep <- rowSums(counts(ddspre)) >= 100
ddsprefiltered <- ddspre[keep,]

#Pre treatment for DE analysis
dds = DESeq(ddsprefiltered)

library('RUVSeq')

res = results(dds)

set <- newSeqExpressionSet(counts(dds))
idx  <- rowSums(counts(set) > 5) >= 10
set  <- set[idx, ]
set <- betweenLaneNormalization(set, which="upper")
not.sig <- rownames(res)[which(res$pvalue > .05)]
empirical <- rownames(set)[ rownames(set) %in% not.sig ]
set <- RUVg(set, empirical, k=2)
pData(set)

par(mfrow = c(2, 1), mar = c(3,5,3,1))
for (i in 1:2) {
  stripchart(pData(set)[, i] ~ dds$Group, vertical = TRUE, main = paste0("W", i))
  abline(h = 0)
}

ddsruv <- dds
ddsruv$W1 <- set$W_1
ddsruv$W2 <- set$W_2
design(ddsruv) <- ~ W1 + W2 +Group

ddsruv = DESeq(ddsruv)


vsd <- vst(ddsruv, blind=F)
pcaData <- plotPCA(vsd, intgroup=c("Time"), returnData=TRUE,ntop=15000)
percentVar <- round(100 * attr(pcaData, "percentVar"))
pcaData$Time = factor(pcaData$Time,levels = c('vegetative', 
                                              'Time4h',
                                              'Time10h','Time12h', 
                                              'Time13h', 'Time14h', 
                                              'Time15h', 
                                              'Time16h', 'Time17h',
                                              'Time18h', 'Time23h', 
                                              'Time48h', 'Time72h', 
                                              'Time96h','Time120h'))

pdf('z01.PCAplot.pdf',width = 7,height = 5)
ggplot(pcaData, aes(PC1, PC2, color=Time))+
  scale_color_manual(values = c(
    'vegetative' = "#000000",
    'Time4h'     = "#E69F00",
    'Time10h'    = "#F0E442",
    'Time12h'    = "#56B4E9",
    'Time13h'    = "#009E73",
    'Time14h'    = "#0072B2",
    'Time15h'    = "#D55E00",
    'Time16h'    = "#CC79A7",
    'Time17h'    = "#999999",
    'Time18h'    = "#117733",
    'Time23h'    = "#332288",
    'Time48h'    = "#88CCEE",
    'Time72h'    = "#44AA99",
    'Time96h'    = "#DDCC77",
    'Time120h'   = "#AA4499"
  ))+
  geom_point(size=2,) +geom_line(aes(group=Time))+
  xlab(paste0("PC1: ",percentVar[1],"% variance")) +
  ylab(paste0("PC2: ",percentVar[2],"% variance")) + 
  theme_bw()+
  scale_x_continuous(limits = c(-125,125))+
  theme(axis.text = element_text(size = 15),
        axis.title = element_text(size = 20),
        legend.position = 'top',
        legend.title = element_blank(),
        legend.text = element_text(size = 15))
dev.off()

sampleDists <- dist(t(assay(vsd)))

sampleDistMatrix <- as.matrix(sampleDists)
rownames(sampleDistMatrix) <- paste(vsd$Time, vsd$Group,sep="-")
colnames(sampleDistMatrix) <- NULL
colors <- colorRampPalette( rev(brewer.pal(9,name = 'Blues')) )(255)
colors <- colorRampPalette(c("firebrick3","white","navy"))(255)

pdf('z02.SampleDistClustering.pdf',width = 7.5,height = 7)
pheatmap(sampleDistMatrix,
         clustering_distance_rows=sampleDists,
         clustering_distance_cols=sampleDists,
         clustering_method = 'average',
         col=colors)
dev.off()



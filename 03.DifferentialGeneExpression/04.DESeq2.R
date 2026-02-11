library(tidyverse)
library(DESeq2)
library(tidyr)
library(ggplot2)

setwd("/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/01.DEseq2/")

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
dfin = read.csv("z00.ZeroSolvedPcaudatum_conjungation.tsv",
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

dfdds <- as.data.frame(counts(dds, normalized=T))

#Extract Gene id and length from featurecounts output
geneid_efflen <- subset(dfin,select = c("Geneid","Length"))
colnames(geneid_efflen) <- c("geneid","efflen")  
geneid_efflen_fc <- geneid_efflen

###Get effect length of DEseq2 calculated genes
efflen <- geneid_efflen[match(rownames(dfdds),
                              geneid_efflen$geneid),
                        "efflen"]

#Calculate TPM
counts2TPM <- function(count=count, efflength=efflen){
  RPK <- count/(efflength/1000)       #Normalize the length of every gene
  PMSC_rpk <- sum(RPK)/1e6        #calculate all RPK in a sample
  RPK/PMSC_rpk                    
}  

dfTPM <- as.data.frame(apply(dfdds,2,counts2TPM))
write.table(dfTPM,'z02.TPM.tsv',sep = '\t')


#Build a loop to get log2 fold change of every group on control group, '
#n' and 'lsnames' is to assist to achieve the loop 
df_lfcs = data.frame('GeneID' = rownames(dds),'vegetative' = rep(0,length(dds)))
lsnames = list('GeneID','vegetative')

n=2
for (time  in c('Time4h','Time10h','Time12h','Time13h','Time14h','Time15h',
                'Time16h','Time17h','Time18h','Time23h',
                'Time48h','Time72h','Time96h','Time120h')){
  n = n+1
  lsnames[n] = time
  #Do differential expression analysis compared with control group
  res <- results(dds, contrast=c("Time",time,"vegetative"))
  df_lfcs$time = res$log2FoldChange
  pvalue = paste(time,'_pvalue',sep = '')
  n = n+1
  lsnames[n] =pvalue
  df_lfcs$pvalue = res$padj
  colnames(df_lfcs) = lsnames
}

#output result to csv file
write.table(df_lfcs,'z02.DEanalysis_Onvegetative_log2FCPvalue.tsv',row.names = F,sep = '\t')

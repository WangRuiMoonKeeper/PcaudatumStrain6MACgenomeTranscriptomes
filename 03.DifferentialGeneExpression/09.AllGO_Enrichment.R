library(clusterProfiler)
library(DOSE)
library(ggplot2)

setwd('/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/02.ExtractDEgenes/05.GOenrichmentForDEgenes/')


dfgenetype = read.csv('../01.DEgenesAmount/z01.GeneDEtypeInEveryTime.tsv',
                      sep = '\t')
head(dfgenetype)



gene2GO.background.full = read.csv('../../03.HierarchicalClustering/01.Induced/02.GOenrich/z01.PcaudatumGODB.txt',
                                   sep = '\t',header = T)
bg.TERM_to_GENE<-gene2GO.background.full[,c(1,2)]
bg.TERM_to_Name<-gene2GO.background.full[,c(1,4)]


name = 'Pcaudatum'
enriched.frame = data.frame()
for (DEtype in c('Induced','Expressed')){
  for (TimePoint in unique(dfgenetype$TimePoint)){
    for (i in c("MF","BP",'CC')){
      bg.TERM_to_GENE_i = gene2GO.background.full[gene2GO.background.full$Ontology==i,c(1,2)]
      target.genes.Type = dfgenetype[dfgenetype$DEtype==DEtype & dfgenetype$TimePoint==TimePoint,]$GeneID
      if(length(unique(target.genes.Type))>10){
        result<-
          enricher(
            gene = unique(target.genes.Type),
            pvalueCutoff = 0.05,
            pAdjustMethod = "BH",
            minGSSize = 10,
            maxGSSize = 500,
            qvalueCutoff = 0.2,
            TERM2GENE=bg.TERM_to_GENE_i,
            TERM2NAME = bg.TERM_to_Name
          )
        df_result<-as.data.frame(result)
        df_result$GeneRatio = parse_ratio(df_result$GeneRatio)
        df_result$BgRatio = parse_ratio(df_result$BgRatio)
        df_result$RichFactor = df_result$GeneRatio/df_result$BgRatio
        df_result$ontology = rep(i,nrow(df_result))
        df_result$Species = rep(name,nrow(df_result))
        df_result$Class = rep(DEtype,nrow(df_result))
        df_result$TimePoint  = rep(TimePoint,nrow(df_result))
        df_result = df_result[,c("Species",'Class',"ontology","ID","Description","GeneRatio","BgRatio",
                                 "pvalue","p.adjust","qvalue","Count","RichFactor","geneID",'TimePoint')]
        enriched.frame = rbind(enriched.frame,df_result)
      }
    }
  }
}
  
write.table(enriched.frame[enriched.frame$ontology=='BP',],file = 'z01.GOFunctionEnrichmentBP.tsv',sep = "\t",row.names = FALSE, quote = FALSE)



















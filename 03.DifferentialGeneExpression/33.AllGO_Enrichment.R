library(clusterProfiler)
library(DOSE)
library(ggplot2)

setwd('/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/08.GOenrichForDiffChangeGenes/')


dfgenetype = read.csv('../06.ExpressionProfileChangeSituOnClusterLevel/z01.PcauGeneSituAndPtetGene.tsv',
                      sep = '\t')[,c(1,2,3)]
head(dfgenetype)



gene2GO.background.full = read.csv('../03.HierarchicalClustering/01.Induced/02.GOenrich/z01.PcaudatumGODB.txt',
                                   sep = '\t',header = T)
bg.TERM_to_GENE<-gene2GO.background.full[,c(1,2)]
bg.TERM_to_Name<-gene2GO.background.full[,c(1,4)]
  
  
library(dplyr)
library(stringr)

# 计算Jaccard相似系数
jaccard_similarity <- function(set1, set2) {
  intersection <- length(intersect(set1, set2))
  union <- length(union(set1, set2))
  if (union == 0) return(0)
  return(intersection / union)
}

# 基于基因重叠的去冗余函数
reduce_go_by_gene_overlap <- function(go_df, similarity_threshold = 0.5, 
                                      keep_criterion = "p.adjust") {
  
  # 将geneID列转换为基因列表
  go_df <- go_df %>%
    mutate(gene_list = str_split(geneID, "/"))
  
  # 按显著性排序
  go_df <- go_df %>% arrange(!!sym(keep_criterion))
  
  to_remove <- c()
  
  # 比较每对GO条目
  for (i in 1:(nrow(go_df) - 1)) {
    if (i %in% to_remove) next
    
    genes_i <- go_df$gene_list[[i]]
    
    for (j in (i + 1):nrow(go_df)) {
      if (j %in% to_remove) next
      
      genes_j <- go_df$gene_list[[j]]
      
      # 计算Jaccard相似系数
      jaccard <- jaccard_similarity(genes_i, genes_j)
      
      if (jaccard > similarity_threshold) {
        to_remove <- c(to_remove, j)
        # 可以在这里记录哪些条目被合并了
        message(paste("条目", j, "(", go_df$Description[j], 
                      ") 与条目", i, "(", go_df$Description[i], 
                      ") 相似，Jaccard =", round(jaccard, 3)))
      }
    }
  }
  
  if (length(to_remove) > 0) {
    result <- go_df[-to_remove, ] %>% select(-gene_list)
  } else {
    result <- go_df %>% select(-gene_list)
  }
  
  message(paste("从", nrow(go_df), "个条目减少到", nrow(result), "个"))
  return(result)
}


name = 'Pcaudatum'
enriched.frame = data.frame()
for (Type in c("IDC1","IDC2","IDC3","IDC4","IDC5")){
  for (i in c("MF","BP",'CC')){
    for (changesitu in c('All Changed','Kept','SpeciesSpecific')){
      bg.TERM_to_GENE_i = gene2GO.background.full[gene2GO.background.full$Ontology==i,c(1,2)]
     target.genes.Type = dfgenetype[dfgenetype$PcauCluster==Type & dfgenetype$Situ==changesitu,]$PcauGene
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
      if (nrow(df_result)>1){
        df_result = reduce_go_by_gene_overlap(df_result, similarity_threshold = 0.6)}
      df_result$GeneRatio = parse_ratio(df_result$GeneRatio)
      df_result$BgRatio = parse_ratio(df_result$BgRatio)
      df_result$RichFactor = df_result$GeneRatio/df_result$BgRatio
      df_result$ontology = rep(i,nrow(df_result))
      df_result$Species = rep(name,nrow(df_result))
      df_result$Class = rep(Type,nrow(df_result))
      df_result$ChangeSitu  = rep(changesitu,nrow(df_result))
      df_result = df_result[,c("Species",'Class',"ontology","ID","Description","GeneRatio","BgRatio",
                               "pvalue","p.adjust","qvalue","Count","RichFactor","geneID",'ChangeSitu')]
      enriched.frame = rbind(enriched.frame,df_result)
    }
  }
}
}
  
write.table(enriched.frame,file = 'z01.GOFunctionEnrichment.tsv',sep = "\t",row.names = FALSE, quote = FALSE)



















setwd('F:/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/02.ExtractDEgenes/')

dfin = read.csv('z01.GeneDEtypeInEveryTime.tsv',sep = '\t')
head(dfin)

library(ggplot2)
library(ggview)

listmatrix = list()
for (DEtype in c('Induced','Repressed')){
  df = dfin[dfin$DEtype == DEtype,][,c(1,2)]
  timepoints = c('Time4h','Time10h','Time12h','Time13h','Time14h','Time15h',
                 'Time16h','Time17h','Time18h','Time23h',
                 'Time48h','Time72h','Time96h','Time120h')
  
  gene_lists <- lapply(timepoints, function(tp) {
    df$GeneID[df$TimePoint == tp]
  })
  
  names(gene_lists) <- timepoints
  
  n <- length(timepoints)
  shared_matrix <- matrix(0, nrow = n, ncol = n, 
                          dimnames = list(timepoints, timepoints))
  
  for(i in 1:n) {
    shared_matrix[i, i] <- length(gene_lists[[i]])
  }
  
  for(i in 1:n) {
    for(j in 1:n) {
      if(i < j) {  # 只计算上三角，避免重复计算
        shared_genes <- length(intersect(gene_lists[[i]], gene_lists[[j]]))
        shared_matrix[i, j] <- shared_genes
        shared_matrix[j, i] <- shared_genes  # 矩阵对称
      }
    }
  }
  listmatrix = append(listmatrix,list(shared_matrix,name=DEtype))
}

library(pheatmap)

pdf('zz02.SharedInducedgenesPheatmap.pdf',width = 6,height = 5)
pheatmap(listmatrix[[1]],cluster_rows = F,cluster_cols = F)
dev.off()

pdf('zz02.RepressedInducedgenesPheatmap.pdf',width = 6,height = 5)
pheatmap(listmatrix[[3]],cluster_rows = F,cluster_cols = F)
dev.off()



















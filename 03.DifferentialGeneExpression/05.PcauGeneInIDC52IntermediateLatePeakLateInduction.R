setwd('F:/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/07.ExpressionProfileChangeTarget/')

dfin = read.csv('z01.PcauGeneClusterPtetGenePcauClusterRate.tsv',sep = '\t')
head(dfin)

dfselected = dfin[dfin$PcauCluster == 'IDC5' & dfin$PtetCluster %in% 
                    c('Intermediate peak','Late peak','Late induction'),]

write.csv(file = 'z03.PcauGeneInIDC52IntermediateLatePeakLateInduction.csv',dfselected,row.names = F)

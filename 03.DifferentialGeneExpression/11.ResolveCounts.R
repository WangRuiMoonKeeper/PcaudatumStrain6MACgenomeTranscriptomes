summarySE <- function(data = NULL, measurevar, groupvars = NULL,
                      na.rm = FALSE, conf.interval = 0.95, .drop = TRUE) {
  library(plyr)

  length2 <- function(x, na.rm = FALSE) {
    if (na.rm)
      sum(!is.na(x)) else length(x)
  }

  datac <- ddply(data, groupvars, .drop = .drop, .fun = function(xx,
                                                                 col) {
    c(N = length2(xx[[col]], na.rm = na.rm), mean = mean(xx[[col]],
                                                         na.rm = na.rm), sd = sd(xx[[col]], na.rm = na.rm))
  }, measurevar)

  datac <- rename(datac, c(mean = measurevar))
  
  datac$se <- datac$sd/sqrt(datac$N)  # Calculate standard error of the mean

  ciMult <- qt(conf.interval/2 + 0.5, datac$N - 1)
  datac$ci <- datac$se * ciMult
  
  return(datac)
}

library(reshape2)
library(tidyr)
setwd("/03.分析结果文件/06.Pcaudatum_analysis/03.ConjungationGeneDE/02.ResolveCounts/")
dfin = read.csv('../01.DEseq2/z02.TPM.tsv',sep = '\t')
dfin$GeneID = row.names(dfin)
dflong = melt(dfin,id.vars = 'GeneID',value.name = 'TPM',
              variable.name = 'TimeGroup')
dflongsplit <- separate(dflong, TimeGroup, into = c("Time", "Group"), 
                        sep = "_")


dfwc = summarySE(dflongsplit,measurevar = 'TPM',groupvars = c('Time','GeneID'))
write.table(dfwc,'z01.CalculatedRawResults.tsv',row.names = F,sep = '\t')
                                                                                                                                                                                                                                                                                                                                                                       write.table(dfwc,'z02.AveragedNormalizedRawResult.tsv',row.names = F,sep = '\t')

dfsimply = data.frame('Time'=dfwc$Time,'GeneID'=dfwc$GeneID,'TPM'=dfwc$TPM)

dfsimply$Time = factor(dfsimply$Time,levels = c( "vegetative","Time4h","Time10h",
                                                 "Time12h",
                                                 "Time13h","Time14h",
                                                 "Time15h","Time16h","Time17h",
                                                 "Time18h","Time23h","Time48h",
                                                 "Time72h","Time96h",
                                                  "Time120h"))

dffinal = dcast(dfsimply,GeneID~Time,value.var = 'TPM')

write.table(dffinal,'z01.AveragedNormalizedTPM.tsv',row.names = F,sep = '\t')



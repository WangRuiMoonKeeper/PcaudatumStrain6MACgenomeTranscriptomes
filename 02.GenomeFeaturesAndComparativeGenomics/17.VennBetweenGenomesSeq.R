library(ggvenn)
setwd('/03.分析结果文件/06.Pcaudatum_analysis/02.GenomeCharacteristics/04.GenomeShareVenn/')

List = list('Genome2014' = seq(1,30),
            'GenomeUpdate' = seq(3,34))

pdf('z01.VennBetweenGenomesSeq.pdf',width = 5,height = 5)
ggvenn(List,auto_scale = T,show_percentage = F,fill_color = c('#FFAA00','#4685CE','red'),stroke_color = 'white')
dev.off()

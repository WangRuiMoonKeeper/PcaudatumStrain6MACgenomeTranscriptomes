library(RIdeogram)

setwd('F:/03.分析结果文件/06.Pcaudatum_analysis/01.GenomeCharacteristics/10.ChromosomeKaryotype/')



gene_density = GFFex(input='../../00.Annotation/02.LatestAnno/Pcaudatum.gff3',
                     karyotype = 'z01.Pcaudatum.fa_ComChrIncomChrIncomSeqLong2Short.tsv',
                     feature = 'mRNA',window = 5000)

ncRNA_labels = read.csv('z02.Pcaudatum.cmscan.gff.ncRNAlociAndFormat.tsv',sep = '\t',header = T)

karyotype = read.csv('z01.Pcaudatum.fa_ComChrIncomChrIncomSeqLong2Short.tsv',
                     sep = '\t',
                     header = T)
ideogram(karyotype = karyotype,
         overlaid = gene_density,
         label = ncRNA_labels,
         label_type = 'marker',
         
         width = 3000,
         output = 'Pcaudatum.chromosome_gene_ncRNA.svg')

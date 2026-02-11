dict_gene_siglfcs = {}
fin = open('../01.DEseq2/z02.DEanalysis_Onvegetative_log2FCPvalue.tsv'); lines = fin.readlines(); fin.close()
for line in lines[1:]:
    lsline = line.split('\t')
    gene = lsline[0]
    dict_gene_siglfcs[gene] = []
    for index,lfc in enumerate(lsline[2:]):
        if index%2 ==0:
            pvalue = eval(lsline[2:][index+1])
            if (abs(eval(lfc)) > 1) and (pvalue < 0.01):
                dict_gene_siglfcs[gene].append(eval(lfc))

fin = open('z01.AveragedNormalizedTPM.tsv'); lines = fin.readlines(); fin.close()
fout = open('z02.DEtypeMaxLFCallAveragedTPMNoWaved.tsv','w')
fout.write('DEtype\tMaxLFC\t'+lines[0])
for line in lines[1:]:
    lsline = line.strip().split('\t')
    gene = lsline[0]
    if dict_gene_siglfcs[gene] != []:
        sortedlfcs = sorted(dict_gene_siglfcs[gene],key=lambda x:x)
        if sortedlfcs[0]>0:
            detype = 'Induced'
            maxlfc = sortedlfcs[-1]
        elif sortedlfcs[-1]<0:
            detype = 'Repressed'
            maxlfc=sortedlfcs[0]
        elif (sortedlfcs[0]<0) and (sortedlfcs[-1]>0):
            if sortedlfcs[-1]>1:
                maxlfc=sortedlfcs[-1]
                detype = 'Induced'
            else:
                detype = 'Repressed'
                maxlfc=sortedlfcs[0]
            #if abs(sortedlfcs[0]) > abs(sortedlfcs[-1]):
             #   detype = 'Repressed'
              #  maxlfc = sortedlfcs[0]
            #else:
             #   detype = 'Induced'
              #  maxlfc = sortedlfcs[-1]
        fout.write('{}\t{}\t{}'.format(detype,maxlfc,line))
    else:
        fout.write('{}\t{}\t{}'.format('Non-DE','Non-DE',line))
fout.close()





import pandas

dict_name_pcaunumptetnum = {}
#fin = open('EditedPcauAndPtetGenes.tsv'); lines = fin.readlines(); fin.close()
fin = open('PcauAndPtetGenes.tsv'); lines = fin.readlines(); fin.close()
for line in lines[1:]:
    lsline = line.strip().split()
    name,pcaunum,ptetnums = lsline[0],lsline[1],lsline[2].split(',')
    dict_name_pcaunumptetnum[name] = (pcaunum,ptetnums)

dict_num_time_expression = {}
times = ['VEG','MEI','FRG','DEV1','DEV2/3','DEV4']
dfpcau = pandas.read_csv('PcauNormalizedToPtet.tsv',sep='\t',index_col = 'GeneID')
for rowname,row in dfpcau.iterrows():
    genename = rowname
    dict_num_time_expression[genename] = {}
    values = [0.1]
    for colname,value in row.items():
        if colname in times:
            values.append(value)
    for colname,value in row.items():
        if colname in times:
            dict_num_time_expression[genename][colname] = value/max(values)

dftet = pandas.read_csv('PtetGeneProfileReplaced.tsv',sep='\t',index_col = 'ID')
for rowname,row in dftet.iterrows():
    dict_num_time_expression[rowname] = {}
    values = [0.1]
    for colname,value in row.items():
        if colname in times:
            values.append(value)
    for colname,value in row.items():
        if colname in times:
            dict_num_time_expression[rowname][colname] = value/max(values)

fout = open('z01.ExtractPcauPtetGeneExpression.tsv','w')
fout.write('GeneName\tGeneNum\tSpecies\tTime\tNormalizedCounts\n')
for name,Tuple in dict_name_pcaunumptetnum.items():
    pcaugene,ptetgenes = Tuple[0],Tuple[-1]
    for time,counts in dict_num_time_expression[pcaugene].items():
        fout.write('{}\t{}\t{}\t{}\t{}\n'.format(name,pcaugene,'P. caudatum',time,counts))
    for ptetgene in ptetgenes:
        for time,counts in dict_num_time_expression[ptetgene].items():
            fout.write('{}\t{}\t{}\t{}\t{}\n'.format(name,ptetgene,'P. tetraurelia',time,counts))
fout.close()

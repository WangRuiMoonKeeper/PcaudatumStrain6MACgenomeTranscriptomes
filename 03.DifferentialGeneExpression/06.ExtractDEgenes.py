import pandas as pd

dict_gene_time_DEtype = {}
dfin = pd.read_csv('DEanalysis_Onvegetative_log2FCPvalue.tsv',sep='\t',index_col='GeneID')
for colname,col in dfin.items():
    if '_pvalue' in colname:
        lfccolname = colname.split('_pvalue')[0]
        time = lfccolname
        for gene,pvalue in col.items():
            if gene not in  dict_gene_time_DEtype:
                 dict_gene_time_DEtype[gene] = {}
            if (pvalue<0.01) and (dfin.loc[gene,lfccolname]>1):
                DEtype = 'Induced'
                dict_gene_time_DEtype[gene][time] = DEtype
            elif (pvalue<0.01) and (dfin.loc[gene,lfccolname]<-1):
                DEtype = 'Repressed'
                dict_gene_time_DEtype[gene][time] = DEtype
            else:
                dict_gene_time_DEtype[gene][time] = 'Non-DE'

fout = open('z01.GeneDEtypeInEveryTime.tsv','w')
fout.write('GeneID\tTimePoint\tDEtype\n')
for gene in  dict_gene_time_DEtype:
    for time,DEtype in  dict_gene_time_DEtype[gene].items():
        fout.write('{}\t{}\t{}\n'.format(gene,time,DEtype))
fout.close()




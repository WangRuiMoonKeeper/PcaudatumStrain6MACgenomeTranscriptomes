dict_period_times = {'1P':['Time4h'],'2C':['Time10h'],\
        '3M':['Time12h','Time13h','Time14h'],\
        '4FSP':['Time15h','Time16h','Time17h','Time18h'],\
        '5MDV':['Time23h','Time48h','Time72h'],\
        '6CF':['Time96h','Time120h']}
dict_time_period = {}
for period,times in dict_period_times.items():
    for time in times:
        dict_time_period[time] = period

dict_gene_DEtype_times = {}
fin = open('z01.GeneDEtypeInEveryTime.tsv'); lines = fin.readlines(); fin.close()
for line in lines[1:]:
    lsline = line.strip().split('\t')
    gene,time,DEtype = lsline[0],lsline[1],lsline[2]
    if DEtype != 'Non-DE':
        if gene not in dict_gene_DEtype_times:
            dict_gene_DEtype_times[gene] = {'Induced':set(),'Repressed':set()}
        dict_gene_DEtype_times[gene][DEtype].add(time)

dict_Type_model_genes = {}
for gene in dict_gene_DEtype_times:
    InducedFlag = True if dict_gene_DEtype_times[gene]['Induced'] != set() else False
    RepressedFlag = True if dict_gene_DEtype_times[gene]['Repressed'] != set() else False
    if InducedFlag and (not RepressedFlag):
        Type = 'Induced'
        models = set()
        for time in dict_gene_DEtype_times[gene]['Induced']:
            models.add(dict_time_period[time])
        models = list(models)
        models.sort()
        model = '-'.join(models)
        if Type not in dict_Type_model_genes:
            dict_Type_model_genes[Type] = {}
        if model not in dict_Type_model_genes[Type]:
            dict_Type_model_genes[Type][model] = set()
        dict_Type_model_genes[Type][model].add(gene)
    elif RepressedFlag and (not InducedFlag):
        Type = 'Repressed'
        models = set()
        for time in dict_gene_DEtype_times[gene]['Repressed']:
            models.add(dict_time_period[time])
        models = list(models)
        models.sort()
        model = '-'.join(models)
        if Type not in dict_Type_model_genes:
            dict_Type_model_genes[Type] = {}
        if model not in dict_Type_model_genes[Type]:
            dict_Type_model_genes[Type][model] = set()
        dict_Type_model_genes[Type][model].add(gene)
    elif InducedFlag and RepressedFlag:
        Type = 'Waved'
        models = set()
        for time in dict_gene_DEtype_times[gene]['Induced']:
            models.add(dict_time_period[time]+'_I')
        for time in dict_gene_DEtype_times[gene]['Repressed']:
            models.add(dict_time_period[time]+'_R')
        models = list(models)
        models.sort()
        model = '-'.join(models)
        if Type not in dict_Type_model_genes:
            dict_Type_model_genes[Type] = {}
        if model not in dict_Type_model_genes[Type]:
            dict_Type_model_genes[Type][model] = set()
        dict_Type_model_genes[Type][model].add(gene)

fout = open('z03.GeneAndExpressionModel.tsv','w')
fout.write('GeneID\tType\tModel\n')
for Type in dict_Type_model_genes:
    for model,genes in dict_Type_model_genes[Type].items():
        for gene in genes:
            fout.write('{}\t{}\t{}\n'.format(gene,Type,model))
fout.close()

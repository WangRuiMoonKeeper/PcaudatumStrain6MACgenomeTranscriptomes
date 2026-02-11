import sys
import subprocess

dict_pcaugene_ptetgenes = {}
fin = open('N0.tsv'); lines = fin.readlines(); fin.close()
for line in lines[1:]:
    lsline = line.split('\t')
    strPcaugenes,strPtetgenes = lsline[3],lsline[4]
    if ('Pcau' in strPcaugenes) and ('PTET' in strPtetgenes):
        Pcaugenes = strPcaugenes.split(', ')
        Ptetgenes = strPtetgenes.strip().split(', ')
        for pcaugene in Pcaugenes:
            if pcaugene not in  dict_pcaugene_ptetgenes:
                dict_pcaugene_ptetgenes[pcaugene] = set()
            for ptetgene in Ptetgenes:
                ptetgene = ptetgene.replace('TET.51.1.P','TET.51.1.G')
                dict_pcaugene_ptetgenes[pcaugene].add(ptetgene)

dict_pcaucluster_genes = {}
for File in subprocess.getoutput('ls *GeneDEtypeClusterMaxLFCCounts.tsv').split('\n'):
    fin = open(File); lines = fin.readlines(); fin.close()
    for line in lines:
        if 'PcauGene' in line:
            lsline = line.split('\t')
            pcaugene,cluster = lsline[0].split('"')[1],lsline[1].split('"')[1]
            if cluster not in dict_pcaucluster_genes:
                dict_pcaucluster_genes[cluster] = {pcaugene}
            else:
                dict_pcaucluster_genes[cluster].add(pcaugene)

dict_ptetgene_cluster = {}
fin = open('PtetGeneProfileReplaced.tsv'); lines = fin.readlines(); fin.close()
for line in lines:
    if 'PTET' in line:
        lsline = line.split('\t')
        ptetgene,cluster = lsline[0],lsline[6]
        if cluster == 'YES':
            dict_ptetgene_cluster[ptetgene] = lsline[7]
        else:
            dict_ptetgene_cluster[ptetgene] = cluster

dict_pcaucluster_ptetcluster_geneamount = {}
for pcaucluster,pcaugenes in dict_pcaucluster_genes.items():
    dict_pcaucluster_ptetcluster_geneamount[pcaucluster] = {}
    for pcaugene in pcaugenes:
        if pcaugene in dict_pcaugene_ptetgenes:
            for ptetgene in dict_pcaugene_ptetgenes[pcaugene]:
                if ptetgene in dict_ptetgene_cluster:
                    ptetcluster = dict_ptetgene_cluster[ptetgene]
                    time = 1/len(dict_pcaugene_ptetgenes[pcaugene])
                    if ptetcluster not in dict_pcaucluster_ptetcluster_geneamount[pcaucluster]:
                        dict_pcaucluster_ptetcluster_geneamount[pcaucluster][ptetcluster] = time
                    else:
                        dict_pcaucluster_ptetcluster_geneamount[pcaucluster][ptetcluster] += time


fout = open('z02.PcauClusterPtetClusterTimeAmountPercentage.tsv','w')
fout.write('PcauCluster\tPtetCluster\tAmount\tPercentage\n')
for pcaucluster in dict_pcaucluster_ptetcluster_geneamount:
    total = sum(dict_pcaucluster_ptetcluster_geneamount[pcaucluster].values())
    for ptetcluster,time in dict_pcaucluster_ptetcluster_geneamount[pcaucluster].items():
        fout.write('{}\t{}\t{}\t{}\n'.format(pcaucluster,ptetcluster,time,time/total))
fout.close()


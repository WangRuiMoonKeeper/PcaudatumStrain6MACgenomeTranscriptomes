import sys
import math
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

dict_pcaucluster_ptetcluster_pcaugene_ptetgenes = {}
for pcaucluster,pcaugenes in dict_pcaucluster_genes.items():
    dict_pcaucluster_ptetcluster_pcaugene_ptetgenes[pcaucluster] = {}
    for pcaugene in pcaugenes:
        #Facus on Pcaugene with Ptet homologues
        if pcaugene in dict_pcaugene_ptetgenes:
            for ptetgene in dict_pcaugene_ptetgenes[pcaugene]:
                #Focus on Ptet genes with clear profile, means almosrt all Ptetgenes
                if ptetgene in dict_ptetgene_cluster:
                    ptetcluster = dict_ptetgene_cluster[ptetgene]
                    if ptetcluster not in dict_pcaucluster_ptetcluster_pcaugene_ptetgenes[pcaucluster]:
                        dict_pcaucluster_ptetcluster_pcaugene_ptetgenes[pcaucluster][ptetcluster] = {pcaugene:{ptetgene}}
                    else:
                        if pcaugene not in dict_pcaucluster_ptetcluster_pcaugene_ptetgenes[pcaucluster][ptetcluster]:
                            dict_pcaucluster_ptetcluster_pcaugene_ptetgenes[pcaucluster][ptetcluster][pcaugene] = {ptetgene}
                        else:
                            dict_pcaucluster_ptetcluster_pcaugene_ptetgenes[pcaucluster][ptetcluster][pcaugene].add(ptetgene)


fout = open('z01.PcauGeneClusterPtetGenePcauClusterRate.tsv','w')
fout.write('PcauGene\tPcauCluster\tPtetCluster\tRate\tPtetGenes\n')
dict_pcaucluster_ptetcluster_rateRange_amount = {}
for pcaucluster in dict_pcaucluster_ptetcluster_pcaugene_ptetgenes:
    dict_pcaucluster_ptetcluster_rateRange_amount[pcaucluster] = {}
    for ptetcluster in dict_pcaucluster_ptetcluster_pcaugene_ptetgenes[pcaucluster]:
        dict_pcaucluster_ptetcluster_rateRange_amount[pcaucluster][ptetcluster] = {'0<Rate<=0.3':0,'0.3<Rate<=0.6':0,'0.6<Rate<=1.0':0}
        for pcaugene,ptetgenes in dict_pcaucluster_ptetcluster_pcaugene_ptetgenes[pcaucluster][ptetcluster].items():
            #rate = math.floor(10*len(ptetgenes)/len(dict_pcaugene_ptetgenes[pcaugene]))/10
            rate = len(ptetgenes)/len(dict_pcaugene_ptetgenes[pcaugene])
            if (rate>0) and (rate<=0.3):
                dict_pcaucluster_ptetcluster_rateRange_amount[pcaucluster][ptetcluster]['0<Rate<=0.3'] += 1
            if (rate>0.3) and (rate<=0.6):
                dict_pcaucluster_ptetcluster_rateRange_amount[pcaucluster][ptetcluster]['0.3<Rate<=0.6'] += 1
            if (rate>0.6) and (rate<=1):
                dict_pcaucluster_ptetcluster_rateRange_amount[pcaucluster][ptetcluster]['0.6<Rate<=1.0'] += 1
            fout.write('{}\t{}\t{}\t{}\t{}\n'.format(pcaugene,pcaucluster,ptetcluster,rate,'/'.join(ptetgenes)))
fout.close()

fout = open('z01.PcauClusterPtetClusterRateAmount.tsv','w')
fout.write('PcauCluster\tPtetCluster\tRate\tAmount\tPercentage\n')
for pcaucluster in dict_pcaucluster_ptetcluster_rateRange_amount:
    for ptetcluster in dict_pcaucluster_ptetcluster_rateRange_amount[pcaucluster]:
        total = sum( dict_pcaucluster_ptetcluster_rateRange_amount[pcaucluster][ptetcluster].values())
        for rate,amount in dict_pcaucluster_ptetcluster_rateRange_amount[pcaucluster][ptetcluster].items():
            fout.write('{}\t{}\t{}\t{}\t{}\n'.format(pcaucluster,ptetcluster,rate,amount,amount/total))
fout.close()


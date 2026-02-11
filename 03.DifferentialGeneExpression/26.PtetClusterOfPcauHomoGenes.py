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
        dict_ptetgene_cluster[ptetgene] = cluster

dict_pcaucluster_ptetclusters = {'IDC1':('Early peak','Intermediate peak','Late peak','Late induction'),\
        'IDC2':('Early peak','Intermediate peak','Late peak','Late induction'),\
        'IDC3':('Early peak','Intermediate peak','Late peak','Late induction'),\
        'IDC4':('Early peak','Intermediate peak','Late peak','Late induction'),\
        'IDC5':('Early peak','Intermediate peak','Late peak','Late induction'),\
        'RPC1':('Early repression','Late repression'),\
        'RPC2':('Early repression','Late repression'),\
        'RPC3':('Early repression','Late repression'),\
        'RPC4':('Early repression','Late repression')}

fout = open('z01.PcauGeneSituAndPtetGene.tsv','w')
fout.write('PcauGene\tPcauCluster\tSitu\tAssociatedGene-Cluster\n')
for pcaucluster,pcaugenes in dict_pcaucluster_genes.items():
    if pcaucluster != 'IDC6':
        for pcaugene in pcaugenes:
            pcauptetclusters = dict_pcaucluster_ptetclusters[pcaucluster]
            if pcaugene in dict_pcaugene_ptetgenes:
                AllChangeFlag = True
                PtetGene_Clusters = []
                for ptetgene in dict_pcaugene_ptetgenes[pcaugene]:
                    ptetcluster = dict_ptetgene_cluster[ptetgene]
                    PtetGene_Clusters.append(ptetgene+'-'+ptetcluster)
                    if ptetcluster in pcauptetclusters:
                        AllChangeFlag = False
                if AllChangeFlag:
                    situ = 'All Changed'
                else:
                    situ = 'Kept'
                fout.write('{}\t{}\t{}\t'.format(pcaugene,pcaucluster,situ))
                for PtetGene_Cluster in PtetGene_Clusters:
                    fout.write(PtetGene_Cluster+';')
                fout.write('\n')
            else:
                fout.write('{}\t{}\tSpeciesSpecific\t\n'.format(pcaugene,pcaucluster))
fout.close()
                    




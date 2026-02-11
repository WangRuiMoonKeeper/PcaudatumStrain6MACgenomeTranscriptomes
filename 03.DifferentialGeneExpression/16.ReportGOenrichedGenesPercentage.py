dict_cluster_amount = {}
fin = open('../01.Cluster/z01.InducedGeneDEtypeClusterMaxLFCCounts.tsv')
lines = fin.readlines(); fin.close()
for line in lines[1:]:
	lsline = line.split('\t')
	cluster = lsline[1].replace('"','')
	if cluster not in dict_cluster_amount:
		dict_cluster_amount[cluster] = 0
	dict_cluster_amount[cluster] += 1

dict_cluster_GOgenes = {}
fin = open('z01.GOFunctionEnrichment.tsv'); lines = fin.readlines(); fin.close()
for line in lines[1:]:
	lsline = line.strip().split('\t')
	cluster,genes = lsline[1],lsline[-1]
	if cluster not in dict_cluster_GOgenes:
		dict_cluster_GOgenes[cluster] = set()
	dict_cluster_GOgenes[cluster] = dict_cluster_GOgenes[cluster].union(set(genes.split('\t')))

fout = open('z03.GOenrichedGenesPercentage.tsv','w')
for cluster,GOgenes in dict_cluster_GOgenes.items():
	percentage = 100*len(GOgenes)/dict_cluster_amount[cluster]
	fout.write('{}\t{}\n'.format(cluster,percentage))
fout.close()
	

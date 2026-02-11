
def MinusStrand(seq):
    mapping = {ord('A'):'T',ord('T'):'A',ord('C'):'G',ord('G'):'C'}
    minusseq = seq.translate(mapping)
    minusStrand = minusseq[::-1]
    return(minusStrand)

dict_ctg_seq = {}
fge = open('PcauMAC.fa'); units = fge.read().split('>')[1:]; fge.close()
for unit in units:
    lsunit = unit.split('\n',1)
    ctg,seq = lsunit[0].split()[0],lsunit[-1].replace('\n','')
    dict_ctg_seq[ctg] = seq

dict_cluster_genes = {}
fin = open('z01.InducedGeneDEtypeClusterMaxLFCCounts.tsv'); lines = fin.readlines(); fin.close()
for line in lines[1:]:
    lsline = line.replace('"','').split('\t')
    gene,cluster = lsline[0],lsline[1]
    if cluster not in dict_cluster_genes:
        dict_cluster_genes[cluster] = set()
    dict_cluster_genes[cluster].add(gene)

    
dict_gene_3utr = {}
fgff = open('Pcaudatum.gff3'); units = fgff.read().split('\tgene\t');fgff.close()
for unit in units[1:]:
    cdslocis = []
    lines = unit.split('\n')
    for line in lines:
        if '\tCDS\t' in line:
            lsline = line.split('\t')
            ctg = lsline[0]
            gene = lsline[-1].split('ID=CDS:')[-1].split(';')[0].split('.')[0]
            strand = lsline[6]
            cdslocis.append(eval(lsline[3]))
            cdslocis.append(eval(lsline[4]))
    if strand == '+':
       # startloci = min(cdslocis)
       # if startloci-302>0:
       #     seq = dict_ctg_seq[ctg][startloci-302:startloci-1]
       #     dict_gene_promotor[gene] = seq
        endloci = max(cdslocis)
        if endloci+301 <len(dict_ctg_seq[ctg]):
            seq = dict_ctg_seq[ctg][endloci:endloci+301]
            dict_gene_3utr[gene] = seq
    else:
       # startloci = max(cdslocis)
       # if startloci+301 <len(dict_ctg_seq[ctg]):
       #     seq = dict_ctg_seq[ctg][startloci:startloci+301]
       #     seq = MinusStrand(seq)
       #     dict_gene_promotor[gene] = seq
        endloci = min(cdslocis)
        if endloci-302>0:
            seq = dict_ctg_seq[ctg][endloci-302:endloci-1]
            seq = MinusStrand(seq)
            dict_gene_3utr[gene] = seq
        

for cluster,genes in dict_cluster_genes.items():
    fout = open('z02.3utr300seq_{}.fa'.format(cluster),'w')
    for gene in genes:
        if gene in dict_gene_3utr:
            fout.write('>{}_300bp3utr\n{}\n'.format(gene,dict_gene_3utr[gene]))
    fout.close()

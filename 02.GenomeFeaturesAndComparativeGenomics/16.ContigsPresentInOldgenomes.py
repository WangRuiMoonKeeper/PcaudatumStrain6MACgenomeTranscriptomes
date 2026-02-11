#
import sys

dict_contigoldctg_cov = []
dict_contig_cov = {}
fin = open(sys.argv[1]); lines = fin.readlines(); fin.close()
for line in lines:
    lsline = line.split('\t')
    contig,oldctg,cov = lsline[0],lsline[3],eval(lsline[2])
    if contig not in dict_contig_cov:
        dict_contig_cov[contig] = 0
    if (contig,oldctg) not in dict_contigoldctg_cov:
        dict_contigoldctg_cov.append((contig,oldctg))
        dict_contig_cov[contig] += cov

fout = open('z02.NewCTGabsentInOld.fa','w')
fout2 = open('z02.NewCTGandCoverage.tsv','w')
fout2.write('NewCTGname\tCoverage\n')
fin = open(sys.argv[2]); units = fin.read().split('>')[1:]; fin.close()
for unit in units:
    lsunit = unit.split('\n',1)
    contig = lsunit[0]
    if contig not in dict_contig_cov:
        fout.write('>Absent_'+unit)
        fout2.write('{}\t{}\n'.format(contig,0))
    elif dict_contig_cov[contig] <= 80:
        fout.write('>LowCov'+str(dict_contig_cov[contig])+unit)
        fout2.write('{}\t{}\n'.format(contig,dict_contig_cov[contig]))
fout.close()
fout2.close()


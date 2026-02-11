import subprocess as sp

fout = open('z01.ExonLengthAndTimesOfCiliates.tsv','w')
fout.write('Length\tSpecies\n')

gffFiles = sp.getoutput('ls *.gff3').split('\n')
for gffFile in gffFiles:
    species = gffFile.split('.')[0]
    fin = open(gffFile); lines = fin.readlines();strall = fin.read();fin.close()
    dict_length_times = {}
    for line in lines:
        if 'exon' not in strall:
            if '\tCDS\t' in line:
                lsline = line.split('\t')
                length = abs(eval(lsline[3])-eval(lsline[4]))
                fout.write('{}\t{}\n'.format(length,species))
        else:
            if '\texon\t' in line:
                lsline = line.split('\t')
                length = abs(eval(lsline[3])-eval(lsline[4]))
                fout.write('{}\t{}\n'.format(length,species))
fout.close()

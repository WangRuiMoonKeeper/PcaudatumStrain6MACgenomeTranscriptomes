import subprocess
infiles = subprocess.getoutput('ls *.fa').split('\n')

fout = open('z01.ContigNameLengthSpecies.tsv','w')
fout.write('ContigName\tContigLength\tSpecies\n')
for infile in infiles:
    fin = open(infile); units = fin.read().split('>')[1:]; fin.close()
    for unit in units:
        lsunit = unit.split('\n',1)
        contigname = lsunit[0].split()[0]
        contigseq = lsunit[-1].replace('\n','')
        fout.write('{}\t{}\t{}\n'.format(contigname,len(contigseq),infile))
fout.close()

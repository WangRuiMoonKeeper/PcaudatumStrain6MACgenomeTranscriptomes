import subprocess as sp


fout = open('z01.IntronLengthDis.tsv','w')
fout.write('Species\tIntronLength\n')

gff3Files = sp.getoutput('ls *.gff3').split('\n')
for gff3File in gff3Files:
    species = gff3File.split('.')[0]
    fin = open(gff3File); lines = fin.readlines(); fin.close()
    CDSlines = []
    print('{} starts'.format(species))
    if species in ( 'Vbrassicaformis','Bctenopharyngodoni'):
        bigfeature = '\tgene\t'
    elif species in ('Bstoltei','Ecaudatum','Eaediculatus','Pcristata','Slemnae'):
        bigfeature = '\ttranscript\t'
    else:
        bigfeature = '\tmRNA\t'
    if species in ('Otrifallax','Bctenopharyngodoni'):
        feature = '\texon\t'
    else:
        feature = '\tCDS\t'
    for line in lines:
        if feature in line:
            CDSlines.append(line)
        if bigfeature in line:
            if CDSlines == []:
                pass
            else:
                CDSpoints = []
                for line in CDSlines:
                    lsline = line.split('\t')
                    ctg,start,end = lsline[0],eval(lsline[3]),eval(lsline[4])
                    CDSpoints.append(start);CDSpoints.append(end)
                CDSpoints.sort()
                for index,point in enumerate(CDSpoints):
                    if index != 0:
                        if index%2 == 0:
                            fout.write('{}\t{}\n'.format(species,point-CDSpoints[index-1]-1))
            CDSlines = []

fout.close()

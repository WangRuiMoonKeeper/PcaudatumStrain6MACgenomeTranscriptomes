import subprocess
infiles = subprocess.getoutput('ls *.gene.fa').split('\n')

dict_genome_name_length = {}
for infile in infiles:
    if infile not in dict_genome_name_length:
        dict_genome_name_length[infile] = {}
    fin = open(infile); units = fin.read().split('>')[1:]; fin.close()
    for unit in units:
        lsunit = unit.split('\n',1)
        name = lsunit[0].split()[0]
        seq = lsunit[-1].replace('\n','')
        length = len(seq)
        dict_genome_name_length[infile][name] = length

dict_genome_Range_amount = {}
for genome in dict_genome_name_length:
    dict_genome_Range_amount[genome] = {range(1,1001):0,range(1001,2001):0,range(2001,3001):0,range(3001,4001):0,'Over4000':0}
    for name,length in dict_genome_name_length[genome].items():
        if length >4000:
            dict_genome_Range_amount[genome]['Over4000'] += 1
        else:
            for Range in dict_genome_Range_amount[genome]:
                if Range != 'Over4000':
                    if length in Range:
                        dict_genome_Range_amount[genome][Range] += 1

fout = open('z02.GeneLengthDis.tsv','w')
fout.write('GenelengthRange\tAmount\tGenome\n')
for genome in dict_genome_Range_amount:
    for Range,amount in dict_genome_Range_amount[genome].items():
        fout.write('{}\t{}\t{}\n'.format(Range,amount,genome))
fout.close()


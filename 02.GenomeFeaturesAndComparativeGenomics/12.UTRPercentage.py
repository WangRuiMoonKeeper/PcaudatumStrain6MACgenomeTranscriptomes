

fout = open('z01.UTRsituPercentage.tsv','w')
fout.write('Genome\tUTRsitu\tPercentage\n')

newBoth,newSingle = 0,0
fnew = open('Pcaudatum.gff3'); units = fnew.read().split('###\n')[:-1];fnew.close()
newAll = len(units)
for unit in units:
    if ('five_prime_UTR' in unit) and ('three_prime_UTR' in unit):
        newBoth += 1
    elif ('five_prime_UTR' not in unit) and ('three_prime_UTR' not in unit):
        pass
    else:
        newSingle += 1
fout.write('PcaudatumNew\tBoth\t{}\nPcaudatumNew\tSingle\t{}\nPcaudatumNew\tNone\t{}\n'.format(newBoth/newAll,newSingle/newAll,(newAll-newBoth-newSingle)/newAll))

oldAll,oldBoth,oldSingle = len(units),0,0
fold = open('PcaudatumDB.gff3');units = fold.read().split('\tgene\t')[1:];fold.close()
for unit in units:
    if ('five_prime_UTR' in unit) and ('three_prime_UTR' in unit):
        oldBoth += 1
    elif ('five_prime_UTR' not in unit) and ('three_prime_UTR' not in unit):
        pass
    else:
        oldSingle += 1
fout.write('Pcaudatum2017\tBoth\t{}\nPcaudatum2017\tSingle\t{}\nPcaudatum2017\tNone\t{}\n'.format(oldBoth/oldAll,oldSingle/oldAll,(oldAll-oldBoth-oldSingle)/oldAll))
fout.close()

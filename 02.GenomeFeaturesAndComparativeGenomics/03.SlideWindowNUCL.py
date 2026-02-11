import sys,re,math

fout = open('z01.ChrNormalizedPositionNUCLrate.tsv','w')
fout.write('Chr\tNormalizedPosition\tNucletide\tRate\n')

fin = open(sys.argv[1]); units = fin.read().split('>')[1:]; fin.close()
for unit in units:
    lsunit = unit.split('\n',1)
    name = lsunit[0]
    seq = lsunit[-1].replace('\n','')
    
    reobj5_1 = re.search(r'((C{3,}A{2,}){3,}C{3,})', seq)
    reobj5_2 = re.search(r'((A{2,}C{3,}){3,}A{2,})', seq)
    if reobj5_1 and reobj5_2:
        if reobj5_1.span()[-1] >= reobj5_2.span()[-1]:
            reobj5 = reobj5_1
        else:
            reobj5 = reobj5_2
    elif reobj5_1 and (not reobj5_2):
        reobj5 = reobj5_1
    elif reobj5_2 and (not reobj5_1):
        reobj5 = reobj5_2
    else:
        reobj5 = False

    reobj3_1 = re.search(r'(G{3,}(T{2,}G{3,}){3,})',seq)
    reobj3_2 = re.search(r'(T{2,}(G{3,}T{2,}){3,})',seq)
    if reobj3_1 and reobj3_2:
        if reobj3_1.span()[0] <= reobj3_2.span()[0]:
            reobj3 = reobj3_1
        else:
            reobj3 = reobj3_2
    elif reobj3_1 and (not reobj3_2):
        reobj3 = reobj3_1
    elif reobj3_2 and (not reobj3_1):
        reobj3 = reobj3_2
    else:
        reobj3 = False
    
    if reobj5 and reobj3:
        teloseq5 = reobj5.group(1)
        teloseq3 = reobj3.group(1)
        for nucl in ('A','T','G','C'):
            rate5 = teloseq5.count(nucl)/len(teloseq5)
            rate3 = teloseq3.count(nucl)/len(teloseq3)
            fout.write('{}\t{}\t{}\t{}\n'.format(name,-2,nucl,rate5))
            fout.write('{}\t{}\t{}\t{}\n'.format(name,-1,nucl,rate5))
            fout.write('{}\t{}\t{}\t{}\n'.format(name,0,nucl,rate5))
            fout.write('{}\t{}\t{}\t{}\n'.format(name,101,nucl,rate3))
            fout.write('{}\t{}\t{}\t{}\n'.format(name,102,nucl,rate3))
            fout.write('{}\t{}\t{}\t{}\n'.format(name,103,nucl,rate3))
        seq = seq[len(teloseq5):len(seq)-len(teloseq3)]
        unitlen = len(seq)/102
        for i in range(2,102):
            seqbefore = seq[math.floor((i-2)*unitlen):math.floor((i-1)*unitlen)+1]
            seqi = seq[math.floor((i-1)*unitlen):math.floor(i*unitlen)+1]
            if i == 101:
                seqafter = seq[math.floor(i*unitlen):]
            else:
                seqafter = seq[math.floor(i*unitlen):math.floor((i+1)*unitlen)+1]
            seqiall = seqbefore + seqi +seqafter
            for nucl in ('A','T','G','C'):
                rate = seqiall.count(nucl)/len(seqiall)
                fout.write('{}\t{}\t{}\t{}\n'.format(name,i-1,nucl,rate))

        teloseq5 = reobj5.group(1)
        teloseq3 = reobj3.group(1)
        gc5 = (teloseq5.count('C')+teloseq5.count('G'))/len(teloseq5)
        gc3 = (teloseq3.count('C')+teloseq3.count('G'))/len(teloseq3)
        fout.write('{}\t{}\tGC\t{}\n'.format(name,-2,gc5))
        fout.write('{}\t{}\tGC\t{}\n'.format(name,-1,gc5))
        fout.write('{}\t{}\tGC\t{}\n'.format(name,0,gc5))
        fout.write('{}\t{}\tGC\t{}\n'.format(name,101,gc3))
        fout.write('{}\t{}\tGC\t{}\n'.format(name,102,gc3))
        fout.write('{}\t{}\tGC\t{}\n'.format(name,103,gc3))
        seq = seq[len(teloseq5):len(seq)-len(teloseq3)]
        unitlen = len(seq)/102
        for i in range(2,102):
            seqbefore = seq[math.floor((i-2)*unitlen):math.floor((i-1)*unitlen)+1]
            seqi = seq[math.floor((i-1)*unitlen):math.floor(i*unitlen)+1]
            if i == 101:
                seqafter = seq[math.floor(i*unitlen):]
            else:
                seqafter = seq[math.floor(i*unitlen):math.floor((i+1)*unitlen)+1]
            seqiall = seqbefore + seqi +seqafter
            gci = (seqiall.count('G')+seqiall.count('C'))/len(seqiall)
            fout.write('{}\t{}\tGC\t{}\n'.format(name,i-1,gci))

fout.close()

fout.close()


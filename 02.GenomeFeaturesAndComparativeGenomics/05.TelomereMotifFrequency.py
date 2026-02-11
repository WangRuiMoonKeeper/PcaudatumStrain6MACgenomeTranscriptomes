import sys,re

fout = open('z02.TelomereLengthTimeOf'+sys.argv[1],'w')
fout.write('EndType\tLength\n')

fin = open(sys.argv[1]); units = fin.read().split('>')[1:]; fin.close()
for unit in units:
    lsunit = unit.split('\n',1)
    name = lsunit[0]
    seq = lsunit[-1].replace('\n','')

    reobj5_1 = re.search(r'((C{3,}A{2,}){3,}C{3,})', seq)
    reobj5_2 = re.search(r'((A{2,}C{3,}){3,}A{2,})', seq)
    if reobj5_1 and reobj5_2:
        if len(reobj5_1.group(1))>=len(reobj5_2.group(1)):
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
        if len(reobj3_1.group(1))>=len(reobj3_2.group(1)):
            reobj3 = reobj3_1
        else:
            reobj3 = reobj3_2
    elif reobj3_1 and (not reobj3_2):
        reobj3 = reobj3_1
    elif reobj3_2 and (not reobj3_1):
        reobj3 = reobj3_2
    else:
        reobj3 = False

    if reobj5: 
        telo5seq = reobj5.group(1)
        fout.write('{}\t{}\n'.format(5,len(telo5seq)))
    if reobj3:
        telo3seq = reobj3.group(1)
        fout.write('{}\t{}\n'.format(3,len(telo3seq)))

fout.close()


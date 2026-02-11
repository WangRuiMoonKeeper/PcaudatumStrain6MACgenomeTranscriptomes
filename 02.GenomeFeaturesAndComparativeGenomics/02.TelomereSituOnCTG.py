#!/apps/users/wrwrwr/anaconda3/bin/python3
import sys,re,multiprocessing,math,subprocess
fin = open(sys.argv[1]); units = fin.read().split('>')[1:]; fin.close()
coreamount = int(sys.argv[2]); sonamount = math.ceil(len(units)/coreamount)
sonlss = [ units[i:i+sonamount] for i in range(0,len(units),sonamount)]

def singletask(sonls,order):
    f1 = open('tmp_{}_ComChr.fa'.format(order),'w')
    f2 = open('tmp_{}_IncomChr.fa'.format(order),'w')
    f3 = open('tmp_{}_IncomSeq.fa'.format(order),'w')
    for unit in sonls:
        lsunit = unit.split('\n',1)
        name = lsunit[0].split()[0]
        seq = lsunit[-1].replace('\n','')
        #reobj5 = re.search(r'^.{,100}(CCCTAACA){3,}', seq)
        #reobj3 = re.search(r'(GGGTGTTA){3,}.{,100}$',seq)
        reobj5 = re.search(r'^.{,100}(C{3,}A{2,}){3,}', seq)
        reobj3 = re.search(r'(T{2,}G{3,}){3,}.{,100}$',seq)
        if reobj5 and reobj3:
            f1.write('>{}\n{}\n'.format(name,seq))
        elif (not reobj5) and (not reobj3):
            f3.write('>{}\n{}\n'.format(name,seq))
        else:
            f2.write('>{}\n{}\n'.format(name,seq))
    f1.close();f2.close();f3.close()

task_pool = multiprocessing.Pool(coreamount)
for index,sonls in enumerate(sonlss):
    task_pool.apply_async(singletask,args=(sonls,index,))
task_pool.close()
task_pool.join()

subprocess.run('cat tmp*ComChr.fa > TEPComChr.fa && rm tmp*ComChr.fa'.
               format(sys.argv[1]),shell=True)
subprocess.run('cat tmp*IncomChr.fa > TEPIncomChr.fa && rm tmp*IncomChr.fa'.
               format(sys.argv[1]),shell=True)
subprocess.run('cat tmp*IncomSeq.fa > TEPIncomSeq.fa && rm tmp*IncomSeq.fa'.
               format(sys.argv[1]),shell=True)
finalfiles = subprocess.getoutput('ls TEP*.fa'.format(sys.argv[1])).split('\n')


totalAmount = 0
totalLength = 0
for finalfile in finalfiles:
    fin = open(finalfile); lines = fin.readlines(); fin.close()
    length, amount = 0,0
    for line in lines:
        if '>' not in line:
            length += len(line.strip())
            amount += 1
    totalLength += length
    totalAmount += amount
for finalfile in finalfiles:
    fin = open(finalfile); lines = fin.readlines(); fin.close()
    length, amount = 0,0
    for line in lines:
        if '>' not in line:
            length += len(line.strip())
            amount += 1
    Type = finalfile.split('.fa')[0].split('TEP')[-1]
    species = sys.argv[1].split('MAC')[0]
    print('{}\t{}\t{}\t{}\t{}\t{}'.format(species,Type,amount,amount/totalAmount,length,length/totalLength))

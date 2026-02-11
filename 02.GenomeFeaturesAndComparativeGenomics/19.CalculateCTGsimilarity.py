dict_ctg_length = {}
for genome in ('PcaudatumDB_genome.fa','PcauMAC.fa'):
    fin = open(genome);units = fin.read().split('>')[1:]; fin.close()
    for unit in units:
        lsunit = unit.split('\n',1)
        ctg,length= lsunit[0],len(lsunit[-1].replace('\n',''))
        dict_ctg_length[ctg] = length


dict_ctg1_ctg2qcov_lengthidens = {}
fin = open('z01.PcauMAC.fa.Blast2.PcaudatumDB_genome.fa.6out'); lines = fin.readlines(); fin.close()
for line in lines:
    lsline = line.split()
    ctg1,ctg2,qcov,alignlen,iden = lsline[0],lsline[3],eval(lsline[2]),eval(lsline[10]),eval(lsline[9])
    if ctg1 not in dict_ctg1_ctg2qcov_lengthidens:
        dict_ctg1_ctg2qcov_lengthidens[ctg1] = {(ctg2,qcov):[(alignlen,iden)]}
    else:
        if (ctg2,qcov) not in dict_ctg1_ctg2qcov_lengthidens[ctg1]:
            dict_ctg1_ctg2qcov_lengthidens[ctg1][(ctg2,qcov)] = [(alignlen,iden)]
        else:
            dict_ctg1_ctg2qcov_lengthidens[ctg1][(ctg2,qcov)].append((alignlen,iden))

dict_ctg1_ctg2qcov_identity = {}
for ctg1 in dict_ctg1_ctg2qcov_lengthidens:
    dict_ctg1_ctg2qcov_identity[ctg1] = {}
    for ctg2qcov,lengthidens in dict_ctg1_ctg2qcov_lengthidens[ctg1].items():
        lengthsum = sum(lengthiden[0] for lengthiden in lengthidens)
        identity = sum( lengthiden[0]*lengthiden[-1]/lengthsum for lengthiden in lengthidens)
        dict_ctg1_ctg2qcov_identity[ctg1][ctg2qcov] = identity


dict_ctg2_ctg1qcov_lengthidens = {}
fin = open('z01.PcaudatumDB_genome.fa.Blast2.PcauMAC.fa.6out'); lines = fin.readlines(); fin.close()
for line in lines:
    lsline = line.split()
    ctg2,ctg1,qcov,alignlen,iden = lsline[0],lsline[3],eval(lsline[2]),eval(lsline[10]),eval(lsline[9])
    if ctg2 not in dict_ctg2_ctg1qcov_lengthidens:
        dict_ctg2_ctg1qcov_lengthidens[ctg2] = {(ctg1,qcov):[(alignlen,iden)]}
    else:
        if (ctg1,qcov) not in dict_ctg2_ctg1qcov_lengthidens[ctg2]:
            dict_ctg2_ctg1qcov_lengthidens[ctg2][(ctg1,qcov)] = [(alignlen,iden)]
        else:
            dict_ctg2_ctg1qcov_lengthidens[ctg2][(ctg1,qcov)].append((alignlen,iden))

dict_ctg2_ctg1qcov_identity = {}
for ctg2 in dict_ctg2_ctg1qcov_lengthidens:
    dict_ctg2_ctg1qcov_identity[ctg2] ={}
    for ctg1qcov,lengthidens in dict_ctg2_ctg1qcov_lengthidens[ctg2].items():
        lengthsum = sum(lengthiden[0] for lengthiden in lengthidens)
        identity = sum( lengthiden[0]*lengthiden[-1]/lengthsum for lengthiden in lengthidens)
        dict_ctg2_ctg1qcov_identity[ctg2][ctg1qcov] = identity


fout = open('z02.NewOldCTGandMatchScoreIdentity.tsv','w')
fout.write('CTG1\tCTG1length\tCTG2\tCTG2length\tMacthLengthScore\tMatchIdentity\tMatchProportionScore\tqcov1\tqcov2\n')
for ctg1 in dict_ctg1_ctg2qcov_identity:
    for ctg2qcov,identity1 in dict_ctg1_ctg2qcov_identity[ctg1].items():
        ctg2,qcov1 = ctg2qcov[0],ctg2qcov[-1]
        if ctg2 in dict_ctg2_ctg1qcov_identity:
            for ctg1qcov,identity2 in dict_ctg2_ctg1qcov_identity[ctg2].items():
                ctg12,qcov2 = ctg1qcov[0],ctg1qcov[-1]
                if ctg12 ==  ctg1:
                    length1,length2= dict_ctg_length[ctg1],dict_ctg_length[ctg2]
                    MatchScore = (length1*qcov1/100+length2*qcov2/100)/(length1+length2)
                    MatchScorePP = (qcov1+qcov2)/2
                    MatchIdentity = (identity1+identity2)/2
                    fout.write('{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n'.format(ctg1,length1,ctg2,length2,MatchScore ,MatchIdentity,MatchScorePP,qcov1,qcov2))
fout.close()

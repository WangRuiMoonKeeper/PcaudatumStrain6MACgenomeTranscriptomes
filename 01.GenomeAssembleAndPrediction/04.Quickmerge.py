import sys,subprocess
base = sys.argv[1]
prefix = sys.argv[2]
sonfiles = subprocess.getoutput('ls {}*'.format(prefix)).split('\n')

subprocess.run('ln -s {} merged_Index0AsRef.fasta'.format(base),shell=True)

for index,sonfile in enumerate(sonfiles):
    cmd = "09.RenameContig.py merged_Index{0}AsRef.fasta;\
            07.Extract_ComChrAndOthersSeq.py merged_Index{0}AsRef.fasta_Renamed.fa \
            4 Nodel;\
            cat merged_Index{0}AsRef.fasta_Renamed.fa_IncomChr.fa \
            merged_Index{0}AsRef.fasta_Renamed.fa_IncomSeq.fa >\
            merged_Index{0}AsRef.fasta_Renamed.fa_IncomChrSeq.fa;\
            rm merged_Index{0}AsRef.fasta_Renamed.fa \
            merged_Index{0}AsRef.fasta_Renamed.fa_IncomSeq.fa \
            merged_Index{0}AsRef.fasta_Renamed.fa_IncomChr.fa;\
            09.RenameContig.py {1};\
            sed -i 's/>/>{2}AsRef_/g' {1}_Renamed.fa;\
            merge_wrapper.py -p Index{2}AsRef \
            -c 4.5 -hco 5 \
            merged_Index{0}AsRef.fasta_Renamed.fa_IncomChrSeq.fa \
            {1}_Renamed.fa".format(index,sonfile,index+1)
    subprocess.run(cmd,shell=True)
subprocess.run('rm aln_summary_Index* anchor_summary_Index* \
        param_summary_Index* Index* *_Renamed.fa',shell=True)

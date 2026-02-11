. ~/.bashrc
10.Divide_ReadsFasta_Randomly.py PcCCSCLRreads.fasta 15

for i in $(ls z01.Sonfile*)
do
canu \
	-p $i.prefix -d z02.Direc.$i \
	genomeSize=27m maxMemory=250g maxThreads=14 \
	-pacbio-hifi $i
done


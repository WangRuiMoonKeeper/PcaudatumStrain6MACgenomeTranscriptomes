import subprocess
import sys

genome = sys.argv[1]
threads = sys.argv[2]

cmd = 'reads1=$1;reads2=$2;threads=$3;~/My_softwares/Hisat2/hisat2-2.2.1/hisat2 -x z01.genome.index/genome --min-intronlen 9 --max-intronlen 100 -q -1 $reads1 -2 $reads2 -p $threads -S z02.$reads1.sam --summary-file z02.$reads1.summary && ~/anaconda3/envs/samtools/bin/samtools sort -@ $threads -o z02.$reads1.sorted.bam z02.$reads1.sam && rm z02.$reads1.sam'

fout = open('z00.Hisat2.pipeline_NamedByReads1.sh','w'); fout.write(cmd); fout.close()

buildcmd = 'mkdir z01.genome.index;~/My_softwares/Hisat2/hisat2-2.2.1/hisat2-build -p {1} -f {0} z01.genome.index/genome'.\
	format(genome,threads)

subprocess.run(buildcmd,shell=True)

filenames = subprocess.getoutput('ls fastped.*').split('\n')

for index,filename in enumerate(filenames):
	if index%2 == 0:
		cmd = 'sh z00.Hisat2.pipeline_NamedByReads1.sh {0} {1} {2}'.\
			format(filename,filenames[index+1],threads)
		subprocess.run(cmd,shell=True)

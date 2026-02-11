#!/apps/users/wrwrwr/miniconda3/bin/python3
#This script is to extract telomere-containing sequence from corrected or raw reads
#This scripts is for fasta file which all sequnence is stored in one line, if not, use One_line.py in advance.
import sys
import re
with open(sys.argv[1],'r') as f1:
	line = f1.readline()
	n = 1
	while line:
		if line[0] != '>':
			len1 = 0
			lenseq = len(line)
			if (lenseq/10) < 100:
				len1 = (len1/10)
			else:
				len1 = 100
			patternfront='^(.{,'+str(len1)+'})([AC]*CCCCAA[AC]*AACCCC)'
			patterntail='([TG]*GGGGTT[TG]*TTGGGG)(.{,'+str(len1)+'})$'
			pattern=re.compile(patternfront)
			list1=pattern.findall(line)
			pattern=re.compile(patterntail)
			list2=pattern.findall(line)
			if (len(list1) != 0) or (len(list2) != 0):
				with open('Telomere_containing_reads.fa','a') as f2:
					f2.write('>Telomere_containing_read'+str(n)+'\n'+line)
				n += 1
			
		line = f1.readline()

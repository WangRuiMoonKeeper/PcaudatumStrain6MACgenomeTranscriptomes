import sys
with open(sys.argv[1],'r') as f1:
	ls1 = f1.readlines()
	ls2 = []
	for i in ls1:
		ls2.append(i[:-1])
	with open('00.cmd.sh','w') as f2:
		f2.write('. ~/.bashrc && conda activate fastp\n')
		for i,j in enumerate(ls2):
			if i%2 ==0:
				str1 = 'fastp -w 4 -l 100 --detect_adapter_for_pe -u 20 -q 20 -f 13 -F 13 -g -D -i '+j+' -I '+ls2[i+1]+' -o fastped.'+j+' -O fastped.'+ls2[i+1]+' -h '+j+'_report.html\n'
				f2.write(str1)
		f2.write('printf "###### fastp finished ######"')

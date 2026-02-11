seq=$1
cpu=$2

. ~/.bashrc && conda activate infernal

cp ~/Rfam/* .
cmscan \
    --nohmmonly --rfam --cut_ga --fmt 2 --oclan \
    --oskip --clanin Rfam.clanin -o z.my.cmscan.out \
    --cpu $cpu --tblout z.my.cmscan.tblout Rfam.cm $seq 
rm Rfam.*
grep -v ^\# z.my.cmscan.tblout | awk '{printf("%s\tinfernal\t%s\t%s\t%s\t%s\t%s\t.\n", $4,$2, $10, $11, $17, $12);}' > z.my.cmscan.gff
/usr/local/egnep-1.6.5/bin/ext/convert_rfam2gff3.pl --infile z.my.cmscan.gff --outfile z.my.cmscan.gff3

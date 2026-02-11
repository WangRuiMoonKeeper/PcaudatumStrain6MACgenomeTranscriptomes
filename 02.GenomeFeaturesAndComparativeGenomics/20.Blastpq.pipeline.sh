genome=$1
sequence=$2
threads=$3
~/My_softwares/01.Blast/ncbi-blast-2.2.31+/bin/makeblastdb -in $genome -dbtype prot -input_type fasta -out $genome.index/$genome
~/My_softwares/01.Blast/ncbi-blast-2.2.31+/bin/blastp -query $sequence -out $sequence.Blastp2_$genome.out \
    -db $genome.index/$genome -evalue 1e-5 -num_threads $threads \
    -max_target_seqs 5 \
    -outfmt '6 qseqid qlen qcovs sseqid slen qstart qend sstart send pident length bitscore evalue'

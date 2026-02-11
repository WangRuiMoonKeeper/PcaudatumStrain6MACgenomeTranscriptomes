genome=$1
reads1=$2
reads2=$3
threads=$4
mkdir $genome.index
/apps/users/wrwrwr/My_softwares/Hisat2/hisat2-2.2.1/hisat2-build \
    -p $threads \
    -f $genome \
    $genome.index/$genome
/apps/users/wrwrwr/My_softwares/Hisat2/hisat2-2.2.1/hisat2 \
    -x $genome.index/$genome \
    --no-spliced-alignment  -q \
    -1 $reads1 -2 $reads2 \
    -p $threads \
    -S $genome.sam \
    --summary-file $genome.summary
. ~/.bashrc && conda activate samtools
samtools sort -@ $threads -o $genome.sorted.bam $genome.sam && rm $genome.sam
samtools index -@ $threads $genome.sorted.bam

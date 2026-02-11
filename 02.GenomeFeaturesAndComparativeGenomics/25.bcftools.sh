

. ~/.bashrc && conda activate bcftools
genome=$1
bam=$2

bcftools mpileup -a FORMAT/AD,INFO/AD -d 1000 --threads 1 -Ou -f $genome $bam | bcftools call --threads 1 -mv -o $bam.vcf
bcftools query -f '%FORMAT/GT\n' $bam.vcf | awk '{het_count += gsub(/0\|1|1\|0|0\/1|1\/0/, "");} END {print "Number  of heterozygous sites: " het_count}'

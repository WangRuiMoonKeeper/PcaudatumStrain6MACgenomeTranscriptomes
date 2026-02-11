BuildDatabase -name genome_db -engine ncbi genome.fasta
RepeatModeler \
  -database genome_db \
  -pa 16 \
  -LTRStruct \
  -recoverDir RM_28732
RepeatMasker \
  -lib custom_lib.fasta \
   -engine ncbi \
  -parallel 16 \
  -xsmall \
  -a \
  -html \
  -gff \
  -dir ./rm_output \
  -pa 8 \
  genome.fasta

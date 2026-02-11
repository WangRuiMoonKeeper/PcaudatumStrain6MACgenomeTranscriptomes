#!/usr/bin/sh
genome=$1
threads=$2
. ~/.bashrc && conda activate purge_dups

split_fa $genome > z04.genome.split
minimap2 -t $threads -xasm5 -DP z04.genome.split z04.genome.split | gzip -c - > z05.genome.split.self.paf.gz
purge_dups -2 z05.genome.split.self.paf.gz > z06.dups.bed 2> z06.purge_dups.log
get_seqs  z06.dups.bed $genome

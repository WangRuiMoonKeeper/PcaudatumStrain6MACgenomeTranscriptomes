pep=$1
diamond blastp \
  -d ~/z02.PepDB/uniprotsprotANDuniprottremblANDnr.dmnd \
  -q $pep \
  -o $pep.diamond2.uniprotsprotANDuniprottremblANDnr.xml \
  -f 5 \
  --max-target-seqs 20 \
  -p 16

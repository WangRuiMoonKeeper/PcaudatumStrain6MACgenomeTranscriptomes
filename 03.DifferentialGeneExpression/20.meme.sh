file=$1
#meme $file -dna -oc z02.$file.memeout  -mod zoops -nmotifs 3 -minw 6 -maxw 50 -objfun classic -revcomp -markov_order 3
mast z02.$file.memeout/meme.xml $file -oc . -nostatus -oc z02.$file.memeout 

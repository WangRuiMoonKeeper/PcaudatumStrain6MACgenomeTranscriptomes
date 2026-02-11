for i in $(ls -d  ../01.SplitAssemble/z02.Direc.z01.Sonfile*)
do 
    cd $i
    unassem=$(ls  *.unassembled.fasta)
    07.Extract_ComChrAndOthersSeq.py $unassem 4 Nodel
    cat *.contigs.fasta *Chr.fa >$unassem.ComIncomChrAndctgs.fa
    cd -
    ln -s $i/$unassem.ComIncomChrAndctgs.fa .
    rm $i/*.unassembled.fasta_*
done

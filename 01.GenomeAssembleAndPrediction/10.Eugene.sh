genome=$1

#Copy trained species-specific WAM model file to its software directory
cp 03.WAM/Pcaudatum.tar.gz /usr/local/eugene-4.3/models/WAM/
cd /usr/local/eugene-4.3/models/WAM/
tar -zxvf Pcaudatum.tar.gz
cd -

#Edit stop codon, other stop condon related options have been edited in the main process perl script.
sed -i 's/*/G/g' /usr/local/eugene-4.3/models/euk.codontable && \
sed -i 's/TGA G/TGA */g' /usr/local/eugene-4.3/models/euk.codontable

#Edit intron length related files
sed -i 's/35/9/g' /usr/local/egnep-1.6.5/cfg/euk/plugin_BlastX.cfg
sed -i 's/25000/100/g' /usr/local/egnep-1.6.5/cfg/euk/plugin_Est.cfg
sed -i 's/25000/100/g' /usr/local/egnep-1.6.5/cfg/euk/plugin_Est_unspliced.cfg
sed -i 's/15000/100/g' /usr/local/egnep-1.6.5/cfg/euk/plugin_Est_Mt.cfg
sed -i 's/15000/100/g' /usr/local/egnep-1.6.5/cfg/euk/plugin_Est_unspliced_Mt.cfg
sed -i 's/--min-intronlength=35 -K 10000 -z sense_force -t 8 -B 5 --trim-end-exons 25/--min-intronlength=9 -K 10000 -z sense_force -t 8 -B 5 --trim-end-exons 0/g' /usr/local/egnep-1.6.5/cfg/egn_annotation_transfer.cfg

#Fobbid paraloop calculation, other paraloop related options have been edited in the main process perl script.
sed -i 's/if ( $seq_len < $max_seq_length )/if ( $seq_len >0 )/g' /usr/local/egnep-1.6.5/bin/ext/MapWithBlast.pl

#Copy plugin gff3 file and its cfg to its software directory
#Pay attention to its file suffix
cp 04.Annostruct/plugin*cfg /usr/local/egnep-1.6.5/ADDITIONAL/
cp 04.Annostruct/plugin*gff3 /usr/local/egnep-1.6.5/ADDITIONAL/

#sed -i 's/Output.MinCDSLen	120/Output.MinCDSLen	1/g' /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg
#sed -i 's/Output.MinRescueTranscriptLen 200/Output.MinRescueTranscriptLen 1/g' /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg
#sed -i 's/Sensor.AnnotaStruct     30/Sensor.AnnotaStruct     6/g' /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg

#Build blast database for your proteome and species-specific repeat sequences
for i in $(grep 'blastx_db_' egnep.cfg | grep 'file' | awk -F = '{print $2}');
do /usr/local/egnep-1.6.5/bin/ext/ncbi-blast/bin/makeblastdb -in $i -dbtype prot -parse_seqids;
done
for i in $(grep 'species_repeat_domains' egnep.cfg | awk -F = '{print $2}');
do /usr/local/egnep-1.6.5/bin/ext/ncbi-blast/bin/makeblastdb -in $i -dbtype prot -parse_seqids;
done

#Change the priority of BlastX from 20 to 5
cp /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg.origin
grep -v 'Sensor.BlastX' /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg >/usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg.edit
sed -i 's/# CONTENT SENSORS/Sensor.BlastX        5/g' /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg.edit
rm /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg
mv /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg.edit /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg


cp ./egn-euk-wr_edited.pl /usr/local/egnep-1.6.5/bin/int/
export EGNEP=/usr/local/egnep-1.6.5
export EUGENEDIR=/usr/local/eugene-4.3
mkdir z.indir z.outdir z.workingdir ;cp $genome z.indir/$genome
/usr/local/egnep-1.6.5/bin/int/egn-euk-wr_edited.pl \
        --no_ncrna_detection \
        --no_repeat_masking \
        --indir $PWD/z.indir \
        --outdir $PWD/z.outdir \
        --workingdir $PWD/z.workingdir \
        --cfg $PWD/egnep.cfg >z.egn-euk.pl.output 2>&1

rm /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg
mv /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg.origin /usr/local/egnep-1.6.5/cfg/euk/egn_euk_generic.cfg

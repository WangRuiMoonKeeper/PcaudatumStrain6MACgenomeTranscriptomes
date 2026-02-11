pep=$1
cores=$2

/gpfshddpool/home/wangrui/My_softwares/01.Interproscan/interproscan-5.76-107.0/interproscan.sh \
	-cpu $cores \
	--iprlookup \
	--pathways \
	--goterms \
	-dp \
	--output-dir ./ \
	--input $pep \
	--seqtype p

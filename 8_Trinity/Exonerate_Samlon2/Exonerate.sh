# conda activate genome_assembly3
exonerate --model est2genome \
	--query /path/to/project/genome_adj/8_Trinity/Salmon2/hiq.cds \
	--target /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked \
	--showvulgar no \
	-c 25 \
	--showalignment no \
	--showquerygff no \
	--showtargetgff yes \
	--percent 80 \
	--ryo "AveragePercentIdentity: %pi\n" > Exonerate.out

/path/to/software/miniconda/envs/genome_assembly3/opt/evidencemodeler-2.1.0/EvmUtils/misc/Exonerate_to_evm_gff3.pl  Exonerate.out > Exonerate.gff3
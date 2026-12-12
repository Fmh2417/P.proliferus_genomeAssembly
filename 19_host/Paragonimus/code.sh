# conda activate signalp
cd /path/to/project/genome_adj/19_host/Paragonimus
ls genome_pep | grep 'Paragonimus' | grep -v 'proliferus' | while read file
do
	signalp6 \
	--fasta genome_pep/${file} \
         --output_dir signalp_out_${file%%.*} \
         --format txt \
         --organism euk \
         --mode fast

done




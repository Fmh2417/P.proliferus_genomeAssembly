# conda activate metawrap
seqkit head -n 11 ../4_Yahs/purge_scaffolds_final.fa > major.fasta
sed -i 's/scaffold/Chr/g' major.fasta
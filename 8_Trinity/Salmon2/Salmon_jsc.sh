#conda activate salmon
ln -s /path/to/project/genome_adj/8_Trinity/Trinity_result/Trinity_dedup.fasta Trinity_dedup.fasta
salmon index -t Trinity_dedup.fasta -i Trinity_dedup_index -k 31 -p 15
ls /path/to/project/RNA_seq/Clean_data | cut -d '_' -f1 | uniq | while read file
do
salmon quant -i Trinity_dedup_index \
  -l A \
  -1 /path/to/project/RNA_seq/Clean_data/${file}_R1.fq.gz \
  -2 /path/to/project/RNA_seq/Clean_data/${file}_R2.fq.gz \
  -o ${file}_quant \
  --threads 15 \
  --gcBias
done
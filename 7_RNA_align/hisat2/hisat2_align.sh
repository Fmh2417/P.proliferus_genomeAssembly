#conda activate genome
# hisat2-build -p 20 /path/to/project/genome_adj/5_Scaffold_filter/major.fasta /path/to/project/genome_adj/5_Scaffold_filter/major
# hisat2 -p 20 \
#   -x /path/to/project/genome_adj/5_Scaffold_filter/major \
#   -1 /path/to/project/RNA_seq/Clean_data/<sample>_R1.fq.gz \
#   -2 /path/to/project/RNA_seq/Clean_data/<sample>_R2.fq.gz \
#   --dta  | samtools sort -@ 10 -o jsc_sorted.bam

# hisat2 -p 20 \
#     --max-intronlen 5000 \
#     --score-min L,-0.6,-0.6 \
#     --dta \
#     --rna-strandness FR \
#     -x /path/to/project/genome_adj/5_Scaffold_filter/major \
#     -1 /path/to/project/RNA_seq/Clean_data/<sample>_R1.fq.gz \
#     -2 /path/to/project/RNA_seq/Clean_data/<sample>_R2.fq.gz \
#      | samtools sort -@ 10 -o jsc_sorted.bam


hisat2 -p 20 \
    --max-intronlen 10000 \
    --score-min L,-0.5,-0.5 \
    --dta \
    -k 10 \
    -x /path/to/project/genome_adj/5_Scaffold_filter/major \
    -1 /path/to/project/RNA_seq/combin_fastq/combin.R1.fq.gz \
    -2 /path/to/project/RNA_seq/combin_fastq/combin.R2.fq.gz \
    | samtools sort -@ 10 -o jsc_sorted.bam

featureCounts -T 8 -p -a /path/to/project/genome_adj/10_PASA/PASA_sum/final_annotation.gff3 -g ID  -o jsc_counts.txt jsc_sorted.bam
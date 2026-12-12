#conda activate genome_assembly

mkdir pilon_output_3
bwa index pilon_output_2/pilon_output.fasta
bwa mem -t 25 pilon_output_2/pilon_output.fasta \
/path/to/project/Clean_illumina/jsc1_fastp_R1.fq.gz \
/path/to/project/Clean_illumina/jsc1_fastp_R2.fq.gz | samtools sort -@ 25 -o pilon_output_3/alignment.nd.bam -
samtools index pilon_output_3/alignment.nd.bam
samtools flagstat pilon_output_3/alignment.nd.bam


pilon -XX:+UseG1GC \
--genome pilon_output_2/pilon_output.fasta \
--frags pilon_output_3/alignment.nd.bam \
--output pilon_output \
--outdir pilon_output_3 \
--vcf \
--tracks \
--threads 30 \
--diploid \
--changes \
--fix snps,indels,all \
--chunksize 10000

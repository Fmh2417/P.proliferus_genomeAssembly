#conda activate genome
#ln -s /path/to/project/genome_final_data/1_nextdenove/03.ctg_graph/nd.asm.fasta nd.asm.fasta
#bwa index nd.asm.fasta
bwa mem -t 25 nd.asm.fasta \
/path/to/project/Clean_illumina/jsc1_fastp_R1.fq.gz \
/path/to/project/Clean_illumina/jsc1_fastp_R2.fq.gz | samtools sort -@ 25 -o alignment.nd.bam -
samtools index alignment.nd.bam
samtools flagstat alignment.nd.bam

# conda activate genome_assembly

mkdir hic_align
bwa index major.fasta
bwa mem -SP5M -t 10 major.fasta \
/path/to/project/hicdata/fastq/zhengchong56tiancexu-3A_HQ_R1.fastq.gz \
/path/to/project/hicdata/fastq/zhengchong56tiancexu-3A_HQ_R2.fastq.gz \
  | samtools sort -@ 10 -o hic_align/major.sorted.bam

mkdir hic_pre
yahs -o hic_pre/hic_pre major.fasta hic_align/major.sorted.bam

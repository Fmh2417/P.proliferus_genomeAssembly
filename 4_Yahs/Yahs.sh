# conda activate genome_assembly

# 建立索引
#bwa index ../3_purge_dups/purged.fa 

#bwa mem -SP5M -t 25 ../3_purge_dups/purged.fa \
#/path/to/project/hicdata/fastq/zhengchong56tiancexu-3A_HQ_R1.fastq.gz \
#/path/to/project/hicdata/fastq/zhengchong56tiancexu-3A_HQ_R2.fastq.gz > bwa_hic.sam
#samtools view -@ 20 -Sb bwa_hic.sam > bwa_hic.bam
#samtools sort -@ 20 -n bwa_hic.bam > bwa_hic.sort.bam
#samtools faidx ../3_purge_dups/purged.fa
yahs ../3_purge_dups/purged.fa \
bwa_hic.sort.bam \
-o purge








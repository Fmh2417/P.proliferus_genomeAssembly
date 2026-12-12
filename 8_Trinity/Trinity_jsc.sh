#conda activate genome
Trinity \
  --seqType fq \
  --left /path/to/project/RNA_seq/combin_fastq/combin.R1.fq.gz \
  --right /path/to/project/RNA_seq/combin_fastq/combin.R2.fq.gz \
  --CPU 20 \
  --max_memory 100G \
  --output Trinity_result

cd-hit-est -i Trinity_result/Trinity.fasta -o Trinity_result/Trinity_dedup.fasta -c 0.95 -n 10

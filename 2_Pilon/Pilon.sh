#conda activate genome_assembly
pilon -XX:+UseG1GC \
--genome nd.asm.fasta \
--frags alignment.nd.bam \
--output pilon_output \
--outdir pilon_output_1 \
--vcf \
--tracks \
--threads 30 \
--diploid \
--changes \
--fix snps,indels,all \
--chunksize 10000

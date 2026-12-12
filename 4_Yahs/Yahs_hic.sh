# conda activate genome_assembly


yahs ../2_purge_dups/purged.fa \
../hicdata/splits_purged/zhengchong56tiancexu-3A_HQ.fastq.gz.sort.bam \
-o purge

samtools faidx purge_scaffolds_final.fa


(/path/to/software/miniconda/pkgs/yahs-1.2.2-he4a0461_0/bin/juicer pre \
purge.bin \
purge_scaffolds_final.agp \
../3_purge_dups/purged.fa.fai \
| sort -k2,2d -k6,6d -T ./ --parallel=8 -S32G | awk 'NF' > \
alignments_sorted.txt.part) \
&& (mv alignments_sorted.txt.part alignments_sorted.txt)


cat purge_scaffolds_final.fa.fai | \
awk '{print $1,$2}' > scaffolds_final.chrom.sizes
(java -jar -Xmx32G /path/to/software/juicer_tools.1.9.9_jcuda.0.8.jar pre \
alignments_sorted.txt \
out.hic.part \
scaffolds_final.chrom.sizes) && (mv out.hic.part out.hic)



/path/to/software/miniconda/pkgs/yahs-1.2.2-he4a0461_0/bin/juicer pre \
-a \
-o purge_out \
/path/to/project/2025_3_5/Yahs/purge_dups_out/out2/purge.bin \
/path/to/project/2025_3_5/Yahs/purge_dups_out/out2/purge_scaffolds_final.agp \
/path/to/project/2025_3_5/purge_dups/purged.fa.fai > out_JBAT.log 2>&1

cat /path/to/project/2025_3_5/Yahs/purge_dups_out/out2/purge_scaffolds_final.fa.fai | \
awk '{print $1,$2}' > scaffolds_final.chrom.sizes


(java -jar -Xmx32G /path/to/software/juicer_tools.1.9.9_jcuda.0.8.jar pre \
purge_out.txt \
purge_out.hic.part <(cat out_JBAT.log  \
| grep PRE_C_SIZE | awk '{print $2" "$3}')) \
&& (mv purge_out.hic.part purge_out.hic)

java -jar -Xmx32G /path/to/software/juicer_tools.1.9.9_jcuda.0.8.jar pre \
purge_out.txt \
purge_out.hic.part \
scaffolds_final.chrom.sizes 

(java -jar -Xmx32G juicer_tools.1.9.9_jcuda.0.8.jar pre out_JBAT.txt out_JBAT.hic.part \
<(cat out_JBAT.log  | grep PRE_C_SIZE | awk '{print $2" "$3}')) \
&& (mv out_JBAT.hic.part out_JBAT.hic)






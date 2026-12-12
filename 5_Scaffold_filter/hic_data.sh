# conda activate genome_assembly
samtools view -@ 10 -F 2316 -q 30 hic_align/major.sorted.bam | awk 'BEGIN{OFS="\t"}{ \
    c1=$3; p1=$4; c2=$7; if(c2=="=") c2=c1; p2=$8; \
    # 核心：提取 Chr_ 后的数字，确保 c1 的编号 <= c2 的编号
    split(c1, a, "_"); n1=a[2]+0; \
    split(c2, b, "_"); n2=b[2]+0; \
    if (n1 > n2) { \
        tmpc=c1; tmpp=p1; c1=c2; p1=p2; c2=tmpc; p2=tmpp; \
    } \
    print 0, c1, p1, 0, 0, c2, p2, 1 \
}' | sort --parallel=10 -S 15G -k2,2V -k6,6V -k3,3n -k7,7n > major.pre_hic.fixed.txt

java -Xmx32G -jar /path/to/software/juicer_tools.1.9.9_jcuda.0.8.jar pre \
major.pre_hic.fixed.txt \
major.hic \
major.chrom.sizes


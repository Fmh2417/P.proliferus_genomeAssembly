# 1. 提取基因区域 (Gene)
awk '$3=="gene"' /path/to/project/genome_adj/14_GeneAnnotation/Paragonimus_proliferus.sort.gff3 | cut -f1,4,5,7,9 | sed 's/ID=//' > genes.bed

# 2. 提取外显子区域 (Exon)
awk '$3=="exon"' /path/to/project/genome_adj/14_GeneAnnotation/Paragonimus_proliferus.sort.gff3 | cut -f1,4,5,7,9 | sed 's/Parent=//' > exons.bed

# 3. 生成内含子区域 (Intron)
# 逻辑：从基因区域中减去外显子区域
bedtools subtract -a genes.bed -b exons.bed > introns.bed

# 4. 中间的间隔区域
bedtools complement -i genes.bed -g major.fasta.size > intergenic.bed


# 准备插入信息
awk 'NR>3 {print $5"\t"($6-1)"\t"$7"\t"$10"\t"$2"\t"$11}' \
/path/to/project/genome_adj/6_Repeat_2/major.fasta.out > \
repeats_with_kimura.bed

# 计算掉进内含子的重复序列
bedtools intersect -a repeats_with_kimura.bed -b introns.bed -wa -wb > repeats_in_introns.txt

# 计算掉进外显子的重复序列
bedtools intersect -a repeats_with_kimura.bed -b exons.bed -wa -wb > repeats_in_exons.txt

# 计算掉进间隔区的重复序列
bedtools intersect -a repeats_with_kimura.bed -b intergenic.bed -wa -wb > repeats_in_intergenic.txt

cat repeats_in_intergenic.txt | wc -l
cat repeats_in_introns.txt | wc -l
cat repeats_in_exons.txt | wc -l

# 为间区文件增加唯一 ID 列 (第4列)
awk '{print $1"\t"$2"\t"$3"\t"NR}' intergenic.bed > intergenic_with_id.bed

# 2. 计算每个间区内 Repeat 的精确重叠长度
# -a 是间区，-b 是重复序列，-wo 会在最后一列输出重叠的碱基数
bedtools intersect -a intergenic_with_id.bed -b repeats_with_kimura.bed -wo > intergenic_repeat_overlap.txt

# 3. 汇总每个间区的 Repeat 总长度
# $4 是间区 ID, $13 是该行 Repeat 与该间区重叠的碱基数
awk '{sum[$4]+=$11} END {for (i in sum) print i"\t"sum[i]}' intergenic_repeat_overlap.txt > repeat_sum_per_intergenic.txt

awk '{print $4"\t"($3-$2)}' intergenic_with_id.bed > intergenic_total_lengths.txt
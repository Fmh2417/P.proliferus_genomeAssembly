mkdir -p /path/to/project/genome_adj/TE_TSS_Distance
cd /path/to/project/genome_adj/TE_TSS_Distance
TE_OUT="/path/to/project/genome_adj/6_Repeat_2/major.fasta.out"
GFF3="/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.gff3"

awk 'BEGIN{OFS="\t"} $3=="gene" {
    if ($7 == "+") {
        print $1, $4-1, $4, $9, ".", $7
    } else if ($7 == "-") {
        print $1, $5-1, $5, $9, ".", $7
    }
}' /path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.gff3 | sort -k1,1 -k2,2n > P_proliferus_TSS.bed

# 检查一下是否成功提取 (应该看到：chr  start  end  gene_id  .  strand)
head -n 5 P_proliferus_TSS.bed


# 1. 跳过 .out 文件的开头 3 行表头
tail -n +4 /path/to/project/genome_adj/6_Repeat_2/major.fasta.out > temp.out

# 2. 提取“年轻爆发组” (LTR/Gypsy 和 DNA/MULE-MuDR，且 Divergence < 5.0)
# 注意：.out 文件的第5、6、7列分别是 chr, start, end；第2列是 Divergence；第11列是 Class/Family
awk 'BEGIN{OFS="\t"} ($11 ~ /LTR\/Gypsy/ || $11 ~ /DNA\/MULE-MuDR/) && $2 < 5.0 {
    print $5, $6, $7, $10, $2, $9
}' temp.out | sort -k1,1 -k2,2n > Young_Burst_TEs.bed

# 3. 提取“古老背景组” (任意 TE，只要 Divergence > 15.0)
awk 'BEGIN{OFS="\t"} $2 > 15.0 {
    print $5, $6, $7, $10, $2, $9
}' temp.out | sort -k1,1 -k2,2n > Ancient_TEs.bed

# 检查一下是否成功提取 (应该看到：chr  start  end  TE_name  div  strand)
echo "Young TEs count: $(wc -l < Young_Burst_TEs.bed)"
echo "Ancient TEs count: $(wc -l < Ancient_TEs.bed)"

# 确保你安装了 bedtools (如果 conda 环境里没有，请先 conda install bedtools)

# 1. 计算年轻 TE 到 TSS 的距离
# -d 参数会在最后加上一列距离 (0 表示重叠，正数表示距离 bp)
# -t first 表示如果遇到多个一样近的，只取第一个
bedtools closest -a Young_Burst_TEs.bed -b P_proliferus_TSS.bed -d -t first > Dist_Young_to_TSS.txt

# 2. 计算古老 TE 到 TSS 的距离
bedtools closest -a Ancient_TEs.bed -b P_proliferus_TSS.bed -d -t first > Dist_Ancient_to_TSS.txt

# 提取最后一列（纯距离数字），方便导入 R 语言画图
awk '{print $NF}' Dist_Young_to_TSS.txt > dist_young.txt
awk '{print $NF}' Dist_Ancient_to_TSS.txt > dist_old.txt









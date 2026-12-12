mkdir -p /path/to/project/genome_adj/6_Repeat_2/Repeat_analyze/TE_TSS_Distance
cd /path/to/project/genome_adj/6_Repeat_2/Repeat_analyze/TE_TSS_Distance

TE_OUT="/path/to/project/genome_adj/6_Repeat_2/major.fasta.out"
DIVSUM="/path/to/project/genome_adj/6_Repeat_2/major.divsum"
GFF3="/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.gff3"
ALIGN="/path/to/project/genome_adj/6_Repeat_2/major.fasta.align"

awk 'BEGIN{OFS="\t"}
$3=="gene"{
    id=$9
    if (match($9,/ID=[^;]+/)) {
        id=substr($9,RSTART+3,RLENGTH-3)
    }
    if ($7=="+") {
        print $1, $4-1, $4, id, ".", $7
    } else if ($7=="-") {
        print $1, $5-1, $5, id, ".", $7
    }
}' "$GFF3" | sort -k1,1 -k2,2n > P_proliferus_TSS.bed

head -n 5 P_proliferus_TSS.bed

# 提取出kimura对应的TE的信息
awk 'BEGIN{FS=OFS="\t"}
$1=="Class" {p=1; next}
$1=="-----" {next}
p && NF>=5 {
    print $2, $1, $5
}
/^Div / {exit}
' "$DIVSUM" > family_kimura.tsv

# 提取基因组坐标
tail -n +4 "$TE_OUT" | \
awk 'BEGIN{OFS="\t"} NF>=15 {
    print $10, $11, $5, $6-1, $7, $9
}' > te_hits_raw.tsv

# 进行匹配
awk 'BEGIN{FS=OFS="\t"}
FNR==NR{
    key=$1"\t"$2
    kimura[key]=$3
    next
}
{
    key=$1"\t"$2
    if (key in kimura) {
        print $3, $4, $5, $1 "|" $2 "|Kimura=" kimura[key], kimura[key], $6
    }
}' family_kimura.tsv te_hits_raw.tsv > te_hits_with_kimura.bed


# 提取年轻的LTR
awk 'BEGIN{FS=OFS="\t"}
($4 ~ /LTR\/Gypsy/ || $4 ~ /LTR\/Pao/) && $5 < 5 {
    print $1, $2, $3, $4, ".", $6
}' te_hits_with_kimura.bed | sort -k1,1 -k2,2n > Young_Burst_TEs.bed

# 提取老年的LTR
awk 'BEGIN{FS=OFS="\t"}
($4 ~ /LTR\/Gypsy/ || $4 ~ /LTR\/Pao/) && $5 > 20 {
    print $1, $2, $3, $4, ".", $6
}' te_hits_with_kimura.bed | sort -k1,1 -k2,2n > Ancient_TEs.bed


echo "Young TEs count: $(wc -l < Young_Burst_TEs.bed)"
echo "Ancient TEs count: $(wc -l < Ancient_TEs.bed)"

head -n 5 Young_Burst_TEs.bed
head -n 5 Ancient_TEs.bed


bedtools closest -a Young_Burst_TEs.bed   -b P_proliferus_TSS.bed -d -t first > Dist_Young_to_TSS.txt
bedtools closest -a Ancient_TEs.bed -b P_proliferus_TSS.bed -d -t first > Dist_Ancient_to_TSS.txt

awk '{print $NF}' Dist_Young_to_TSS.txt > dist_young.txt
awk '{print $NF}' Dist_Ancient_to_TSS.txt > dist_old.txt

head dist_young.txt
head dist_old.txt

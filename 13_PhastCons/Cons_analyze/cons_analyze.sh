cd /path/to/project/genome_adj/13_PhastCons/Cons_analyze
ln -s /path/to/project/genome_adj/circleplot/bed_cons
ln -s /path/to/project/genome_adj/circleplot/windows.bed
ln -s /path/to/project/genome_adj/circleplot/bedCsons.bed

# 计算多少bp的保守区域
awk '{sum += ($3 - $2)} END {print "Total Conserved Length: " sum " bp"}' bedCsons.bed

# 计算该区域内有多少gene
awk '$3=="gene" {print $1"\t"$4-1"\t"$5"\t"$9}' /path/to/project/genome_adj/14_GeneAnnotation/Paragonimus_proliferus.sort.gff3 > major_genes.bed
bedtools intersect -a major_genes.bed -b bedCsons.bed -u > conserved_genes_list.txt

# 计算不保守区域的基因
bedtools intersect -a major_genes.bed -b bedCsons.bed -v > lineage_specific_genes.txt

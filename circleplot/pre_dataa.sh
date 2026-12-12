# 染色体数据
ln -s /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.fai
cat major.fasta.fai | awk '{print $1"\t"$2}' > major.fasta.size

cat bed_cons/* > bedCsons.bed


cat /path/to/project/genome_adj/14_GeneAnnotation/Paragonimus_proliferus.sort.gff3 | \
grep -v '#' | awk '$3=="exon" {print}' | awk '{print $1"\t"$4"\t"$5}' > genes_loc.txt


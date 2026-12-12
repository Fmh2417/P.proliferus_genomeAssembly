# conda activate genome_assembly3
mkdir -p Genewise
mkdir -p Proteinfile
mkdir -p DNAfile

cat besthit2.txt | while read line
do
    protein=$(echo "$line" | awk '{print $1}')
    chr=$(echo "$line" | awk '{print $2}')
    start=$(echo "$line" | awk '{print $3}')
    end=$(echo "$line" | awk '{print $4}')
    # 提取基因组区域
    samtools faidx /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked "${chr}:${start}-${end}" > "DNAfile/dna_${protein}.fasta"
    # 提取蛋白质序列
    awk -v prot="${protein}" '
    /^>/ {if ($0 ~ "^>" prot) {print; getline; while (!/^>/) {print; if (getline <= 0) break}}}
    ' protein.faa  > "Proteinfile/protein_${protein}.faa"
    # 运行GeneWise
    genewise "Proteinfile/protein_${protein}.faa" "DNAfile/dna_${protein}.fasta" -both -gff > "Genewise/genewise_${protein}.gff"
done

cat Genewise/* | grep -v '//' | awk 'BEGIN {OFS="\t"} {$2="GeneWise_P_skrjabini_miyazakii"; print}' > P_skrjabini_miyazakii.gff3

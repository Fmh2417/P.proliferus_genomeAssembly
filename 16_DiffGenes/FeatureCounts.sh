count_path="/path/to/project/genome_adj/16_DiffGenes/FeatureCount_version7"
mkdir -p ${count_path}

ls /path/to/project/RNA_seq/Clean_data | cut -d '_' -f1 | uniq | while read file
do
featureCounts -T 8 -p -a /path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.gff3 -t gene -g ID  -o ${count_path}/${file}_counts.txt /path/to/project/genome_adj/12_RNAseq/EVM_bam/${file}_sorted.bam
done

# conda activate genome
ln -s /path/to/project/genome_adj/6_Repeat_2/Repeat_analyze/major.fasta.size > genome.size
bedtools slop -i expanded_genes.bed -g genome.size -b 20000 > expanded_20kb.bed
bedtools slop -i background_genes.bed -g genome.size -b 20000 > background_20kb.bed

bedtools intersect -u -a expanded_20kb.bed -b young_LTR_familyKimura_lt5.bed > expanded_with_ltr_20kb.bed
bedtools intersect -u -a background_20kb.bed -b young_LTR_familyKimura_lt5.bed > background_with_ltr_20kb.bed



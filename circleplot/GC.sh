bedtools makewindows -g major.fasta.size -w 1000000 > windows.bed
bedtools nuc -fi /path/to/project/genome_adj/5_Scaffold_filter/major.fasta -bed windows.bed > gc_content_output.txt

ln -s /path/to/project/genome_adj/13_PhastCons/wig
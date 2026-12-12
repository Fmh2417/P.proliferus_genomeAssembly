#conda activate genome_assembly
minimap2 -xasm20 ../2_Pilon/pilon_output_3/pilon_output.fasta /path/to/project/2025_3_5/jsc1.HiFi.filt.fastq -t 20 | gzip -c - > nd.asm.paf.gz
pbcstat nd.asm.paf.gz 
calcuts PB.stat > nd.cutoffs 

split_fa ../2_Pilon/pilon_output_3/pilon_output.fasta > nd.asm.split.fasta
minimap2 -xasm5 -t 20 -DP nd.asm.split.fasta nd.asm.split.fasta | gzip -c - > nd.asm.split.paf.gz
purge_dups -2 -T cutoffs -c PB.base.cov -a 80  nd.asm.split.paf.gz > dups.bed
get_seqs -e dups.bed ../2_Pilon/pilon_output_3/pilon_output.fasta

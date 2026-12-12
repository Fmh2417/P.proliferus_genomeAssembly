# conda activate genome_assembly2
#stringtie ../7_RNA_align/hisat2/jsc_sorted.bam -o transcripts.gtf -p 16
#samtools faidx ../5_Scaffold_filter/major.fasta
#gffread transcripts.gtf -g ../5_Scaffold_filter/major.fasta -w transcripts.fa

#gtf_genome_to_cdna_fasta.pl /path/to/project/genome_adj/8_Stringtie/transcripts.gtf #/path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked > #/path/to/project/genome_adj/8_Stringtie/transcripts.fasta
#gtf_to_alignment_gff3.pl /path/to/project/genome_adj/8_Stringtie/transcripts.gtf > #/path/to/project/genome_adj/8_Stringtie/transcripts.gff3
#TransDecoder.LongOrfs -t /path/to/project/genome_adj/8_Stringtie/transcripts.fasta
#TransDecoder.Predict -t /path/to/project/genome_adj/8_Stringtie/transcripts.fasta
#cdna_alignment_orf_to_genome_orf.pl transcripts.fasta.transdecoder.gff3 /path/to/project/genome_adj/8_Stringtie/transcripts.gff3 #/path/to/project/genome_adj/8_Stringtie/transcripts.fasta > /path/to/project/genome_adj/8#_Stringtie/transcripts.fasta.transdecoder.genome.gff3
 	
stringtie ../7_RNA_align/hisat2/jsc_sorted.bam -j 12 -c 12 -f 0.5 -m 300 --conservative -L -o transcripts_med.gtf -p 16
gffread transcripts_med.gtf -g ../5_Scaffold_filter/major.fasta.masked -w transcripts_med.fa

# conda activate genome_assembly3
gtf_genome_to_cdna_fasta.pl transcripts_med.gtf /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked > transcripts.fasta
gtf_to_alignment_gff3.pl transcripts_med.gtf > transcripts.gff3
TransDecoder.LongOrfs -t transcripts.fasta
TransDecoder.Predict -t transcripts.fasta
cdna_alignment_orf_to_genome_orf.pl transcripts.fasta.transdecoder.gff3 transcripts.gff3 transcripts.fasta > transcripts.fasta.transdecoder.genome.gff3
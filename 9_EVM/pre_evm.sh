# conda activate genome_assembly3

# 同源预测蛋白文件
# 格式转化
cat /path/to/project/genome_adj/8_Blast/Paragonimus_heterotremus/Paragonimus_heterotremus_blastp.gff3 \
/path/to/project/genome_adj/8_Blast/Paragonimus_kellicotti/Paragonimus_kellicotti_blastp.gff3 \
/path/to/project/genome_adj/8_Blast/Paragonimus_skrjabini_miyazakii/Paragonimus_skrjabini_miyazakii_blastp.gff3 \
/path/to/project/genome_adj/8_Blast/Paragonimus_westermani/Paragonimus_westermani_blastp.gff3 > evm_blast.gff3

# augustus
/path/to/software/miniconda/envs/genome_assembly3/opt/evidencemodeler-2.1.0/EvmUtils/misc/augustus_GTF_to_EVM_GFF3.pl /path/to/project/genome_adj/8_Augustus/Augustus.gff > /path/to/project/genome_adj/8_Augustus/Augustus.gff3

# snap
/path/to/software/miniconda/envs/genome_assembly3/opt/evidencemodeler-2.1.0/EvmUtils/misc/SNAP_ExonEtermEinitEsngl_gff_to_gff3.pl /path/to/project/genome_adj/8_Snap/snap.gff > /path/to/project/genome_adj/8_Snap/snap.gff3

# GlimmerHMM
/path/to/software/miniconda/envs/genome_assembly3/opt/evidencemodeler-2.1.0/EvmUtils/misc/glimmerHMM_to_GFF3.pl /path/to/project/genome_adj/8_GlimmerHMM/GlimmerHMM.gff > /path/to/project/genome_adj/8_GlimmerHMM/GlimmerHMM.gff3 

# Stringtie
gtf_genome_to_cdna_fasta.pl /path/to/project/genome_adj/8_Stringtie/transcripts.gtf /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked > /path/to/project/genome_adj/8_Stringtie/transcripts.fasta
gtf_to_alignment_gff3.pl /path/to/project/genome_adj/8_Stringtie/transcripts.gtf > /path/to/project/genome_adj/8_Stringtie/transcripts.gff3
TransDecoder.LongOrfs -t /path/to/project/genome_adj/8_Stringtie/transcripts.fasta
TransDecoder.Predict -t /path/to/project/genome_adj/8_Stringtie/transcripts.fasta
cdna_alignment_orf_to_genome_orf.pl transcripts.fasta.transdecoder.gff3 /path/to/project/genome_adj/8_Stringtie/transcripts.gff3 /path/to/project/genome_adj/8_Stringtie/transcripts.fasta > /path/to/project/genome_adj/8_Stringtie/transcripts.fasta.transdecoder.genome.gff3

cat /path/to/project/genome_adj/8_Augustus/Augustus.gff3 /path/to/project/genome_adj/8_GlimmerHMM/GlimmerHMM.gff3  /path/to/project/genome_adj/8_Snap/snap.gff3 > evm_denovo.gff3

cp /path/to/project/genome_adj/8_Stringtie/transcripts.fasta.transdecoder.genome.gff3 evm_rna.gff3


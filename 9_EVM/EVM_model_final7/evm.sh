# conda activate genome_assembly3

cat /path/to/project/genome_adj/8_Augustus/Augustus.gff3 \
/path/to/project/genome_adj/8_Snap/snap.gff3 \
/path/to/project/genome_adj/8_braker3/Braker.gff3 > evm_denovo.gff3

cat /path/to/project/genome_adj/8_Stringtie/transcripts.fasta.transdecoder.genome.gff3 \
/path/to/project/genome_adj/8_Trinity/PASA_Salmon2/PASA.sqlite.pasa_assemblies.gff3 > evm_rna.gff3

cat /path/to/project/genome_adj/8_Blast/Paragonimus_heterotremus/P_heterotremus.gff3 \
/path/to/project/genome_adj/8_Blast/Paragonimus_kellicotti/P_kellicotti.gff3 \
/path/to/project/genome_adj/8_Blast/Paragonimus_skrjabini_miyazakii/P_skrjabini_miyazakii.gff3 \
/path/to/project/genome_adj/8_Blast/Paragonimus_westermani/P_westermani.gff3 > evm_blast.gff3

/path/to/software/miniconda/envs/genome_assembly3/opt/evidencemodeler-2.1.0/EVidenceModeler \
--genome /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked \
--sample_id evm_out \
--weights weights_protein.txt \
--protein_alignments evm_blast.gff3 \
--gene_predictions evm_denovo.gff3 \
--transcript_alignments evm_rna.gff3 \
--segmentSize 100000 \
--overlapSize 10000 \
--CPU 15



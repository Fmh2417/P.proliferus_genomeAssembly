# conda activate genome

#ln -s /path/to/project/Swi_DB/uniprot_sprot.fasta protein.faa

#diamond makedb --in /path/to/project/genome_adj/5_Scaffold_filter/major.fasta -d major_diamond

diamond blastx -q protein.faa \
-d /path/to/project/genome_adj/5_Scaffold_filter/major.fasta \
--out uniprot_diamond.txt --outfmt 6 --evalue 1e-5 --threads 20


# conda activate genome

ln -s /path/to/project/Swi_DB/uniprot_sprot.fasta protein.faa

tblastn -query protein.faa -db /path/to/project/genome_adj/5_Scaffold_filter/major_db -outfmt 6 -evalue 1e-5 -out uniprot_blastp.txt


# conda activate genome

ln -s /path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.pep protein.faa

tblastn -query protein.faa -db /path/to/project/genome_adj/5_Scaffold_filter/major_db -outfmt 6 -evalue 1e-5 -out Paragonimus_westermani_blastp.txt

python /path/to/software/genomeGTFtools-master/blast2gff.py \
-b Paragonimus_westermani_blastp.txt \
-p TBLASTN_Paragonimus_westermani \
-t match_part -e 1e-5 -s 100 > Paragonimus_westermani_blastp.gff3

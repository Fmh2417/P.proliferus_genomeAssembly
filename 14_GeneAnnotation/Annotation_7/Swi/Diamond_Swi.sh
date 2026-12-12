# conda activate genome
diamond makedb --in /path/to/project/Swi_DB/uniprot_sprot.fasta -d swissprot
cat /path/to/project/genome_adj/9_EVM/EVM_model_final2/PASA/pasa.pep | sed 's/\*//g'  | sed '/^>/!s/\.//g' > clean.pep

diamond blastp \
    --query clean.pep \
    --db swissprot \
    --out blast_annotation.tsv \
    --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp stitle \
    --sensitive \
    --max-target-seqs 1 \
    --evalue 1e-5 \
    --block-size 8.0 \
    --index-chunks 1 \
    --threads 20


cat /path/to/project/Swi_DB/uniprot_sprot.fasta | grep '>' | head | sed 's/ OX=/@/g' | cut -d '@' -f1 | sed 's/>//g' | sed 's/ /\t/' > Annotation.txt




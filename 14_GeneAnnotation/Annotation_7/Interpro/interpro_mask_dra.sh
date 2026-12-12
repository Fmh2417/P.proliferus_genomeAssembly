# conda activate interpro
cat /path/to/project/genome_adj/9_EVM/EVM_model_final7/PASA/pasa.pep | sed 's/\*//g'  | sed '/^>/!s/\.//g' > clean.pep

/path/to/software/interproscan-5.73-104.0/./interproscan.sh \
-i clean.pep \
-f TSV,XML,GFF3 \
-b interpro_results \
-goterms \
-iprlookup \
-pa \
-cpu 4 \
-dra 

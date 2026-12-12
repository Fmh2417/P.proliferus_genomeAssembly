mafft --maxiterate 1000 --localpair OG0000009_adj.pep > OG0000009_all.aln.fa
trimal -in OG0000009_all.aln.fa -out OG0000009_all.trim.fa -automated1
iqtree -s OG0000009_all.trim.fa -m MFP -bb 1000 -alrt 1000 -nt 10 

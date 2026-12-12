mafft --maxiterate 1000 --localpair OG0000005_adj.pep > OG0000005_all.aln.fa
trimal -in OG0000005_all.aln.fa -out OG0000005_all.trim.fa -automated1
iqtree -s OG0000005_all.trim.fa -m MFP -bb 1000 -alrt 1000 -nt 10 

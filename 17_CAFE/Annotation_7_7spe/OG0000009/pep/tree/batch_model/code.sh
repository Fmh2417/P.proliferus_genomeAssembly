# conda activate genome
cat clade2.txt clade2_bg.txt > all_ids.txt
seqkit grep -f all_ids.txt /path/to/project/genome_adj/19_kaks/cds2/all.cds > og9.sel.cds.fa
seqkit grep -f all_ids.txt /path/to/project/genome_adj/19_kaks/pep2/all.pep > og9.sel.pep.fa
mafft --auto og9.sel.pep.fa > og9.sel.pep.aln.fa
pal2nal.pl og9.sel.pep.aln.fa og9.sel.cds.fa -output paml > og9.codon.phy

codeml branchsite_alt.ctl
codeml branchsite_null.ctl

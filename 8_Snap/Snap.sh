# conda activate genome_assembly3
#snap /path/to/software/miniconda/envs/genome_assembly3/share/snap/HMM/minimal.hmm \
#/path/to/project/genome_adj/6_Repeat_2/major.fasta.masked -gff > snap.gff


#snap /path/to/software/miniconda/envs/genome_assembly3/share/snap/HMM/minimal.hmm \
#/path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked -gff > snap2.gff

snap /path/to/software/miniconda/envs/genome_assembly3/share/snap/HMM/minimal.hmm -lcmask \
/path/to/project/genome_adj/6_Repeat_2/major.fasta.masked -gff > snap3.gff
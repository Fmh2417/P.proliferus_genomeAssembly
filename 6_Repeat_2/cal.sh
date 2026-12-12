# conda activate genome_assembly
perl $CONDA_PREFIX/share/RepeatMasker/util/calcDivergenceFromAlign.pl -s major.divsum major.fasta.align
awk '/^Div / {p=1} p {print} /^\s*$/ && p {p=0}' major.divsum > major.divsum_split.txt

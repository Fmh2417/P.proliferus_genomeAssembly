# conda activate signalp
#awk '/^>/ {print $0} !/^>/ {gsub(/[^A-Z]/, "", $0); print $0}' /path/to/project/genome_adj/14_GeneAnnotation/ppro.pep > strict_clean.fasta
signalp6 \
--fasta /path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.pep \
         --output_dir signalp_out_version7 \
         --format txt \
         --organism euk \
         --mode fast

# conda activate signalp
tmhmm /path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.pep > tmhmm_output.txt

cat tmhmm_output.txt | grep 'Number of predicted TMHs:  0' | awk '{print $2}' > no_tmh_ids.txt

Rscript ES_intersect.R

seqkit grep -f ES_protein.txt /path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.pep > ES_protein.faa

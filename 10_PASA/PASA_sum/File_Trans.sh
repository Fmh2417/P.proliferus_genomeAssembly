# conda activate genome_assembly2
#cat /path/to/project/genome_adj/10_PASA/PASA.sqlite.gene_structures_post_PASA_updates.140750.gff3 > PASA.gff3


GENOME_FASTA="/path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked"
GFF3_FILE="final_annotation.gff3"

# CDS
gffread "${GFF3_FILE}" -g "${GENOME_FASTA}" -x final_annotation.cds.fasta

# PEP
gffread "${GFF3_FILE}" -g "${GENOME_FASTA}" -y final_annotation.pep.fasta


#conda activate genome_assembly
cd /path/to/project/genome_adj/8_braker3
#cat /path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.pep \
#/path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.pep \
#/path/to/project/Genomes/Paragonimus_skrjabini_miyazakii/Paragonimus_skrjabini_miyazakii.pep \
#/path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.pep | sed 's/\*//g' > protein_evidence.fasta

#cd-hit -i protein_evidence.fasta -o protein_evidence_clean.fasta -c 1.0 -M 0

/path/to/software/BRAKER/BRAKER-master/scripts/braker.pl \
  --genome=/path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked \
  --bam=../7_RNA_align/hisat2/jsc_sorted.bam \
  --gff3 \
  --prot_seq=protein_evidence_clean.fasta \
  --softmasking \
  --species=pp_braker \
  --threads=20 \
  --workingdir=/path/to/project/genome_adj/8_braker3

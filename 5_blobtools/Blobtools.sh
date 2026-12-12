# genome_assembly2
ln -s /path/to/project/genome_adj/5_Scaffold_filter/major.fasta
minimap2 -t 25 -ax map-pb major.fasta ../../2025_3_5/jsc1.HiFi.filt.fastq > aln.sam
samtools view -bS aln.sam | samtools sort -@ 20 -o aln.sorted.bam
samtools index aln.sorted.bam
diamond makedb --in uniprot_sprot.fasta -d uniprot_sprot
diamond blastx -d uniprot_sprot -q major.fasta -o diamond.out --sensitive -f 6 -k 1 -p 8
# conda activate  genome_assembly
blobtools2 addtax \
  --fasta major.fasta \
  --bam aln.sorted.bam \
  --tax diamond.out \
  --taxdump taxdump/

blobtools create \
  -i major.fasta \
  -b aln.sorted.bam \
  -t diamond.out \
  --nodes taxdump/nodes.dmp \
  --names taxdump/names.dmp \
  -o major_blobDB

blobtools create \
  -i major.fasta \
  -b aln.sorted.bam \
  -t diamond.out \
  -o major_blobDB



blobtools view -i major_blobDB.blobDB.json
blobtools plot -i major_blobDB.blobDB.json

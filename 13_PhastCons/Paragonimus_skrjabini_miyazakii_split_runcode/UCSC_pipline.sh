# conda activate genome_assembly3
mkdir ../Paragonimus_skrjabini_miyazakii_axt
lastz ../major_split/@x /path/to/project/Genomes/Paragonimus_skrjabini_miyazakii/Paragonimus_skrjabini_miyazakii.fna.masked O=400 E=30 K=3000 L=3000 H=2200 T=1  --format=axt --ambiguous=n --ambiguous=iupac > ../Paragonimus_skrjabini_miyazakii_axt/@y.axt

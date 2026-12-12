# conda activate genome_assembly3
mkdir ../Fasciola_hepatica_axt
lastz ../major_split/@x /path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.fna.masked O=400 E=30 K=3000 L=3000 H=2200 T=1  --format=axt --ambiguous=n --ambiguous=iupac > ../Fasciola_hepatica_axt/@y.axt

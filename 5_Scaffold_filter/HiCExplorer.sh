# conda activate hicanalyze
mkdir cool_file/
hic2cool convert major.hic cool_file/major.cool
cooler ls cool_file/major.mcool
cooler balance cool_file/major.mcool::/resolutions/50000

hicPlotMatrix \
  --matrix cool_file/major.mcool::/resolutions/500000 \
  --outFileName cool_file/major_all_500kb_heatmap.pdf \
  --log1p \
  --colorMap YlOrRd

hicPlotMatrix \
  --matrix cool_file/major.mcool::/resolutions/500000 \
  --outFileName cool_file/major_Chrs_500kb_heatmap.pdf \
  --log1p \
  --perChromosome \
  --colorMap YlOrRd
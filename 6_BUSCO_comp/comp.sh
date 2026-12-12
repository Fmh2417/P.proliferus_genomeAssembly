#conda activate metawrap
rm -r busco_summary_all/
mkdir busco_summary_all/

ln -s /path/to/project/genome_adj/5_Scaffold_filter/major_busco_euk/short_summary.specific.eukaryota_odb12.major_busco_euk.txt busco_summary_all/short_summary.specific.eukaryota_odb12.Paragonimus_proliferus.txt

ln -s /path/to/project/Genomes/Paragonimus_heterotremus/major_busco_euk/short_summary.specific.eukaryota_odb12.major_busco_euk.txt busco_summary_all/short_summary.specific.eukaryota_odb12.Paragonimus_heterotremus.txt

ln -s /path/to/project/Genomes/Paragonimus_kellicotti/major_busco_euk/short_summary.specific.eukaryota_odb12.major_busco_euk.txt busco_summary_all/short_summary.specific.eukaryota_odb12.Paragonimus_kellicotti.txt

ln -s /path/to/project/Genomes/Paragonimus_skrjabini_miyazakii/major_busco_euk/short_summary.specific.eukaryota_odb12.major_busco_euk.txt busco_summary_all/short_summary.specific.eukaryota_odb12.Paragonimus_skrjabini_miyazakii.txt

ln -s /path/to/project/Genomes/Paragonimus_westermani/major_busco_euk/short_summary.specific.eukaryota_odb12.major_busco_euk.txt busco_summary_all/short_summary.specific.eukaryota_odb12.Paragonimus_westermani.txt

generate_plot.py -wd ./busco_summary_all



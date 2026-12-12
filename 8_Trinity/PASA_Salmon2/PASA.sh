# conda activate genome_assembly3
# 对GFF3文件进行初步完整性验证
#stringtie_path="/path/to/project/genome_final_data/11_Stringtie"
#/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/misc_utilities/gtf_to_gff3_format.pl ${stringtie_path}/transcripts.gtf > ${stringtie_path}/transcripts.gff3
#/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/misc_utilities/pasa_gff3_validator.pl ${stringtie_path}/transcripts.gff3

# 建立索引
#gmap_build -D /path/to/project/genome_adj/5_Scaffold_filter \
#-d major.fasta.masked.gmap \
#/path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked

# 生成sqlite文件,先不使用UniVec的，不靠谱也没有必要
/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/Launch_PASA_pipeline.pl \
-c alignAssembly.config \
-C -R \
-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked \
-t hiq.cds \
--ALIGNERS blat,gmap --CPU 20

echo "Step 1 is done"

# sqlite文件留一个备份
cp PASA.sqlite PASA_backup.sqlite

# 更新 SQLite 数据库文件
/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/scripts/Load_Current_Gene_Annotations.dbi  \
-c alignAssembly.config \
-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked  \
-P Exonerate.gff3

echo "Step 2 is done"

##比较注释比较并更新的gff3文件##
/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/Launch_PASA_pipeline.pl \
-c annotCompare.config -A \
-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked \
-t hiq.cds \
--CPU 20

echo "Step 3 is done"


# 建立索引
#gmap_build -D /path/to/project/genome_adj/5_Scaffold_filter \
#-d major.fasta.masked.gmap \
#/path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked

ln -s /path/to/project/genome_adj/8_Trinity/Trinity_result/Trinity_dedup.fasta
ln -s /path/to/project/genome_adj/9_EVM/EVM_model3/evm_out.EVM.gff3

# 生成sqlite文件
#/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/Launch_PASA_pipeline.pl \
#-c alignAssembly.config \
#-C -R \
#-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked \
#-t Trinity_dedup.fasta \
#--ALIGNERS blat,gmap --CPU 20

#echo "Step 1 is done"

# sqlite文件留一个备份
#cp PASA.sqlite PASA_backup.sqlite
cp PASA_backup.sqlite PASA.sqlite 
# 更新 SQLite 数据库文件
/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/scripts/Load_Current_Gene_Annotations.dbi  \
-c alignAssembly.config \
-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked  \
-P evm_out.EVM.gff3

echo "Step 2 is done"

##比较注释比较并更新的gff3文件##
/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/Launch_PASA_pipeline.pl \
-c annotCompare.config -A \
-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked \
-t Trinity_dedup.fasta \
--CPU 20

echo "Step 3 is done"

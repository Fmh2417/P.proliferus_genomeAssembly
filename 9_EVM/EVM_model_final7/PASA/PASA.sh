# conda activate genome_assembly3
# 对GFF3文件进行初步完整性验证

/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/Launch_PASA_pipeline.pl \
-c alignAssembly.config \
-C -R \
-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked \
-t ../evm_out.EVM.cds \
--ALIGNERS blat,gmap --CPU 20

#echo "Step 1 is done"

# sqlite文件留一个备份
#cp PASA.sqlite PASA_backup.sqlite

# 更新 SQLite 数据库文件
/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/scripts/Load_Current_Gene_Annotations.dbi  \
-c alignAssembly.config \
-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked  \
-P ../evm_out.EVM.gff3

#echo "Step 2 is done"

##比较注释比较并更新的gff3文件##
/path/to/software/miniconda/envs/genome_assembly3/opt/pasa-2.5.3/Launch_PASA_pipeline.pl \
-c annotCompare.config -A \
-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked \
-t ../evm_out.EVM.cds \
--CPU 20

echo "Step 3 is done"

# cds和pep文件转化
gffread PASA.sqlite.gene_structures_post_PASA_updates.55783.gff3 \
-g /path/to/project/genome_adj/5_Scaffold_filter/major.fasta \
-y pasa.pep \
-x pasa.cds

awk '/^>/ {if (seq) print seq; print $0; seq=""; next} {seq=seq $0} END {print seq}' pasa.pep | \
awk '!/^>/ {total++; if (substr($0,1,1)=="M") count++} END {print count, "/", total, "=", (count/total)*100 "%"}'

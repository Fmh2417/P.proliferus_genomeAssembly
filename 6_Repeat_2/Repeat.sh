# conda activate genome_assembly

# 第一步：构建 RepeatModeler 数据库
#BuildDatabase -name jsc_db /path/to/project/genome_adj/5_Scaffold_filter/major.fasta
# 第二步：运行 RepeatModeler 来自动识别重复序列
time RepeatModeler -LTRStruct -database jsc_db -threads 20

# 输出文件中会有这个：
#jsc_db-families.fa 

# 去冗余
#time cd-hit-est \
#    -i jsc_db-families.fa \
#    -o jsc_db-families.clean.fa \
#    -c 0.8 \
#    -aS 0.8 \
#    -d 0 \
#    -M 0 \
#    -T 20

# 第三步：生成对应的gff文件
time RepeatMasker -lib jsc_db-families.clean.fa -a -pa 20 -xsmall -gff ../5_Scaffold_filter/major.fasta -dir /path/to/project/genome_adj/6_Repeat_2


# 背景：有评分区域覆盖率 >= 50%
awk -F '\t' '$9 >= 0.5' \
/path/to/project/genome_adj/13_PhastCons/Cons_analyze/final_three_metrics.txt \
| sed -n 's/.*Name=\([^;]*\).*/\1/p' | sort -u \
> /path/to/project/genome_adj/13_PhastCons/Cons_analyze/background_genes_final.txt

# 前景：满足背景条件，且有评分部分中的保守元件比例 < 20%
awk -F '\t' '$9 >= 0.5 && ($10 / $9) < 0.2' \
/path/to/project/genome_adj/13_PhastCons/Cons_analyze/final_three_metrics.txt \
| sed -n 's/.*Name=\([^;]*\).*/\1/p' | sort -u \
> /path/to/project/genome_adj/13_PhastCons/Cons_analyze/foreground_genes_final.txt

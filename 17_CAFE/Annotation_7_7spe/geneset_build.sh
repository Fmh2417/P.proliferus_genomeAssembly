# 1. 提取可评估背景基因 ID (Background: 覆盖度 >= 0.5)
awk '$8 >= 0.5' gene_coverage.txt | sed -n 's/.*Name=\([^;]*\).*/\1/p' | sort -u > background_assessable_genes.txt

# 2. 提取真正有比对但低保守的前景基因 ID (Foreground: 0 < 覆盖度 < 0.2)
awk '$8 > 0 && $8 < 0.2' gene_coverage.txt | sed -n 's/.*Name=\([^;]*\).*/\1/p' | sort -u > foreground_lowcons_genes.txt

# 3. 提取排除的未比对缺口基因 ID (Unassessable Gaps: 覆盖度 == 0)
awk '$8 == 0' gene_coverage.txt | sed -n 's/.*Name=\([^;]*\).*/\1/p' | sort -u > unassessable_gaps_genes.txt

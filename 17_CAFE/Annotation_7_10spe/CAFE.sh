# conda activate evolution
awk 'BEGIN{FS="\t"; OFS="\t"} {
    if (NR == 1) {
        # 处理表头：增加 Desc，改 Orthogroup 为 FamilyID，去掉 Total
        printf "Desc\tFamilyID";
        for (i = 2; i < NF; i++) printf "\t%s", $i;
        print "";
    } else {
        # 处理数据：第一列内容重复两次（作为 Desc 和 FamilyID），去掉最后一列
        printf "%s\t%s", $1, $1;
        for (i = 2; i < NF; i++) printf "\t%s", $i;
        print "";
    }
}' /path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Orthogroups/Orthogroups.GeneCount.tsv > gene_families.txt

# Rscript tree.R

cafe5 -i gene_families.txt -t ultrametric_tree.txt -p -k 2 -o k2p

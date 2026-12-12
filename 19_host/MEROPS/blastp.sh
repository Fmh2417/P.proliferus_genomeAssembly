# conda activate genome
# 构建数据库
makeblastdb -in pepunit.lib.txt -dbtype prot -out merops_pepunit_db
blastp -query ../ES_protein.faa \
       -db merops_pepunit_db \
       -out ES_vs_MEROPS.tab \
       -outfmt 6 \
       -evalue 1e-5 \
       -num_threads 8 \
      -max_target_seqs 10

    sort -k1,1 -k11,11gr -k10,10g ES_vs_MEROPS.tab | \
    awk 'BEGIN{OFS="\t"}
         $12 >= 20 && !seen[$1]++ {print}' \
    > MEROPS_BestHit.tab

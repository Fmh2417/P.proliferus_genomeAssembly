ln -s /path/to/project/genome_adj/9_EVM/EVM_model_final7/PASA/PASA.sqlite.gene_structures_post_PASA_updates.55783.gff3 genome.gff3
python gff_gtf_making.py

sed -i 's/;5_prime_partial=true//g' Paragonimus_proliferus_init.gff3
sed -i 's/;3_prime_partial=true//g' Paragonimus_proliferus_init.gff3

awk -F'\t' 'BEGIN{OFS="\t"} 
{
    if($3=="mRNA") {
        # 提取 mRNA 的 ID 和 Name
        split($9, a, ";");
        for(i in a) {
            if(a[i] ~ /^ID=/) { id = substr(a[i], 4); }
            if(a[i] ~ /^Parent=/) { parent = substr(a[i], 8); }
        }
        # 打印一行 gene，坐标和 mRNA 一样
        print $1, $2, "gene", $4, $5, $6, $7, $8, "ID=" parent ";Name=" parent
    }
    print $0
}'  Paragonimus_proliferus_init.gff3  | grep -v '#' > Paragonimus_proliferus_patched.gff3

python gff_gtf_sorting.py

#grep -v "^#" Paragonimus_proliferus_init.gff3 | sort -t $'\t' -k1,1V -k4,4n -k5,5nr >> Paragonimus_proliferus.sort.gff3
#gt gff3 -sort -sortnum yes -tidy -retainids Paragonimus_proliferus_patched.gff3 > Paragonimus_proliferus.gff3
cat Paragonimus_proliferus_sort.gff3 | uniq > Paragonimus_proliferus_sort2.gff3

python fix_duplicates.py
python fix_id.py

awk '$2 < 0.05 {print $1}' Gamma_family_results.txt > sig_families.list
head -n 1 Gamma_change.tab > PPRO_sig_expanded.txt
grep -Fwf sig_families.list Gamma_change.tab | awk '$5 > 0' >> PPRO_sig_expanded.txt
wc -l PPRO_sig_expanded.txt

head -n 1 Gamma_change.tab > PPRO_REAL_expansion.txt
grep -Fwf sig_families.list Gamma_change.tab | awk '$4 > 0' >> PPRO_REAL_expansion.txt

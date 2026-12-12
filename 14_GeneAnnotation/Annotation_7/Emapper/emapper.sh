# conda activate salmon
cat /path/to/project/genome_adj/9_EVM/EVM_model_final7/PASA/pasa.pep | sed 's/\*//g'  | sed '/^>/!s/\.//g' > clean.pep

emapper.py -i clean.pep \
-o emapper_Anno \
-m diamond \
--cpu 5 \
--itype proteins \
--override
#--data_dir /path/to/database/eggnog_db/

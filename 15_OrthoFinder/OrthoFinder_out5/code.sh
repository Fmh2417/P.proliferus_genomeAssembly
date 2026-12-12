# conda activate genome
mkdir -p 01_align 02_trimal 03_rename


for i in  /path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Single_Copy_Orthologue_Sequences/*.fa; do
    name=$(basename $i .fa)
    
    # A: MAFFT 高精度比对 (--auto 自动选择策略)
    mafft --auto $i > 01_align/${name}.aln
    
    # B: trimAl 修剪 (去除比对质量差的区域)
    # -automated1 是全自动参数，适合大规模数据
    trimal -in 01_align/${name}.aln -out 02_trimal/${name}.trimal.aln -automated1
done

Rscript rename.R

AMAS.py concat -i 03_rename/*.trimal.aln -f fasta -d aa -u phylip -t supermatrix.phy -p partitions.txt



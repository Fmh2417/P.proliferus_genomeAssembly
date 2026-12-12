# conda activate genome_assembly3

# 建立major的软链接并进行分割
ln -s /path/to/project/genome_adj/5_Scaffold_filter/major.fasta.masked
mkdir major_split
faSplit byName major.fasta.masked major_split

# 准备所需要的转fasta文件：2bit   以及 对应的染色体大小文件.sizes,肺吸虫对应有四个物种
faToTwoBit major.fasta.masked major.2bit
faSize major.fasta.masked -detailed > major.sizes

faToTwoBit /path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.fna.masked Paragonimus_heterotremus.2bit
faSize /path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.fna.masked -detailed > Paragonimus_heterotremus.sizes

faToTwoBit /path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.fna.masked Paragonimus_kellicotti.2bit
faSize /path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.fna.masked -detailed > Paragonimus_kellicotti.sizes

faToTwoBit /path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.fna.masked Paragonimus_kellicotti.2bit
faSize /path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.fna.masked -detailed > Paragonimus_kellicotti.sizes

faToTwoBit /path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.fna.masked Paragonimus_westermani.2bit
faSize /path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.fna.masked -detailed > Paragonimus_westermani.sizes


# LASTZ分部分运行，见对应的_split_runcode

# 对axt生成chain文件
mkdir Paragonimus_heterotremus_chain
ls Paragonimus_heterotremus_axt | grep '.axt' | while read file
do
     axtChain Paragonimus_heterotremus_axt/${file} major.2bit Paragonimus_heterotremus.2bit Paragonimus_heterotremus_chain/${file%%.*}.chain -minScore=3000 -linearGap=medium
done

mkdir Paragonimus_kellicotti_chain
ls Paragonimus_kellicotti_axt | grep '.axt' | while read file
do
     axtChain Paragonimus_kellicotti_axt/${file} major.2bit Paragonimus_kellicotti.2bit Paragonimus_kellicotti_chain/${file%%.*}.chain -minScore=3000 -linearGap=medium
done

mkdir Paragonimus_skrjabini_miyazakii_chain
ls Paragonimus_skrjabini_miyazakii_axt | grep '.axt' | while read file
do
     axtChain Paragonimus_skrjabini_miyazakii_axt/${file} major.2bit Paragonimus_skrjabini_miyazakii.2bit Paragonimus_skrjabini_miyazakii_chain/${file%%.*}.chain -minScore=3000 -linearGap=medium
done

mkdir Paragonimus_westermani_chain
ls Paragonimus_westermani_axt | grep '.axt' | while read file
do
     axtChain Paragonimus_westermani_axt/${file} major.2bit Paragonimus_westermani.2bit Paragonimus_westermani_chain/${file%%.*}.chain -minScore=3000 -linearGap=medium
done


# 合并chain文件，并过滤
chainMergeSort Paragonimus_heterotremus_chain/*.chain > Paragonimus_heterotremus.chain
chainPreNet Paragonimus_heterotremus.chain major.sizes Paragonimus_heterotremus.sizes Paragonimus_heterotremus.pre.chain

chainMergeSort Paragonimus_kellicotti_chain/*.chain > Paragonimus_kellicotti.chain
chainPreNet Paragonimus_kellicotti.chain major.sizes Paragonimus_kellicotti.sizes Paragonimus_kellicotti.pre.chain

chainMergeSort Paragonimus_skrjabini_miyazakii_chain/*.chain > Paragonimus_skrjabini_miyazakii.chain
chainPreNet Paragonimus_skrjabini_miyazakii.chain major.sizes Paragonimus_skrjabini_miyazakii.sizes Paragonimus_skrjabini_miyazakii.pre.chain

chainMergeSort Paragonimus_westermani_chain/*.chain > Paragonimus_westermani.chain
chainPreNet Paragonimus_westermani.chain major.sizes Paragonimus_westermani.sizes Paragonimus_westermani.pre.chain


# netting
chainNet Paragonimus_heterotremus.pre.chain -minSpace=1 major.sizes Paragonimus_heterotremus.sizes stdout /dev/null | netSyntenic stdin Paragonimus_heterotremus.net
chainNet Paragonimus_kellicotti.pre.chain -minSpace=1 major.sizes Paragonimus_kellicotti.sizes stdout /dev/null | netSyntenic stdin Paragonimus_kellicotti.net
chainNet Paragonimus_skrjabini_miyazakii.pre.chain -minSpace=1 major.sizes Paragonimus_skrjabini_miyazakii.sizes stdout /dev/null | netSyntenic stdin Paragonimus_skrjabini_miyazakii.net
chainNet Paragonimus_westermani.pre.chain -minSpace=1 major.sizes Paragonimus_westermani.sizes stdout /dev/null | netSyntenic stdin Paragonimus_westermani.net




# Maffing
netToAxt Paragonimus_heterotremus.net Paragonimus_heterotremus.pre.chain major.2bit Paragonimus_heterotremus.2bit stdout | axtSort stdin major.Paragonimus_heterotremus.axt
netToAxt Paragonimus_kellicotti.net Paragonimus_kellicotti.pre.chain major.2bit Paragonimus_kellicotti.2bit stdout | axtSort stdin major.Paragonimus_kellicotti.axt
netToAxt Paragonimus_skrjabini_miyazakii.net Paragonimus_skrjabini_miyazakii.pre.chain major.2bit Paragonimus_skrjabini_miyazakii.2bit stdout | axtSort stdin major.Paragonimus_skrjabini_miyazakii.axt
netToAxt Paragonimus_westermani.net Paragonimus_westermani.pre.chain major.2bit Paragonimus_westermani.2bit stdout | axtSort stdin major.Paragonimus_westermani.axt


axtToMaf major.Paragonimus_heterotremus.axt major.sizes Paragonimus_heterotremus.sizes major.Paragonimus_heterotremus.maf -tPrefix=major. -qPrefix=Paragonimus_heterotremus.
axtToMaf major.Paragonimus_kellicotti.axt major.sizes Paragonimus_kellicotti.sizes major.Paragonimus_kellicotti.maf -tPrefix=major. -qPrefix=Paragonimus_kellicotti.
axtToMaf major.Paragonimus_skrjabini_miyazakii.axt major.sizes Paragonimus_skrjabini_miyazakii.sizes major.Paragonimus_skrjabini_miyazakii.maf -tPrefix=major. -qPrefix=Paragonimus_skrjabini_miyazakii.
axtToMaf major.Paragonimus_westermani.axt major.sizes Paragonimus_westermani.sizes major.Paragonimus_westermani.maf -tPrefix=major. -qPrefix=Paragonimus_westermani.

# MULTIZ
ln -s major.Paragonimus_heterotremus.maf major.Paragonimus_heterotremus.sing.maf
ln -s major.Paragonimus_kellicotti.maf major.Paragonimus_kellicotti.sing.maf
ln -s major.Paragonimus_skrjabini_miyazakii.maf major.Paragonimus_skrjabini_miyazakii.sing.maf
ln -s major.Paragonimus_westermani.maf major.Paragonimus_westermani.sing.maf


# phyloFit
roast - T=`pwd` E=major "(Paragonimus_kellicotti (Paragonimus_heterotremus (major (Paragonimus_westermani Paragonimus_skrjabini_miyazakii))))" *.sing.maf major_mulitway.maf > roast.sh
sh roast.sh

# phyloFit(以下的换环境phylofit)
phyloFit -i MAF major_mulitway.maf --tree "(Paragonimus_kellicotti,(Paragonimus_heterotremus,(major,(Paragonimus_westermani,Paragonimus_skrjabini_miyazakii))))"

# maf分割
mkdir maf
mafSplit _.bed maf/ major_mulitway.maf -byTarget -useFullSequenceName

# phastCons
mkdir wig
mkdir bed
ls maf | while read file 
do
     phastCons maf/${file} phyloFit.mod --target-coverage 0.25 --expected-length 12 --rho 0.4 --msa-format MAF --score --seqname ${file%%.*} --most-conserved bed/${file%%.*}_most-cons.bed > wig/${file%%.*}.wig
done





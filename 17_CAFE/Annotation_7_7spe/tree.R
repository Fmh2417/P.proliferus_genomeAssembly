setwd("/path/to/project/genome_adj/17_CAFE/Annotation_7_7spe")
# library(ape)
# tree <- read.tree("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5_fasttree/Results_Feb09/Species_Tree/SpeciesTree_rooted.txt")
# # 2. 强行拉平（超度量化）
# # lambda 是平滑因子，默认为 1
# ultra_tree <- chronos(tree, lambda = 1)
# ultra_tree$edge.length <- ultra_tree$edge.length * 100
# # 3. 写出新树，这就是 CAFE5 需要的输入文件
# write.tree(ultra_tree, "ultrametric_tree.txt")

# 基因count文件整理一下
data<-read.table("gene_families.txt",header=T)
data<-data[,-c(10,11,12)]

num_data<-data[,3:9]

data<-data[rowMeans(num_data)!=0,]

write.table(data,"gene_families_7spe.txt",quote=F,sep="\t",row.names=F,col.names=T)


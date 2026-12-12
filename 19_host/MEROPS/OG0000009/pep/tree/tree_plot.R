library(ape)
library(treeio)
library(ggtree)
library(ggplot2)
library(ggsci)
setwd("/path/to/project/genome_adj/19_host/MEROPS/OG0000009/pep/tree")
# 读树
tree <- read.tree("/path/to/project/genome_adj/19_host/MEROPS/OG0000009/pep/tree/OG0000009_all.trim.fa.treefile")

# 2. 从tip标签提取物种名（假设格式：物种名_其他）
# 例如 "Clonorchis_sinensis_GENE001" 提取 "Clonorchis_sinensis"
tip_species <- sapply(tree$tip.label,function(x){unlist(strsplit(x,split="\\|"))[2]})

# 3. 创建映射数据框
tip_data <- data.frame(
  label = tree$tip.label,
  species = tip_species
)

# 4. 定义物种及其颜色（9个物种，使用Set3调色板，共12色）
species_list <- unique(tip_species)
# 检查物种列表是否与你的期望一致
print(species_list)

# 生成颜色（如果需要自定义顺序，可以手动指定）
# 这里使用Set3，若颜色数不够会自动循环
# species_colors <- setNames(
#   RColorBrewer::brewer.pal(min(length(species_list), 12), "Set3")[1:length(species_list)],
#   species_list
# )

# species_colors <- setNames(
#   pal_aaas()(9),
#   species_list
# )

species_colors <- c(
  "Clonorchis_sinensis" = "#3B4992FF",
  "Fasciola_hepatica" = "#fb8500",
  "Paragonimus_heterotremus" = "#4daf4a",
  "Paragonimus_kellicotti" = "#984ea3",
  "Paragonimus_proliferus" = "#BB0021FF",
  "Paragonimus_skrjabini_miyazakii" = "#e9c46a",
  "Paragonimus_westermani" = "#a65628"
)

# 添加关键扇形区域
clade1_ids <- c("PPRO_02191", "PPRO_02193", "PPRO_02196", "PPRO_02198", "PPRO_02199")
clade2_ids <- c(
  "PPRO_02204","PPRO_02205","PPRO_02206","PPRO_02207","PPRO_02208",
  "PPRO_02209","PPRO_02210","PPRO_02211","PPRO_02212","PPRO_02213",
  "PPRO_02214","PPRO_02215","PPRO_02216","PPRO_02218","PPRO_02219",
  "PPRO_02220"
)

tip_geneid <- sapply(tree$tip.label, function(x) unlist(strsplit(x, split="\\|"))[1])

clade1_tips <- tree$tip.label[tip_geneid %in% clade1_ids]
clade2_tips <- tree$tip.label[tip_geneid %in% clade2_ids]

clade1_node <- getMRCA(tree, clade1_tips)
clade2_node <- getMRCA(tree, clade2_tips)

clade1_node
clade2_node

# 把外群改成正方形
# 在 tip_data 中添加一个表示形状的列
tip_data$shape_type <- ifelse(tip_data$species == "Clonorchis_sinensis", "square", "circle")
shape_for_legend <- ifelse(species_list == "Clonorchis_sinensis", 15, 16)

p <- ggtree(tree, layout = "circular") %<+% tip_data +
  geom_hilight(node = clade1_node, fill = "#e76f51", alpha = 0.5, extend = 0.4) +
  geom_hilight(node = clade2_node, fill = "#da0f0fff", alpha = 0.5, extend = 0.4) +
  geom_tippoint(aes(color = species, shape = shape_type), size = 1.5, alpha = 0.8) +
  scale_color_manual(values = species_colors) +
  scale_shape_manual(values = c("circle" = 16, "square" = 15)) +
  guides(shape = "none") +  # 隐藏形状图例
  geom_treescale(x = 0, y = 0, width = 0.1, fontsize = 2) +
  theme(
    axis.title = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    legend.position = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 8),
    legend.key.size = unit(0.4, "cm"),
    legend.spacing.x = unit(0.1, "cm")
  ) +
  guides(color = guide_legend(
    override.aes = list(shape = shape_for_legend, size = 3),
    ncol = 1
  ))
ggsave("OG0000009_circular_tree_colored_hilight.pdf", p, width = 9, height = 6)



# 提取两个高亮区域对应的所有 tip label（通常就是你的基因名）
clade1_genes <- extract.clade(tree, node = clade1_node)$tip.label
clade2_genes <- extract.clade(tree, node = clade2_node)$tip.label

clade1_genes<-sapply(clade1_genes,function(x){ unlist(strsplit(x,split="\\|"))[1] })[2:6]
clade2_genes<-sapply(clade2_genes,function(x){ unlist(strsplit(x,split="\\|"))[1] }) %>% .[!grepl("KAF",.)]
write.table(clade1_genes,"clade1_genes.txt",row.names=F,col.names=F,quote=F)
write.table(clade2_genes,"clade2_genes.txt",row.names=F,col.names=F,quote=F)


# p <- ggtree(tree, layout = "circular") %<+% tip_data +
#   geom_hilight(node = clade1_node, fill = "#e76f51", alpha = 0.5, extend = 0.4) +
#   geom_hilight(node = clade2_node, fill = "#da0f0fff", alpha = 0.5, extend = 0.4) +
#   geom_tippoint(aes(color = species), size = 1.5, alpha = 0.8) +
#   scale_color_manual(values = species_colors) +
#   #geom_tiplab(size = 1.5, color = "black", offset = 0.1)+
#   geom_treescale(x = 0, y = 0, width = 0.1, fontsize = 2) +
#   theme(
#     axis.title = element_blank(),
#     axis.text = element_blank(),
#     axis.ticks = element_blank(),
#     legend.position = "right",
#     legend.title = element_blank(),
#     legend.text = element_text(size = 8),
#     legend.key.size = unit(0.4, "cm"),
#     legend.spacing.x = unit(0.1, "cm")
#   ) +
#   guides(color = guide_legend(override.aes = list(size = 3), ncol = 1))






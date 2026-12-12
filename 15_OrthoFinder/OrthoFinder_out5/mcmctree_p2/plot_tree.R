rm(list = ls())
library(treeio)
library(ggtree)
library(ggplot2)
library(dplyr)

setwd("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/mcmctree_p2")

# 读树
txt <- readLines("FigTree.tre")
txt2 <- gsub("^\\s*UTREE\\s+1\\s*=", "\tTREE tree1 =", txt)

# 读入重命名的部分
re_data<-read.table("rename.txt")
for(i in 1:dim(re_data)[1])
{
    txt2 <- gsub(re_data[i,2],re_data[i,1],txt2)
}

writeLines(txt2, "FigTree_for_beast.tre")

tree <- treeio::read.beast("FigTree_for_beast.tre")

# 先生成基础树，提取真实树宽
p0 <- ggtree(tree, size = 1.0)
tree_height <- max(p0$data$x, na.rm = TRUE)

# 自定义坐标轴刻度（真实树范围内）
breaks_raw <- pretty(c(0, tree_height), n = 6)

# 把 raw x 转成 “距今时间 ×100”
labels_ma <- round((tree_height - breaks_raw) * 100, 1)

p <- ggtree(tree, size = 1.0) +
  geom_tiplab(size = 6, align = TRUE, offset = 0.03) +
  scale_x_continuous(
    breaks = breaks_raw,
    labels = labels_ma,
    #name = "Divergence time (Ma)",
    expand = c(0, 0)
  ) +
  coord_cartesian(xlim = c(0, tree_height + 0.18), clip = "off") +
  theme_tree2() +
  theme(
    plot.margin = margin(10, 160, 10, 50),
    axis.title.x = element_text(size = 18, face = "bold"),
    axis.text.x = element_text(size = 14),
    axis.line.x = element_line(linewidth = 0.8),
    axis.ticks.x = element_line(linewidth = 0.8)
  )
ggsave("Fig3A_mcmctree_fixed_timeaxis.pdf", p, width = 12, height = 6)


# 右侧基因家族扩张图
exp<-read.table("/path/to/project/genome_adj/17_CAFE/Annotation_7_10spe/k2p/Species_Expansion_Contraction.txt",header=T)
for(i in 1:dim(exp)[1])
{
    exp[,1] <- gsub(re_data[i,2],re_data[i,1],exp[,1])
}

tip_order <- c("P.skrjabini_miyazakii","P.proliferus","P.heterotremus","P.kellicotti","P.westermani",
               "C.sinensis","F.hepatica","S.mansoni","S.japonicum","T.multiceps")
exp_sorted <- exp[match(tip_order, exp[,1]), ] 
colnames(exp_sorted)


exp_long <- exp_sorted %>%
  select(Species, Expansion, Contraction) %>%
  pivot_longer(cols = c(Expansion, Contraction),
               names_to = "Type",
               values_to = "Count")
# 设置物种顺序（为了横向图从上到下按 tip_order 显示，要反转）
exp_long$Species <- factor(exp_long$Species, levels = rev(tip_order))

# 类型顺序：让 Expansion 先画在左边，Contraction 堆在右边
exp_long$Type <- factor(exp_long$Type, levels = c("Expansion", "Contraction"))

# 添加文字
exp_long_label <- exp_long %>%
  group_by(Species) %>%
  arrange(Type, .by_group = TRUE) %>%
  mutate(
    ypos = cumsum(Count) - Count / 2
  ) %>%
  ungroup()


# 作图
p_bar <- ggplot(exp_long_label, aes(x = Count, y = Species, fill = Type)) +
  geom_col(position = "stack", width = 0.8, color = "white", linewidth = 0.2) +
  geom_text(
    aes(label = Count, x = ypos),
    color = "white",
    size = 3.5,
    fontface = "bold"
  ) +
  scale_fill_manual(
    values = c(
      "Expansion" = "#fb5607",
      "Contraction" = "#3d5a80"
    ),
    labels = c(
      "Expansion" = "Expansion",
      "Contraction" = "Contraction"
    )
  ) +
  scale_x_continuous(
    position = "top",
    expand = c(0, 0)
  ) +
  labs(x = NULL, y = NULL) +
  theme_classic() +
  theme(
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.title = element_text(size = 12),
    axis.text.x = element_text(size = 12, color = "black"),
    axis.ticks.x = element_line(color = "black", linewidth = 0.8),
    axis.line.x = element_line(color = "black", linewidth = 0.8),
    legend.title = element_blank(),
    legend.position = "right",
    legend.text = element_text(size = 11)
  )

ggsave("gene_family_gain_loss_stacked.pdf", p_bar, width = 4, height = 4)

# 基因结构图：
library(dplyr)
library(gggenes)
library(ggplot2)
library(scales)

find_rank_clusters <- function(df, og_id, min_n = 2) {
  df %>%
    filter(OG == og_id) %>%
    arrange(rank) %>%
    mutate(
      rank = as.numeric(rank),
      cluster = cumsum(c(1, diff(rank) > 3))
    ) %>%
    group_by(cluster) %>%
    mutate(cluster_size = n()) %>%
    ungroup() %>%
    filter(cluster_size >= min_n)
}

setwd("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/mcmctree_p2")

gff_sort <- read.csv("/path/to/project/genome_adj/17_CAFE/Annotation_7_7spe/gff_sort2.csv")
gff <- read.delim(
  "/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.gff3",
  header = FALSE,
  comment.char = "#"
)

gff <- gff[gff[,3] == "gene", ]

gff$ID <- sapply(gff[,9], function(x){
  unlist(strsplit(x, split = ";"))[1] |>
    gsub("ID=", "", x = _) |>
    gsub("gene_", "", x = _)
})

gff2 <- gff %>%
  transmute(
    molecule = V1,
    start    = V4,
    end      = V5,
    strand   = V7,
    gene     = ID
  )


# 先给第7列命名
colnames(gff_sort)[7] <- "gene"




# 再跑 cluster_09
og9_clusters <- find_rank_clusters(gff_sort, "OG0000009", min_n = 1)
og9_clusters %>%
  count(cluster, cluster_size, sort = TRUE)
main_cluster_id <- 2
main_ids <- og9_clusters %>%
  filter(cluster == main_cluster_id) %>%
  pull(gene) %>%
  unique()
length(main_ids)
main_ids
main_targets <- gff2 %>%
  filter(gene %in% main_ids) %>%
  arrange(start)
main_targets
main_range <- main_targets %>%
  summarise(
    chr = first(molecule),
    min_start = min(start),
    max_end = max(end)
  )
main_range
locus_all_genes <- gff2 %>%
  filter(
    molecule == main_range$chr,
    start >= main_range$min_start,
    end   <= main_range$max_end
  ) %>%
  arrange(start, end) %>%
  mutate(
    type = ifelse(gene %in% main_ids, "target", "background")
  )
locus_all_genes
table(locus_all_genes$type)
plot_blocks_09 <- locus_all_genes %>%
  mutate(
    idx = row_number(),
    xmin = idx - 0.45,
    xmax = idx + 0.45,
    forward = ifelse(strand == "-", FALSE, TRUE),
    track = "cluster"
  )
plot_blocks_09
coord_text <- paste0(
  main_range$chr, ": ",
  round(main_range$min_start / 1e6, 2), "–",
  round(main_range$max_end / 1e6, 2), " Mb"
)
coord_text
title_text <- paste0("OG0000009 major clustered locus ", coord_text)

info_text
library(ggplot2)
p_og9_block <- ggplot(
  plot_blocks_09,
  aes(
    xmin = xmin,
    xmax = xmax,
    y = track,
    fill = type,
    forward = forward
  )
) +
  # 外框
  annotate(
    "rect",
    xmin = min(plot_blocks_09$xmin) - 0.6,
    xmax = max(plot_blocks_09$xmax) + 0.6,
    ymin = 0.78,
    ymax = 1.22,
    fill = NA,
    color = "#b55c8a",
    linewidth = 0.8
  ) +
  # 箭头
  geom_gene_arrow(
    arrowhead_height = grid::unit(3, "mm"),
    arrowhead_width  = grid::unit(1.5, "mm"),
    color = "white",
    linewidth = 0.2
  ) +
  scale_fill_manual(
    values = c(
      "background" = "grey75",
      "target" = "#c73e3a"
    ),
    labels = c(
      "background" = "background",
      "target" = "OG0000009"
    )
  ) +
  labs(
    title = title_text,
    x = NULL,
    y = NULL,
    fill = NULL
  ) +
  theme_void(base_size = 13) +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0),
    plot.margin = margin(10, 10, 10, 10)
  )

ggsave("OG0000009_locus2.pdf", p_og9_block, width = 12, height = 3)


# 再跑 cluster_05
og05_clusters <- find_rank_clusters(gff_sort, "OG0000005", min_n = 1)
og05_clusters %>%
  count(cluster, cluster_size, sort = TRUE)
main_cluster_id <- 5
main_ids <- og05_clusters %>%
  filter(cluster == main_cluster_id) %>%
  pull(gene) %>%
  unique()
length(main_ids)
main_ids
main_targets <- gff2 %>%
  filter(gene %in% main_ids) %>%
  arrange(start)
main_targets
main_range <- main_targets %>%
  summarise(
    chr = first(molecule),
    min_start = min(start),
    max_end = max(end)
  )
main_range
locus_all_genes <- gff2 %>%
  filter(
    molecule == main_range$chr,
    start >= main_range$min_start,
    end   <= main_range$max_end
  ) %>%
  arrange(start, end) %>%
  mutate(
    type = ifelse(gene %in% main_ids, "target", "background")
  )
locus_all_genes
table(locus_all_genes$type)
plot_blocks_05 <- locus_all_genes %>%
  mutate(
    idx  = row_number(),
    xmin = idx - 0.15,
    xmax = idx + 0.15,
    forward = ifelse(strand == "-", FALSE, TRUE),
    track = "cluster"
  )
plot_blocks_05[,8:11]<-plot_blocks_09[1:nrow(plot_blocks_05),8:11]


coord_text <- paste0(
  main_range$chr, ": ",
  round(main_range$min_start / 1e6, 2), "–",
  round(main_range$max_end / 1e6, 2), " Mb"
)
coord_text
title_text <- paste0("OG0000005 major clustered locus ", coord_text)

library(ggplot2)


p_og05_block <-  ggplot(
  plot_blocks_05,
  aes(
    xmin = xmin,
    xmax = xmax,
    y = track,
    fill = type,
    forward = forward
  )
) +
  # 外框
  annotate(
    "rect",
    xmin = min(plot_blocks_05$xmin) - 0.6,
    xmax = max(plot_blocks_05$xmax) + 0.6,
    ymin = 0.78,
    ymax = 1.22,
    fill = NA,
    color = "#1f78b4",
    linewidth = 0.8
  ) +
  # 箭头
  geom_gene_arrow(
    arrowhead_height = grid::unit(3, "mm"),
    arrowhead_width  = grid::unit(1.5, "mm"),
    color = "white",
    linewidth = 0.2
  ) +
  scale_fill_manual(
    values = c(
      "background" = "grey75",
      "target" = "#0739a5ff"
    ),
    labels = c(
      "background" = "background",
      "target" = "OG0000005"
    )
  ) +
  labs(
    title = title_text,
    x = NULL,
    y = NULL,
    fill = NULL
  ) +
  theme_void(base_size = 13) +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0),
    plot.margin = margin(10, 10, 10, 10)
  )

ggsave("OG0000005_locus2.pdf", p_og05_block, width = 4, height = 3.2)

# 再跑 cluster_20
og20_clusters <- find_rank_clusters(gff_sort, "OG0000020", min_n = 1)
og20_clusters %>%
  count(cluster, cluster_size, sort = TRUE)
main_cluster_id <- 2
main_ids <- og20_clusters %>%
  filter(cluster == main_cluster_id) %>%
  pull(gene) %>%
  unique()
length(main_ids)
main_ids
main_targets <- gff2 %>%
  filter(gene %in% main_ids) %>%
  arrange(start)
main_targets
main_range <- main_targets %>%
  summarise(
    chr = first(molecule),
    min_start = min(start),
    max_end = max(end)
  )
main_range
locus_all_genes <- gff2 %>%
  filter(
    molecule == main_range$chr,
    start >= main_range$min_start,
    end   <= main_range$max_end
  ) %>%
  arrange(start, end) %>%
  mutate(
    type = ifelse(gene %in% main_ids, "target", "background")
  )
locus_all_genes
table(locus_all_genes$type)
plot_blocks_20 <- locus_all_genes %>%
  mutate(
    idx  = row_number(),
    xmin = idx - 0.15,
    xmax = idx + 0.15,
    forward = ifelse(strand == "-", FALSE, TRUE),
    track = "cluster"
  )
plot_blocks_20[,8:11]<-plot_blocks_09[1:nrow(plot_blocks_20),8:11]


coord_text <- paste0(
  main_range$chr, ": ",
  round(main_range$min_start / 1e6, 2), "–",
  round(main_range$max_end / 1e6, 2), " Mb"
)
coord_text
title_text <- paste0("OG0000020 major clustered locus ", coord_text)

library(ggplot2)


p_og20_block <-  ggplot(
  plot_blocks_20,
  aes(
    xmin = xmin,
    xmax = xmax,
    y = track,
    fill = type,
    forward = forward
  )
) +
  # 外框
  annotate(
    "rect",
    xmin = min(plot_blocks_20$xmin) - 0.6,
    xmax = max(plot_blocks_20$xmax) + 0.6,
    ymin = 0.78,
    ymax = 1.22,
    fill = NA,
    color = "#f3a600ff",
    linewidth = 0.8
  ) +
  # 箭头
  geom_gene_arrow(
    arrowhead_height = grid::unit(3, "mm"),
    arrowhead_width  = grid::unit(1.5, "mm"),
    color = "white",
    linewidth = 0.2
  ) +
  scale_fill_manual(
    values = c(
      "background" = "grey75",
      "target" = "#e45807ff"
    ),
    labels = c(
      "background" = "background",
      "target" = "OG0000020"
    )
  ) +
  labs(
    title = title_text,
    x = NULL,
    y = NULL,
    fill = NULL
  ) +
  theme_void(base_size = 13) +
  theme(
    legend.title = element_blank(),
    plot.title = element_text(face = "bold", hjust = 0),
    plot.margin = margin(10, 10, 10, 10)
  )


ggsave("OG0000020_locus.pdf", p_og20_block, width = 4, height = 3.2)

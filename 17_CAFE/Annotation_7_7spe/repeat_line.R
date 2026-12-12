library(dplyr)
library(gggenes)
library(ggplot2)

setwd("/path/to/project/genome_adj/17_CAFE")
gff_sort<-read.csv("gff_sort.csv")
gene_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/anno_info.txt")
gff<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Paragonimus_proliferus.sort.gff3", header = FALSE, comment.char = "#")
gff<-gff[gff[,3]=="gene",]
gff$ID<-sapply(gff[,9],function(x){ unlist(strsplit(x,split=";"))[1] %>% gsub("ID=","",.) %>% 
                gsub("gene_","",.)})

target_range <- gff %>% 
  filter(ID %in% c("PPRO_02361", "PPRO_02398")) %>%
  summarise(min_start = min(V4), max_end = max(V5))

plot_df <- gff %>%
  filter(V1 == "Chr_1", 
         V4 >= target_range$min_start, 
         V5 <= target_range$max_end) %>%
  # 转换格式以符合 gggenes 要求
  select(molecule = V1, start = V4, end = V5, strand = V7, gene = ID)

target_ids <- c(
  "PPRO_02361", "PPRO_02363", "PPRO_02367", "PPRO_02369", "PPRO_02370",
  "PPRO_02373", "PPRO_02374", "PPRO_02375", "PPRO_02376", "PPRO_02379",
  "PPRO_02380", "PPRO_02381", "PPRO_02382", "PPRO_02386", "PPRO_02387",
  "PPRO_02388", "PPRO_02389", "PPRO_02391", "PPRO_02392", "PPRO_02393",
  "PPRO_02394", "PPRO_02395", "PPRO_02396", "PPRO_02397", "PPRO_02398"
)

plot_df <- plot_df %>%
  mutate(type = ifelse(gene %in% target_ids, "OG0000008", "Other")) %>%
  # 转换正负链为 forward 逻辑 (TRUE 为正向，FALSE 为反向)
  mutate(direction = ifelse(strand == "+", 1, -1))


p <- ggplot(plot_df, aes(xmin = start, xmax = end, y = molecule, fill = type, forward = direction)) +
  # 1. 绘制基因箭头
  geom_gene_arrow(arrowhead_height = unit(4, "mm"), 
                  arrowhead_width = unit(1.5, "mm"),
                  size = 0.3,
                  #color = "#white",           # 边框改为白色
                  linewidth = 0.1, ) +
  
  # 2. 加上基因标签 (如果基因太密，可以只标 target 基因，或直接在 PS 里标)
  geom_gene_label(aes(label = ifelse(type == "OG0000008", gene, "")), 
                  size = 2, align = "left", fontface = "italic") +
  
  # 3. 设置颜色 (学术红 + 中性灰)
  scale_fill_manual(values = c("OG0000008" = "#d62828", "Other" = "#e9ecef")) +
  
  # 4. 优化坐标轴 (将 bp 转换为 Mb 提高可读性)
  scale_x_continuous(labels = function(x) paste0(round(x/1e6, 2), " Mb")) +
  
  # 5. 主题美化
  theme_genes() +
  labs(title = "Massive Tandem Cluster of OG0000008 on Chromosome 1",
       subtitle = "Region: 167.1 - 168.2 Mb",
       x = "Genomic Position", y = "", fill = "Gene Category") +
  theme(legend.position = "bottom",
        axis.text.y = element_blank()) # 隐藏 y 轴名

# 保存为 PDF (由于区间很长，建议 width 设大一点)
ggsave("Chr1_Tandem_Cluster_gggenes.pdf", p, width = 14, height = 4)


p <- ggplot(plot_df, aes(xmin = start, xmax = end, y = molecule, 
                         fill = type, 
                         color = type,    # 核心：将边框颜色映射到类型
                         forward = direction)) +
  # 1. 绘制基因箭头
  geom_gene_arrow(
    linewidth = 0.3,              # 边框稍微保留一点厚度，这样颜色会向外扩张
    arrow_height = unit(10, "mm"), 
    arrowhead_height = unit(12, "mm"), 
    arrowhead_width = unit(1, "mm")
  ) +
  
  # 2. 设置填充颜色
  scale_fill_manual(values = c("OG0000008" = "#d62828", "Other" = "#656668ff")) +
  
  # 3. 设置边框颜色（必须与上面一致）
  scale_color_manual(values = c("OG0000008" = "#d62828", "Other" = "#656668ff")) +
  
  # 4. 美化
  theme_genes() +
  theme(
    panel.grid = element_blank(),
    axis.line.x = element_line(color = "grey80"),
    # 如果不想显示两个图例（颜色和填充），可以合并图例
    legend.position = "bottom"
  ) +
  guides(color = "none") # 隐藏边框颜色的图例，只留填充颜色的图例

# 保存 PDF
ggsave("Chr1_Seamless_Arrows.pdf", width = 7, height = 3)

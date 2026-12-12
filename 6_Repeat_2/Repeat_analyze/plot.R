setwd("/path/to/project/genome_adj/6_Repeat_2/Repeat_analyze")
library(dplyr)
library(ggplot2)
library(dplyr)
# 图1：TE分布图
df<-read.table("intersect.txt")
colnames(df)<-c("Species","Region","Count")
df$Species <- factor(df$Species, levels = rev(unique(df$Species)))
df$Region <- factor(df$Region, levels = rev(unique(df$Region)))

p1 <- ggplot(df, aes(x = Species, y = Count, fill = Region)) +
  geom_bar(stat = "identity", position = position_dodge(width = 0.8), color = "black", linewidth = 0.2) +
  scale_fill_manual(values = c("Intergenic" = "#840032", "Introns" = "#e59500", "Exon" = "#002642")) +
  labs(title = "TE Distribution Across Genomic Regions",
       x = "", y = "Number of TE Insertions") +
  theme_bw() +
  coord_flip() +
  geom_text(aes(label = Count),  # 添加数字标签
            position = position_dodge(width = 0.8),  # 与柱子位置对齐
            hjust = -0.2,         # 将标签放在柱子外侧（右侧）
            size = 4,             # 标签字体大小
            color = "black") +    # 标签颜色
  theme(
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        axis.text.x = element_text(size = 12, face = "bold"),
        axis.text.y = element_text(size = 12, face = "bold"),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.title = element_text(size = 13, face = "bold"),
        legend.text = element_text(size = 12, face = "bold"),
        panel.grid.major.x = element_blank())+
        expand_limits(y = max(df$Count) * 1.08)
ggsave(p1,filename="TE_num_plot.pdf",height=5,width=10)


# 计算图2
df_exon <- read.table("repeats_in_exons.txt", header = FALSE, stringsAsFactors = FALSE)
df_exon <- df_exon <- df_exon %>%
    mutate(Length = V3 - V2,
           Kimura = as.numeric(V5)) %>%
    mutate(Bin = floor(Kimura)) %>%
    filter(Bin >= 0 & Bin <= 50) %>%
    group_by(Bin) %>%
    summarise(TotalLen = sum(Length)) %>%
    mutate(Region = "Exon")


df_introns <- read.table("repeats_in_introns.txt", header = FALSE, stringsAsFactors = FALSE)
df_introns <- df_introns %>%
    mutate(Length = V3 - V2,
           Kimura = as.numeric(V5)) %>%
    mutate(Bin = floor(Kimura)) %>%
    filter(Bin >= 0 & Bin <= 50) %>%
    group_by(Bin) %>%
    summarise(TotalLen = sum(Length)) %>%
    mutate(Region = "introns")
    
df_intergenic <- read.table("repeats_in_intergenic.txt", header = FALSE, stringsAsFactors = FALSE)
df_intergenic <- df_intergenic %>%
    mutate(Length = V3 - V2,
           Kimura = as.numeric(V5)) %>%
    mutate(Bin = floor(Kimura)) %>%
    filter(Bin >= 0 & Bin <= 50) %>%
    group_by(Bin) %>%
    summarise(TotalLen = sum(Length)) %>%
    mutate(Region = "intergenic")

df_all <- bind_rows(df_exon, df_introns, df_intergenic)
df_all$Region <- factor(df_all$Region,levels=c("Exon","intergenic","introns"))
p_dist <- ggplot(df_all, aes(x = Bin, y = TotalLen / 1e6, color = Region, fill = Region)) +
  # 使用 geom_area 增加填充感，让对比更厚重，或者用 geom_line 保持清爽
  geom_area(alpha = 0.2, position = "identity", size = 1) + 
  # 严格使用你之前的配色
  scale_color_manual(values = c("Exon" = "#002642", "introns" = "#e59500", "intergenic" = "#840032")) +
  scale_fill_manual(values = c("Exon" = "#002642", "introns" = "#e59500", "intergenic" = "#840032")) +
  # 设置坐标轴
  scale_x_continuous(expand = c(0, 0), limits = c(0, 45)) +
  scale_y_continuous(expand = c(0, 0), limits = c(0, 28)) + # 根据你的数据最大值调整
  labs(title = "Repeats Accumulation Dynamics Across Genomic Compartments",
       x = "Kimura Divergence (%)",
       y = "Total Repeats Length (Mbp)") +
  theme_bw() +
  theme(
    panel.grid.minor = element_blank(),
        plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
        axis.text.x = element_text(size = 12, face = "bold"),
        axis.text.y = element_text(size = 12, face = "bold"),
        axis.title.x = element_text(size = 14, face = "bold"),
        axis.title.y = element_text(size = 14, face = "bold"),
        legend.title = element_text(size = 13, face = "bold"),
        legend.text = element_text(size = 12, face = "bold"),
    legend.position = c(0.8, 0.8), # 将图例放在右上角空白处
    legend.background = element_rect(fill = "white", color = "black"),
    panel.border = element_rect(size = 1.2)
  )
ggsave(p_dist,filename="p_dist.pdf",width=10,height=5)


# 验证基因间隔和TE长度的相关性

library(tidyverse)
library(ggpubr)

# 1. 读取数据
# 间区总长度
total_len <- read.table("intergenic_total_lengths.txt", header = FALSE, col.names = c("ID", "Total_Length"))
# Repeat 汇总长度
repeat_len <- read.table("intergenic_repeat_overlap.txt", header = FALSE)

area<-unique(repeat_len[,4])
repeat_df <-matrix(0,length(area),2)
repeat_df[,1]<-area
for(i in 1:length(area))
{
    repeat_df[i,2]<-repeat_len[which(area[i]==repeat_len[,4]),11] %>% sum(.)
    print(i)
}
repeat_len<-as.data.frame(repeat_df)
colnames(repeat_len)<-c("ID", "Repeat_Length")

# 数据合并
df<-matrix(0,dim(total_len)[1],3)
df[,1]<-total_len[,1]
df[,2]<-total_len[,2]
df[match(repeat_len[,1],df[,1]),3]<-  repeat_len[,2]
df<-as.data.frame(df)
colnames(df)<-c("ID","Total_Length","Repeat_Length")

# 相关性计算
pearson_cor <- cor(df$Total_Length, df$Repeat_Length, method = "pearson")   
pearson_test <- cor.test(df$Total_Length, df$Repeat_Length, method = "pearson")

spearman_cor <- cor(df$Total_Length, df$Repeat_Length, method = "spearman")
spearman_test <- cor.test(df$Total_Length, df$Repeat_Length, method = "spearman")



# 计算Spearman相关性
spearman_test <- cor.test(df$Total_Length, df$Repeat_Length, method = "spearman")
rho_value <- round(spearman_test$estimate, 4)
p_value <- format.pval(spearman_test$p.value, digits = 3, eps = 2.2e-16)

# 创建统计标签
stat_label <- paste0(
  "Spearman's ρ = ", rho_value, "\n",
  "p ", ifelse(spearman_test$p.value < 2.2e-16, "< 2.2e-16", paste("=", p_value))
)
library(ggplot2)
library(hexbin)
library(scales)

# 创建散点图
p <- ggplot(df, aes(x = Total_Length, y = Repeat_Length)) +
  # 使用几何点，设置大小和透明度
  geom_density_2d(
    color = "#840032", 
    linewidth = 0.5,
    alpha = 0.7,
    bins = 15
  ) +
  #  geom_point_rast(alpha = 0.2, size = 0.5, color = "#840032", dpi = 300) + 
  # 添加回归线（使用稳健回归方法）
  geom_smooth(
    method = "lm",
    formula = y ~ x,
    color = "#002642",    # 回归线颜色
    linetype = "solid",   # 实线
    linewidth = 1.2,      # 线宽
    se = TRUE,            # 显示置信区间
    fill = "#e6f2ff",     # 置信区间填充色
    alpha = 0.3           # 置信区间透明度
  ) +
  
  # 添加统计信息标签
  annotate(
    "text",
    x = max(df$Total_Length) * 0.65,  # 标签x位置（右对齐）
    y = max(df$Repeat_Length) * 0.15,  # 标签y位置
    label = stat_label,
    hjust = 0,            # 左对齐
    vjust = 0,            # 下对齐
    size = 4.5,           # 字体大小
    color = "black",      # 字体颜色
    fontface = "bold",    # 粗体
    lineheight = 0.9      # 行高
  ) +
  
  # 坐标轴标签
  labs(
    x = "Intergenic Region Length (bp)",
    y = "Total Repeat Length (bp)",
    title = "Positive Correlation between Intergenic Region Length and Repetitive Element Content",
    subtitle = paste("n =", nrow(df), "intergenic regions")
  ) +
  
  # 使用对数坐标（因为数据范围大）
  scale_x_log10(
    breaks = trans_breaks("log10", function(x) 10^x),
    labels = trans_format("log10", math_format(10^.x))
  ) +
  
  scale_y_log10(
    breaks = trans_breaks("log10", function(x) 10^x),
    labels = trans_format("log10", math_format(10^.x)),
    limits = c(1, max(df$Repeat_Length) * 1.1)  # 从1开始避免log(0)
  ) +
  
  # 主题设置
  theme_bw(base_size = 14) +
  theme(
    # 标题
    plot.title = element_text(
      size = 16,
      face = "bold",
      hjust = 0.5,
      margin = margin(b = 10)
    ),
    plot.subtitle = element_text(
      size = 12,
      hjust = 0.5,
      color = "gray40",
      margin = margin(b = 15)
    ),
    
    # 坐标轴
    axis.title = element_text(
      size = 13,
      face = "bold"
    ),
    axis.text = element_text(
      size = 11,
      color = "black"
    ),
    
    # 网格线
    panel.grid.major = element_line(
      color = "gray90",
      linewidth = 0.3
    ),
    panel.grid.minor = element_blank(),
    
    # 图边框
    panel.border = element_rect(
      color = "black",
      fill = NA,
      linewidth = 0.8
    ),
    
    # 背景
    plot.background = element_rect(fill = "white"),
    panel.background = element_rect(fill = "white"),
    
    # 边距
    plot.margin = margin(20, 20, 20, 20)
  ) +
  
  # 添加注释线示例（可选）
  annotate(
    "segment",
    x = df$Total_Length[4], xend = df$Total_Length[4],
    y = 0, yend = df$Repeat_Length[4],
    color = "gray50",
    linetype = "dashed",
    alpha = 0.6,
    linewidth = 0.5
  ) +
  annotate(
    "segment",
    x = 0, xend = df$Total_Length[4],
    y = df$Repeat_Length[4], yend = df$Repeat_Length[4],
    color = "gray50",
    linetype = "dashed",
    alpha = 0.6,
    linewidth = 0.5
  )

# 显示图形
#print(p)
p <- ggplot(df, aes(x = Total_Length, y = Repeat_Length)) +
  # 底层：极透明的散点（显示数据范围）
  geom_point(color = "#840032", size = 0.8, alpha = 0.03) +
  # 中层：二维密度等高线
  geom_density_2d(
    color = "#002642", 
    linewidth = 0.5,
    alpha = 0.7,
    bins = 15
  ) +
  # 顶层：回归线与置信区间
  geom_smooth(
    method = "lm", 
    color = "black", 
    linewidth = 1.2, 
    se = TRUE,
    fill = "gray70",
    alpha = 0.2
  ) +
  # 添加统计信息标签
  annotate(
    "text",
    x = max(df$Total_Length) * 0.65,  # 标签x位置（右对齐）
    y = max(df$Repeat_Length) * 0.15,  # 标签y位置
    label = stat_label,
    hjust = 0,            # 左对齐
    vjust = 0,            # 下对齐
    size = 4.5,           # 字体大小
    color = "black",      # 字体颜色
    fontface = "bold",    # 粗体
    lineheight = 0.9      # 行高
  ) +
  scale_x_log10() + scale_y_log10() +
  labs(
    x = "Intergenic Region Length (bp)",
    y = "Total Repeat Length (bp)",
    title = "TE Accumulation Correlation with Density Overlay"
  ) +
  theme_bw()



# 保存为高质量PDF
ggsave(filename = "spearman_correlation_plot.pdf",plot = p,width = 10,height = 7,device = "pdf")


# 2. 合并数据
# 使用 left_join 确保所有间区都在，没有 Repeat 的设为 0
# df_corr <- total_len %>%
#   left_join(repeat_len, by = "ID") %>%
#   mutate(Repeat_Length = replace_na(Repeat_Length, 0)) %>%
#   # 转换为 kb 提高可读性
#   mutate(Total_Length_kb = Total_Length / 1000,
#          Repeat_Length_kb = Repeat_Length / 1000)
library(ggrastr)


# 3. 绘制散点图 (使用密度图，因为点可能非常多)
p_cor<-ggplot(df_corr, aes(x = Total_Length_kb, y = Repeat_Length_kb)) +
  # 核心：将 geom_point 替换为 geom_point_rast
  # dpi 设置为 300 或 600 即可保证打印清晰
  geom_point_rast(alpha = 0.2, size = 0.5, color = "#840032", dpi = 300) + 
  geom_smooth(method = "lm", color = "black") +
  stat_cor(method = "pearson") +
  theme_bw()
ggsave(p_cor,filename="intergenic_TE_cor.pdf",width=5,height=5)







# 3. 绘制散点图 (使用密度图，因为点可能非常多)
p_cor<-ggplot(df_corr, aes(x = Total_Length_kb, y = Repeat_Length_kb)) +
  geom_bin2d(bins = 100) + 
  scale_fill_gradient(low = "lightblue", high = "#840032") +
  geom_smooth(method = "lm", color = "black", linetype = "dashed") +
  # 强制显示相关性系数
  stat_cor(method = "pearson", label.x = 5) + 
  labs(title = "Intergenic Expansion Driven by Repeats",
       x = "Intergenic Region Length (kb)",
       y = "Total Repeat Length (kb)",
       fill = "Density") +
  theme_bw() +
  theme(panel.grid = element_blank())
ggsave(p_cor,filename="intergenic_TE_cor.pdf",width=5,height=5)



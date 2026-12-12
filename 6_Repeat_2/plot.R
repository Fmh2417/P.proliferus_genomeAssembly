# ==============================================================================
# 1. 设置环境与参数
# ==============================================================================
library(ggplot2)
library(reshape2)
library(tidyverse)
library(RColorBrewer)
setwd("/path/to/project/genome_adj/6_Repeat_2")
# !!! 请修改这里：你的基因组大小 (单位 bp) !!!
# 根据你之前的信息，肺吸虫基因组约为 1.1 Gb
genome_size <- 1.1e9 

# 读取表格 (从 start_line + 1 行开始读取)
# check.names = FALSE 保证列名中的 "/" 不会被变成 "."
raw_data <- read.table("major.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
# ==============================================================================
# 3. 数据清洗与合并分类 (核心步骤)
# ==============================================================================
# 这里的列名非常细 (例如 LINE/CR1, LINE/L1)。我们需要把它们归并为大类。

# 转换长数据
data_long <- melt(raw_data, id.vars = "Div", variable.name = "SubClass", value.name = "Count")

# 处理分类名称：提取 "/" 前面的部分作为大类
# 例如 "DNA/CMC-EnSpm" -> "DNA"
data_long$MainClass <- sapply(as.character(data_long$SubClass), function(x) {
  if (grepl("/", x)) {
    return(strsplit(x, "/")[[1]][1])
  } else {
    return(x) # 如果没有斜杠 (如 Unknown, tRNA)，保持原样
  }
})

# 按大类汇总数据 (Sum counts by MainClass and Div)
data_summarized <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))

# 计算基因组占比 (Percent of Genome)
data_summarized$Genome_Percent <- (data_summarized$TotalCount / genome_size) * 100

# 过滤不需要的类别 (可选)
# 通常去掉 tRNA 和 Simple_repeat，因为它们不是转座子，画在图里干扰视线
# 如果你想保留，请注释掉下面这一行
data_summarized <- data_summarized %>% 
  filter(!MainClass %in% c("tRNA", "Simple_repeat", "rRNA"))

# ==============================================================================
# 4. 绘图
# ==============================================================================
p <- ggplot(data_summarized, aes(x = Div, y = Genome_Percent, fill = MainClass)) +
  # 面积图
  geom_area(alpha = 0.85, color = "black", size = 0.1) +
  
  # 坐标轴
  scale_x_continuous(expand = c(0, 0), limits = c(0, 50), name = "Kimura Divergence (%)") +
  scale_y_continuous(expand = c(0, 0), name = "Percent of Genome (%)") +
  
  # 颜色 (自动适配类别数量)
  scale_fill_brewer(palette = "Set1") +
  
  # 标题
  labs(title = "Repeat Landscape of Paragonimus Genome",
       fill = "TE Class") +
  
  # 样式
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = c(0.85, 0.7), 
    legend.background = element_rect(fill = "white", color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

# 显示
print(p)

# 保存
ggsave(p,filename="Kimura_Landscape_Merged.pdf", width = 8, height = 6)
ggsave("Kimura_Landscape_Merged.png", width = 8, height = 6, dpi = 300)

# ==============================================================================
# 5. 辅助计算：找峰值
# ==============================================================================
# 帮你打印出主要类别(LINE/LTR) 的峰值位置，方便你算时间
cat("--- 峰值位置参考 (Div值) ---\n")
peak_data <- data_summarized %>% 
  group_by(MainClass) %>% 
  filter(Genome_Percent == max(Genome_Percent))
print(peak_data)
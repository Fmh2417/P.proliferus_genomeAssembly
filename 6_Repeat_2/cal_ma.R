library(dplyr)
library(tidyverse)
setwd("/path/to/project/genome_adj/6_Repeat_2")
raw_data <- read.table("major.divsum", skip = 5, fill = TRUE, header = FALSE, stringsAsFactors = FALSE)
raw_data<-raw_data[-1,]
# 2. 设定列名
colnames(raw_data) <- c("Class", "Repeat", "absLen", "wellCharLen", "Kimura")

df <- raw_data %>%
  filter(!is.na(Kimura)) %>%  # 剔除空行
  mutate(MainClass = gsub("/.*", "", Class)) %>% # 提取大类
  # 统一分类标签，你可以根据需要合并或重命名
  mutate(MainClass = case_when(
    MainClass %in% c("LINE", "LTR", "DNA", "SINE", "RC") ~ MainClass,
    MainClass == "Unknown" ~ "Unknown",
    TRUE ~ "Other"
  ))

r <- 1.73e-9
df$Kimura <- as.numeric(df$Kimura)

df <- df %>%
  mutate(Ma = (Kimura / 100) / (2 * r) / 1e6)

genome_size <- 1.1e9  # 1.1 Gb

plot_df <- df %>%
  # 按照 Kimura 1% 的步长进行分箱，这样能保持原图的起伏形状
  mutate(dist_bin = floor(Kimura)) %>% 
  group_by(dist_bin, MainClass) %>%
  summarise(total_len = sum(as.numeric(absLen)), .groups = "drop") %>%
  # 计算占基因组百分比
  mutate(percent_genome = (total_len / genome_size) * 100) %>%
  # 将分箱后的 Kimura 转换为 Ma 坐标
  mutate(Ma_bin = dist_bin * ((0.01 / (2 * 1.73e-9)) / 1e6))

# 调整分类顺序，确保堆叠顺序与原图一致 (从下到上: Unknown, LTR, LINE, DNA)
# ggplot 默认从下往上堆叠，所以因子水平越靠后，在图层中越靠上
plot_df$MainClass <- factor(plot_df$MainClass, 
                            levels = c("Unknown", "LTR", "LINE", "DNA", "Other", "SINE", "RC"))

p <- ggplot(plot_df, aes(x = Ma_bin, y = percent_genome, fill = MainClass)) +
  # 使用 geom_area 绘制堆叠面积图，color="black" 增加极细的轮廓线
  geom_area(color = "black", linewidth = 0.1, alpha = 0.9) +
  # 颜色方案还原 (DNA:红, LINE:蓝, LTR:绿, Unknown:紫)
  scale_fill_manual(values = c("DNA" = "#E41A1C", 
                               "LINE" = "#377EB8", 
                               "LTR" = "#4DAF4A", 
                               "Unknown" = "#984EA3",
                               "Other" = "#999999",
                               "SINE" = "#FFFF33",
                               "RC" = "#A65628")) +
  # 设置坐标轴范围 (根据你的数据调整，通常 50% Kimura 对应约 144 Ma)
  scale_x_continuous(expand = c(0, 0), limits = c(0, 150)) + 
  scale_y_continuous(expand = c(0, 0), limits = c(0, 3.5)) +
  labs(title = "Repeat Landscape of Paragonimus Genome",
       x = "Estimated Time (Ma)",
       y = "Percent of Genome (%)",
       fill = "TE Class") +
  # 样式精修：还原原图的经典学术风格
  theme_bw() +
  theme(
    panel.grid = element_blank(),        # 去除网格线
    axis.text = element_text(color = "black", size = 12),
    axis.title = element_text(face = "bold", size = 14),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 16),
    # 图例框样式还原：放在右上角，加黑边
    legend.position = c(0.85, 0.75),
    legend.background = element_rect(color = "black", fill = "white"),
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2)
  )

# 显示图片
print(p)

# 保存图片
ggsave("Repeat_Landscape_Ma.pdf", width = 10, height = 7)




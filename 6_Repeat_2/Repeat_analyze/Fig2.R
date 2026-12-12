library(ggplot2)
library(reshape2)
library(tidyverse)
library(RColorBrewer)
setwd("/path/to/project/genome_adj/6_Repeat_2/Repeat_analyze")

#####________________________________FigA
size<-read.table("major.fasta.size")
genome_size <- sum(size[,2])
raw_data <- read.table("../major.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")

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

data_summarized <- data_summarized %>% 
  filter(!MainClass %in% c("tRNA", "Simple_repeat", "rRNA"))

p <- ggplot(data_summarized, aes(x = Div, y = Genome_Percent, fill = MainClass)) +
  # 灰色背景框
  annotate("rect", xmin = 0, xmax = 5, ymin = -Inf, ymax = Inf,
           fill = "grey70", alpha = 0.18) +
  # 面积图
  geom_area(alpha = 0.8, color = "black", linewidth = 0.1) +
  
  # 坐标轴
  scale_x_continuous(expand = c(0, 0), limits = c(0, 50), name = "Kimura Divergence (%)") +
  scale_y_continuous(expand = c(0, 0), name = "Percent of Genome (%)") +
  
  # 柔和配色
  scale_fill_manual(values = c(
    "LINE" = "#200ec0ff",
    "LTR" = "#e21608ff",
    "Unknown" = "#123803ff",
    "DNA" = "#ff8800ff"
  )) +
  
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

# 保存
ggsave(p,filename="Fig2/Kimura_Landscape_Merged.pdf", width = 12, height = 6)

data_summarized$MainClass <- factor(
  data_summarized$MainClass,
  levels = c("Unknown", "LTR", "LINE", "DNA")
)


p <- ggplot(data_summarized, aes(x = Div, y = Genome_Percent, group = MainClass)) +
  # Recent Burst Window 灰框
  annotate("rect", xmin = 0, xmax = 5, ymin = -Inf, ymax = Inf,
           fill = "grey70", alpha = 0.5) +
  
  # 先画半透明面积
  geom_area(aes(fill = MainClass),
            position = "identity",
            alpha = 0.28,
            color = NA) +
  
  # 再画实线边框
  geom_line(aes(color = MainClass),
            linewidth = 0.9) +
  
  scale_x_continuous(
    expand = c(0, 0),
    limits = c(0, 50),
    name = "Kimura divergence (%)"
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    name = "Percent of genome (%)"
  ) +
  
  scale_fill_manual(values = c(
    "LINE" = "#200ec0ff",
    "LTR" = "#e21608ff",
    "Unknown" = "#123803ff",
    "DNA" = "#ff8800ff"
  )) +
  scale_color_manual(values = c(
    "LINE" = "#200ec0ff",
    "LTR" = "#e21608ff",
    "Unknown" = "#123803ff",
    "DNA" = "#ff8800ff"
  )) +
  
  labs(
    title = "Repeat Landscape of P.proliferus Genome",
    fill = "TE class",
    color = "TE class"
  ) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = c(0.85, 0.72),
    legend.background = element_rect(fill = "white", color = "black"),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave("Fig2/Kimura_Landscape_Overlay.pdf", p, width = 15, height = 6)


#####________________________________FigB
##____major
raw_data <- read.table("../major.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
LTR_P.proliferus <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LTR_P.proliferus$Genome_Percent <- (LTR_P.proliferus$TotalCount / genome_size) * 100
LTR_P.proliferus <- LTR_P.proliferus %>% 
  filter(MainClass %in% c("LTR"))
LTR_P.proliferus$Species<-"P.proliferus"

##____P.heterotremus
size<-read.table("/path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
LTR_P.heterotremus <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LTR_P.heterotremus$Genome_Percent <- (LTR_P.heterotremus$TotalCount / genome_size) * 100
LTR_P.heterotremus <- LTR_P.heterotremus %>% 
  filter(MainClass %in% c("LTR"))
LTR_P.heterotremus$Species<-"P.heterotremus"

##____P.kellicotti
size<-read.table("/path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
LTR_P.kellicotti <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LTR_P.kellicotti$Genome_Percent <- (LTR_P.kellicotti$TotalCount / genome_size) * 100
LTR_P.kellicotti <- LTR_P.kellicotti %>% 
  filter(MainClass %in% c("LTR"))
LTR_P.kellicotti$Species<-"P.kellicotti"

##____P.skrjabini_miyazakii
size<-read.table("/path/to/project/Genomes/Paragonimus_skrjabini_miyazakii/Paragonimus_skrjabini_miyazakii.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_skrjabini_miyazakii/Paragonimus_skrjabini_miyazakii.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
LTR_P.skrjabini_miyazakii <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LTR_P.skrjabini_miyazakii$Genome_Percent <- (LTR_P.skrjabini_miyazakii$TotalCount / genome_size) * 100
LTR_P.skrjabini_miyazakii <- LTR_P.skrjabini_miyazakii %>% 
  filter(MainClass %in% c("LTR"))
LTR_P.skrjabini_miyazakii$Species<-"P.skrjabini_miyazakii"

##____P.westermani
size<-read.table("/path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
LTR_P.westermani <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LTR_P.westermani$Genome_Percent <- (LTR_P.westermani$TotalCount / genome_size) * 100
LTR_P.westermani <- LTR_P.westermani %>% 
  filter(MainClass %in% c("LTR"))
LTR_P.westermani$Species<-"P.westermani"

LTRdata<-rbind(LTR_P.proliferus,
LTR_P.heterotremus,
LTR_P.kellicotti,
LTR_P.skrjabini_miyazakii,
LTR_P.westermani)

p <- ggplot(LTRdata, aes(x = Div, y = Genome_Percent, group = Species)) +
  # Recent Burst Window 灰框
  annotate("rect", xmin = 0, xmax = 5, ymin = -Inf, ymax = Inf,
           fill = "grey70", alpha = 0.5) +
  
  # 先画半透明面积
  geom_area(aes(fill = Species),
            position = "identity",
            alpha = 0.28,
            color = NA) +
  
  # 再画实线边框
  geom_line(aes(color = Species),
            linewidth = 0.9) +
  
  scale_x_continuous(
    expand = c(0, 0),
    limits = c(0, 50),
    name = "Kimura divergence (%)"
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    name = "Percent of genome (%)"
  ) +
  
  scale_fill_manual(values = c(
    "P.heterotremus" = "#177e89",
    "P.kellicotti" = "#084c61",
    "P.proliferus" = "#db3a34",
    "P.skrjabini_miyazakii" = "#ffc857",
    "P.westermani" = "#323031"
  )) +
  scale_color_manual(values = c(
    "P.heterotremus" = "#177e89",
    "P.kellicotti" = "#084c61",
    "P.proliferus" = "#db3a34",
    "P.skrjabini_miyazakii" = "#ffc857",
    "P.westermani" = "#323031"
  )) +
  
  labs(
    title = "Repeat Landscape of LTR",
    fill = "Species",
    color = "Species"
  ) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = c(0.85, 0.72),
    legend.background = element_rect(fill = "white", color = "black"),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave("Fig2/Kimura_Landscape_LTR.pdf", p, width = 8, height = 4)




##____major
raw_data <- read.table("../major.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
DNA_P.proliferus <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
DNA_P.proliferus$Genome_Percent <- (DNA_P.proliferus$TotalCount / genome_size) * 100
DNA_P.proliferus <- DNA_P.proliferus %>% 
  filter(MainClass %in% c("DNA"))
DNA_P.proliferus$Species<-"P.proliferus"

##____P.heterotremus
size<-read.table("/path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
DNA_P.heterotremus <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
DNA_P.heterotremus$Genome_Percent <- (DNA_P.heterotremus$TotalCount / genome_size) * 100
DNA_P.heterotremus <- DNA_P.heterotremus %>% 
  filter(MainClass %in% c("DNA"))
DNA_P.heterotremus$Species<-"P.heterotremus"

##____P.kellicotti
size<-read.table("/path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
DNA_P.kellicotti <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
DNA_P.kellicotti$Genome_Percent <- (DNA_P.kellicotti$TotalCount / genome_size) * 100
DNA_P.kellicotti <- DNA_P.kellicotti %>% 
  filter(MainClass %in% c("DNA"))
DNA_P.kellicotti$Species<-"P.kellicotti"

##____P.skrjabini_miyazakii
size<-read.table("/path/to/project/Genomes/Paragonimus_skrjabini_miyazakii/Paragonimus_skrjabini_miyazakii.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_skrjabini_miyazakii/Paragonimus_skrjabini_miyazakii.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
DNA_P.skrjabini_miyazakii <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
DNA_P.skrjabini_miyazakii$Genome_Percent <- (DNA_P.skrjabini_miyazakii$TotalCount / genome_size) * 100
DNA_P.skrjabini_miyazakii <- DNA_P.skrjabini_miyazakii %>% 
  filter(MainClass %in% c("DNA"))
DNA_P.skrjabini_miyazakii$Species<-"P.skrjabini_miyazakii"

##____P.westermani
size<-read.table("/path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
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
DNA_P.westermani <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
DNA_P.westermani$Genome_Percent <- (DNA_P.westermani$TotalCount / genome_size) * 100
DNA_P.westermani <- DNA_P.westermani %>% 
  filter(MainClass %in% c("DNA"))
DNA_P.westermani$Species<-"P.westermani"

DNAdata<-rbind(DNA_P.proliferus,
DNA_P.heterotremus,
DNA_P.kellicotti,
DNA_P.skrjabini_miyazakii,
DNA_P.westermani)

p <- ggplot(DNAdata, aes(x = Div, y = Genome_Percent, group = Species)) +
  # Recent Burst Window 灰框
  annotate("rect", xmin = 0, xmax = 5, ymin = -Inf, ymax = Inf,
           fill = "grey70", alpha = 0.5) +
  
  # 先画半透明面积
  geom_area(aes(fill = Species),
            position = "identity",
            alpha = 0.28,
            color = NA) +
  
  # 再画实线边框
  geom_line(aes(color = Species),
            linewidth = 0.9) +
  
  scale_x_continuous(
    expand = c(0, 0),
    limits = c(0, 50),
    name = "Kimura divergence (%)"
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    name = "Percent of genome (%)"
  ) +
  
  scale_fill_manual(values = c(
    "P.heterotremus" = "#177e89",
    "P.kellicotti" = "#084c61",
    "P.proliferus" = "#db3a34",
    "P.skrjabini_miyazakii" = "#ffc857",
    "P.westermani" = "#323031"
  )) +
  scale_color_manual(values = c(
    "P.heterotremus" = "#177e89",
    "P.kellicotti" = "#084c61",
    "P.proliferus" = "#db3a34",
    "P.skrjabini_miyazakii" = "#ffc857",
    "P.westermani" = "#323031"
  )) +
  
  labs(
    title = "Repeat Landscape of DNA",
    fill = "Species",
    color = "Species"
  ) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = c(0.85, 0.72),
    legend.background = element_rect(fill = "white", color = "black"),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave("Fig2/Kimura_Landscape_DNA.pdf", p, width = 8, height = 4)



##____major
raw_data <- read.table("../major.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
# 转换长数据
data_long <- melt(raw_data, id.vars = "Div", variable.name = "SubClass", value.name = "Count")
# 处理分类名称：提取 "/" 前面的部分作为大类
# 例如 "LINE/CMC-EnSpm" -> "LINE"
data_long$MainClass <- sapply(as.character(data_long$SubClass), function(x) {
  if (grepl("/", x)) {
    return(strsplit(x, "/")[[1]][1])
  } else {
    return(x) # 如果没有斜杠 (如 Unknown, tRNA)，保持原样
  }
})
# 按大类汇总数据 (Sum counts by MainClass and Div)
LINE_P.proliferus <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LINE_P.proliferus$Genome_Percent <- (LINE_P.proliferus$TotalCount / genome_size) * 100
LINE_P.proliferus <- LINE_P.proliferus %>% 
  filter(MainClass %in% c("LINE"))
LINE_P.proliferus$Species<-"P.proliferus"

##____P.heterotremus
size<-read.table("/path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_heterotremus/Paragonimus_heterotremus.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
# 转换长数据
data_long <- melt(raw_data, id.vars = "Div", variable.name = "SubClass", value.name = "Count")
# 处理分类名称：提取 "/" 前面的部分作为大类
# 例如 "LINE/CMC-EnSpm" -> "LINE"
data_long$MainClass <- sapply(as.character(data_long$SubClass), function(x) {
  if (grepl("/", x)) {
    return(strsplit(x, "/")[[1]][1])
  } else {
    return(x) # 如果没有斜杠 (如 Unknown, tRNA)，保持原样
  }
})
# 按大类汇总数据 (Sum counts by MainClass and Div)
LINE_P.heterotremus <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LINE_P.heterotremus$Genome_Percent <- (LINE_P.heterotremus$TotalCount / genome_size) * 100
LINE_P.heterotremus <- LINE_P.heterotremus %>% 
  filter(MainClass %in% c("LINE"))
LINE_P.heterotremus$Species<-"P.heterotremus"

##____P.kellicotti
size<-read.table("/path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_kellicotti/Paragonimus_kellicotti.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
# 转换长数据
data_long <- melt(raw_data, id.vars = "Div", variable.name = "SubClass", value.name = "Count")
# 处理分类名称：提取 "/" 前面的部分作为大类
# 例如 "LINE/CMC-EnSpm" -> "LINE"
data_long$MainClass <- sapply(as.character(data_long$SubClass), function(x) {
  if (grepl("/", x)) {
    return(strsplit(x, "/")[[1]][1])
  } else {
    return(x) # 如果没有斜杠 (如 Unknown, tRNA)，保持原样
  }
})
# 按大类汇总数据 (Sum counts by MainClass and Div)
LINE_P.kellicotti <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LINE_P.kellicotti$Genome_Percent <- (LINE_P.kellicotti$TotalCount / genome_size) * 100
LINE_P.kellicotti <- LINE_P.kellicotti %>% 
  filter(MainClass %in% c("LINE"))
LINE_P.kellicotti$Species<-"P.kellicotti"

##____P.skrjabini_miyazakii
size<-read.table("/path/to/project/Genomes/Paragonimus_skrjabini_miyazakii/Paragonimus_skrjabini_miyazakii.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_skrjabini_miyazakii/Paragonimus_skrjabini_miyazakii.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
# 转换长数据
data_long <- melt(raw_data, id.vars = "Div", variable.name = "SubClass", value.name = "Count")
# 处理分类名称：提取 "/" 前面的部分作为大类
# 例如 "LINE/CMC-EnSpm" -> "LINE"
data_long$MainClass <- sapply(as.character(data_long$SubClass), function(x) {
  if (grepl("/", x)) {
    return(strsplit(x, "/")[[1]][1])
  } else {
    return(x) # 如果没有斜杠 (如 Unknown, tRNA)，保持原样
  }
})
# 按大类汇总数据 (Sum counts by MainClass and Div)
LINE_P.skrjabini_miyazakii <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LINE_P.skrjabini_miyazakii$Genome_Percent <- (LINE_P.skrjabini_miyazakii$TotalCount / genome_size) * 100
LINE_P.skrjabini_miyazakii <- LINE_P.skrjabini_miyazakii %>% 
  filter(MainClass %in% c("LINE"))
LINE_P.skrjabini_miyazakii$Species<-"P.skrjabini_miyazakii"

##____P.westermani
size<-read.table("/path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.fna.fai")
genome_size <- sum(size[,2])
raw_data <- read.table("/path/to/project/Genomes/Paragonimus_westermani/Paragonimus_westermani.divsum_split.txt",
                       header = TRUE, check.names = FALSE, comment.char = "")
# 转换长数据
data_long <- melt(raw_data, id.vars = "Div", variable.name = "SubClass", value.name = "Count")
# 处理分类名称：提取 "/" 前面的部分作为大类
# 例如 "LINE/CMC-EnSpm" -> "LINE"
data_long$MainClass <- sapply(as.character(data_long$SubClass), function(x) {
  if (grepl("/", x)) {
    return(strsplit(x, "/")[[1]][1])
  } else {
    return(x) # 如果没有斜杠 (如 Unknown, tRNA)，保持原样
  }
})
# 按大类汇总数据 (Sum counts by MainClass and Div)
LINE_P.westermani <- data_long %>%
  group_by(Div, MainClass) %>%
  summarise(TotalCount = sum(Count))
# 计算基因组占比 (Percent of Genome)
LINE_P.westermani$Genome_Percent <- (LINE_P.westermani$TotalCount / genome_size) * 100
LINE_P.westermani <- LINE_P.westermani %>% 
  filter(MainClass %in% c("LINE"))
LINE_P.westermani$Species<-"P.westermani"

LINEdata<-rbind(LINE_P.proliferus,
LINE_P.heterotremus,
LINE_P.kellicotti,
LINE_P.skrjabini_miyazakii,
LINE_P.westermani)

p <- ggplot(LINEdata, aes(x = Div, y = Genome_Percent, group = Species)) +
  # Recent Burst Window 灰框
  annotate("rect", xmin = 0, xmax = 5, ymin = -Inf, ymax = Inf,
           fill = "grey70", alpha = 0.5) +
  
  # 先画半透明面积
  geom_area(aes(fill = Species),
            position = "identity",
            alpha = 0.28,
            color = NA) +
  
  # 再画实线边框
  geom_line(aes(color = Species),
            linewidth = 0.9) +
  
  scale_x_continuous(
    expand = c(0, 0),
    limits = c(0, 50),
    name = "Kimura divergence (%)"
  ) +
  scale_y_continuous(
    expand = c(0, 0),
    name = "Percent of genome (%)"
  ) +
  
  scale_fill_manual(values = c(
    "P.heterotremus" = "#177e89",
    "P.kellicotti" = "#084c61",
    "P.proliferus" = "#db3a34",
    "P.skrjabini_miyazakii" = "#ffc857",
    "P.westermani" = "#323031"
  )) +
  scale_color_manual(values = c(
    "P.heterotremus" = "#177e89",
    "P.kellicotti" = "#084c61",
    "P.proliferus" = "#db3a34",
    "P.skrjabini_miyazakii" = "#ffc857",
    "P.westermani" = "#323031"
  )) +
  
  labs(
    title = "Repeat Landscape of LINE",
    fill = "Species",
    color = "Species"
  ) +
  
  theme_bw() +
  theme(
    panel.grid = element_blank(),
    axis.text = element_text(size = 12, color = "black"),
    axis.title = element_text(size = 14, face = "bold"),
    legend.position = c(0.85, 0.72),
    legend.background = element_rect(fill = "white", color = "black"),
    legend.title = element_text(face = "bold"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

ggsave("Fig2/Kimura_Landscape_LINE.pdf", p, width = 8, height = 6)


#####________________________________FigC
# ==============================================================================
# Fig C: Composition of the Recent Burst (K < 5%)
# Focus on LTR and DNA subclasses
# ==============================================================================

library(tidyverse)
library(reshape2)
library(treemap)

setwd("/path/to/project/genome_adj/6_Repeat_2/Repeat_analyze")

# 1. 读取分箱表
raw_data <- read.table(
  "major.divsum_split.txt",
  header = TRUE,
  check.names = FALSE,
  comment.char = ""
)

# 2. 宽表转长表
data_long <- melt(
  raw_data,
  id.vars = "Div",
  variable.name = "SubClass",
  value.name = "Bp"
)

# 3. 只保留 recent burst window: K < 5
recent_df <- data_long %>%
  filter(Div < 5)

# 4. 去掉无关类别
recent_df <- recent_df %>%
  filter(!SubClass %in% c("Simple_repeat", "tRNA", "rRNA"))

# 5. 提取大类
recent_df <- recent_df %>%
  mutate(
    MainClass = sapply(as.character(SubClass), function(x) {
      if (grepl("/", x)) {
        strsplit(x, "/")[[1]][1]
      } else {
        x
      }
    })
  )

# 6. 只保留 LTR 和 DNA
recent_df <- recent_df %>%
  filter(MainClass %in% c("LTR", "DNA"))

# 7. 统计每个亚家族在 K<5% 里的总长度
comp_df <- recent_df %>%
  group_by(MainClass, SubClass) %>%
  summarise(TotalBp = sum(Bp, na.rm = TRUE), .groups = "drop") %>%
  filter(TotalBp > 0) %>%
  arrange(desc(TotalBp))

# 8. 计算百分比
comp_df <- comp_df %>%
  mutate(
    Percent = TotalBp / sum(TotalBp) * 100
  )

# 9. 保留前10个，其余合并为 Other
top_n <- 10

if (nrow(comp_df) > top_n) {
  top_df <- comp_df %>% slice(1:top_n)
  other_df <- comp_df %>%
    slice((top_n + 1):n()) %>%
    summarise(
      MainClass = "Other",
      SubClass = "Other",
      TotalBp = sum(TotalBp),
      Percent = sum(Percent)
    )
  plot_df <- bind_rows(top_df, other_df)
} else {
  plot_df <- comp_df
}

# 10. 构建标签
plot_df <- plot_df %>%
  mutate(
    Label = paste0(SubClass, "\n", sprintf("%.1f%%", Percent))
  )

# 11. 自定义颜色
te_colors <- c(
  "LTR" = "#E24A33",
  "DNA" = "#F0A64B",
  "Other" = "#BFBFBF"
)

# 12. 画 treemap
pdf("Fig2/FigC_RecentBurst_Treemap.pdf", width = 9, height = 6)

treemap(
  plot_df,
  index = c("MainClass", "Label"),
  vSize = "TotalBp",
  vColor = "MainClass",
  type = "categorical",
  palette = te_colors,
  title = "Composition of the recent burst window (K < 5%)",
  fontsize.title = 16,
  fontsize.labels = 11,
  fontcolor.labels = c("black", "black"),
  border.col = "white",
  bg.labels = 0,
  align.labels = list(c("center", "center"), c("center", "center")),
  inflate.labels = FALSE,
  lowerbound.cex.labels = 0.6
)

dev.off()


#####________________________________FigD

library(ggplot2)
library(dplyr)

# 1. 读取数据
dist_young <- read.table("TE_TSS_Distance/dist_young.txt", header = FALSE, col.names = "Distance")
dist_old   <- read.table("TE_TSS_Distance/dist_old.txt",   header = FALSE, col.names = "Distance")

# 2. 合并数据并打上标签
dist_young$Group <- "Young Burst TEs (K < 5%)"
dist_old$Group   <- "Ancient TEs (K > 20%)"
df <- rbind(dist_young, dist_old)

# 保留原始距离用于统计
df$Distance_raw <- df$Distance

# 3. 为了在对数轴上画图，把距离为 0 的变成 1
df$Distance[df$Distance == 0] <- 1

# ==========================================
# 4. 统计分析
# ==========================================

# Wilcoxon 检验（用原始距离）
wilcox_res <- wilcox.test(Distance_raw ~ Group, data = df)

# 中位数
median_df <- df %>%
  group_by(Group) %>%
  summarise(
    Median_Distance = median(Distance_raw, na.rm = TRUE),
    .groups = "drop"
  )

# 2 kb 和 10 kb 内比例
prop_df <- df %>%
  group_by(Group) %>%
  summarise(
    n = n(),
    prop_2kb  = mean(Distance_raw <= 2000, na.rm = TRUE),
    prop_10kb = mean(Distance_raw <= 10000, na.rm = TRUE),
    .groups = "drop"
  )

# 拼接用于图上标注的文字
p_label <- paste0(
  "Wilcoxon p = ", format(wilcox_res$p.value, scientific = TRUE, digits = 3), "\n",
  "Young median = ", format(median_df$Median_Distance[median_df$Group == "Young Burst TEs (K < 5%)"], big.mark = ","), " bp\n",
  "Ancient median = ", format(median_df$Median_Distance[median_df$Group == "Ancient TEs (K > 20%)"], big.mark = ","), " bp"
)

# 打印统计结果到控制台
cat("\n===== Wilcoxon test =====\n")
print(wilcox_res)

cat("\n===== Median distance =====\n")
print(median_df)

cat("\n===== Proportion within 2 kb / 10 kb =====\n")
print(prop_df)

# ==========================================
# 5. 画 CDF 图
# ==========================================
p_cdf <- ggplot(df, aes(x = Distance, color = Group)) +
  stat_ecdf(geom = "step", linewidth = 1.2) +
  
  scale_color_manual(values = c(
    "Young Burst TEs (K < 5%)" = "#e41a1c",
    "Ancient TEs (K > 20%)" = "grey50"
  )) +
  
  scale_x_log10(
    breaks = c(1, 10, 100, 1000, 10000, 100000),
    labels = c("1 bp", "10 bp", "100 bp", "1 kb", "10 kb", "100 kb")
  ) +
  
  geom_vline(xintercept = 2000, linetype = "dashed", color = "black", linewidth = 0.5) +
  annotate(
    "text",
    x = 1800, y = 0.18,
    label = "2 kb Promoter Region",
    angle = 90, vjust = 1, size = 4
  ) +
  
  # 添加统计标注
  annotate(
    "label",
    x = 15000, y = 0.92,
    label = p_label,
    hjust = 0,
    vjust = 1,
    size = 4,
    label.size = 0.3,
    fill = "white"
  ) +
  
  theme_classic(base_size = 14) +
  theme(
    legend.position = c(0.74, 0.16),
    legend.title = element_blank(),
    legend.background = element_rect(color = "black", fill = "white"),
    axis.title = element_text(face = "bold"),
    plot.title = element_text(face = "bold", hjust = 0.5)
  ) +
  
  labs(
    x = "Distance to Nearest TSS (bp, Log10 scale)",
    y = "Cumulative Fraction of TEs",
    title = "Spatial Insertion Bias of TEs"
  )

ggsave("Fig2/Figure_2D_CDF_Plot.pdf", p_cdf, width = 7, height = 6)
#ggsave("Fig2/Figure_2D_CDF_Plot.png", p_cdf, width = 7, height = 6, dpi = 600)






library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork)

# ==========================================
# 1. 准备 BUSCO 数据
# ==========================================
busco_data <- data.frame(
  Species = c("P. proliferus", "P. skrjabini_miyazakii", "P. westermani", "P. heterotremus", "P. kellicotti"),
  Complete_Single = c(114, 102, 97, 94, 74),
  Complete_Duplicated = c(0, 0, 1, 0, 1),
  Fragmented = c(7, 17, 24, 22, 38),
  Missing = c(8, 10, 7, 13, 16),
  Total_n = rep(129, 5) 
)

busco_data <- busco_data %>%
  mutate(
    C_total = Complete_Single + Complete_Duplicated,
    Label_Text = paste0("C:", C_total, " [S:", Complete_Single, ", D:", Complete_Duplicated, 
                        "], F:", Fragmented, ", M:", Missing, ", n:", Total_n)
  )

busco_percent <- busco_data %>%
  mutate(
    P_CS = (Complete_Single / Total_n) * 100,
    P_CD = (Complete_Duplicated / Total_n) * 100,
    P_F  = (Fragmented / Total_n) * 100,
    P_M  = (Missing / Total_n) * 100
  ) %>%
  select(Species, Label_Text, P_CS, P_CD, P_F, P_M)

busco_long <- pivot_longer(busco_percent, cols = P_CS:P_M, names_to = "Category", values_to = "Percentage")

species_order <- c("P. kellicotti", "P. heterotremus", "P. westermani", "P. skrjabini_miyazakii", "P. proliferus")
busco_long$Species <- factor(busco_long$Species, levels = species_order)

# ==========================================
# 2. 【核心修复 1】：锁定因子层级与颜色的绝对对应关系
# ==========================================
# 我们强制规定底层堆叠顺序：从左到右是 CS -> CD -> F -> M
cat_order <- c("P_M", "P_F", "P_CD", "P_CS") # 先画M垫底，最后画CS在最左边（最上面）
busco_long$Category <- factor(busco_long$Category, levels = cat_order)

# 在 scale_fill_manual 里，不使用默认顺序，而是强制“指名道姓”地绑定颜色和标签！
# 只要名字写死了，不管 ggplot2 怎么排序，它绝不可能贴错图例！
my_busco_colors <- c("P_CS" = "#2c7bb6", 
                     "P_CD" = "#abd9e9", 
                     "P_F"  = "#fdae61", 
                     "P_M"  = "#d7191c")

my_busco_labels <- c("P_CS" = "Complete (Single)", 
                     "P_CD" = "Complete (Dupl)", 
                     "P_F"  = "Fragmented", 
                     "P_M"  = "Missing")

y_text_colors <- ifelse(levels(busco_long$Species) == "P. proliferus", "red", "black")
y_text_faces  <- ifelse(levels(busco_long$Species) == "P. proliferus", "bold.italic", "italic")

p_busco <- ggplot(busco_long, aes(x = Percentage, y = Species, fill = Category)) +
  geom_bar(stat = "identity", color = "black", size = 0.3, width = 0.6) +
  
  geom_text(data = busco_data, 
            aes(x = 2, y = Species, label = Label_Text, fill = NULL), 
            hjust = 0, size = 4.5, color = "white", fontface = "bold") +
  
  # 【绝杀 1】：指名道姓地赋予颜色和标签，杜绝张冠李戴！
  scale_fill_manual(values = my_busco_colors, labels = my_busco_labels) +
  
  scale_x_continuous(expand = c(0,0), limits = c(0, 100)) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.y = element_text(color = y_text_colors, face = y_text_faces, size = 13),
    axis.title.y = element_blank(),
    legend.position = "top",
    legend.title = element_blank(),
    legend.text = element_text(size = 11)
  ) +
  labs(x = "BUSCO Completeness (%)", title = "Genome Completeness")


# ==========================================
# 3. 【核心修复 2】：准备真实 N50 数据，并使用对数坐标轴 (Log10)
# ==========================================
# 注意：为了统一量纲，我们把所有的单位换算成 kb！
# P. proliferus 3Mb = 3000 kb
stats_data <- data.frame(
  Species = factor(species_order, levels = species_order),
  N50_kb = c(20, 23, 42, 17, 3000) # 这里填你极其悬殊的真实数据
)

p_n50 <- ggplot(stats_data, aes(x = N50_kb, y = Species)) +
  # 画连线，起点从 1 开始（因为 log10(0) 是无意义的，起点从 10^0=1 kb 开始画）
  geom_segment(aes(x = 1, xend = N50_kb, y = Species, yend = Species), color = "grey50", size = 1.2) +
  geom_point(aes(color = Species == "P. proliferus", size = Species == "P. proliferus")) +
  
  scale_color_manual(values = c("TRUE" = "#e41a1c", "FALSE" = "grey40")) +
  scale_size_manual(values = c("TRUE" = 6, "FALSE" = 4)) +
  
  # 【绝杀 2】：把 X 轴变成极其高级的 Log10 坐标轴！
  # 这样 17 kb 和 3000 kb 就能同框展示，且极具视觉层次感！
  scale_x_log10(breaks = c(1, 10, 100, 1000, 10000), 
                labels = c("1", "10", "100", "1k", "10k"),
                expand = expansion(mult = c(0.01, 0.1))) +
  
  theme_classic(base_size = 14) +
  theme(
    axis.text.y = element_blank(), 
    axis.title.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    legend.position = "none",
    # 让 X 轴的数字更清晰
    axis.text.x = element_text(size = 12, face = "bold")
  ) +
  labs(x = "Contig N50 (kb, Log10 scale)", title = "Assembly Contiguity")


# ==========================================
# 4. 用 Patchwork 无缝拼图！
# ==========================================
final_plot <- p_busco + p_n50 + plot_layout(widths = c(2.5, 1.2))

# 保存高清 PDF
ggsave("Fig2/Figure_1B_BUSCO_Fixed_LogN50.pdf", final_plot, width = 9, height = 5)




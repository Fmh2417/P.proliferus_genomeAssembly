rm(list=ls())
library(dplyr)
setwd("/path/to/project/genome_adj/19_host/MEROPS")
data<-read.table("/path/to/project/genome_adj/19_host/MEROPS/MEROPS_BestHit.tab")
files<-dir("/path/to/project/genome_adj/19_host/Paragonimus/genome_pep") %>% 
       gsub(".pep","",.)

colnames(data) = c("qseqid", "sseqid", "pident", "length", "mismatch",
                                 "gapopen", "qstart", "qend", "sstart", "send",
                                 "evalue", "bitscore")
data$Species<-"Paragonimus_proliferus"

path<-"/path/to/project/genome_adj/19_host/Paragonimus/MEROPS3/"
for(i in 1:length(files))
{
    tem_data<-read.table(paste0(path,files[i],"_MEROPS_BestHit.tab"))
    colnames(tem_data) = c("qseqid", "sseqid", "pident", "length", "mismatch",
                                 "gapopen", "qstart", "qend", "sstart", "send",
                                 "evalue", "bitscore")
    tem_data$Species<-files[i]
    data<-rbind(data,tem_data)
}

data$Anno<-""
data$Group<-""

anno_info<-read.delim("MEROPS_anno.txt",sep="\t",header=F)
out<-c()
for(i in 1:dim(data)[1])
{
    str<-anno_info[grep(paste0('>',data[i,2]),anno_info[,1]),1]
    tem_data<-matrix("",1,3)
    tem_data[,1]<-unlist(strsplit(str,split="-"))[1] %>% gsub(" ","",.) %>% gsub(">","",.)
    tem_data[,2]<-unlist(strsplit(str,split="-"))[2] %>% strsplit(.,split="\\(") %>% unlist(.) %>% .[1] %>% gsub("^\\s+|\\s+$", "", .)
    tem_data[,3]<-unlist(strsplit(str,split="-"))[2] %>% strsplit(.,split="\\(") %>% unlist(.) %>% .[2:length(.)] %>% 
                  paste0(., collapse = "(") %>% paste0("(",.)
    out<-rbind(out,tem_data)
    print(i)
}   
write.csv(out,"MEROPS_GenesAnno2.csv",row.names=F)
data$Anno<-out[match(data[,2],out[,1]),2]

msdi<-read.csv("/path/to/project/genome_adj/19_host/MEROPS/msd_inhibitor.txt",header=F)
msda<-read.csv("/path/to/project/genome_adj/19_host/MEROPS/msd_actsite.txt",header=F)
msda[,4]<-sapply( msda[,4],function(x){ unlist(strsplit(x,split="\\("))[1] }  ) %>% gsub("\\s+$", "", .)

for(i in 1:nrow(data))
{
    loc<-grep(data[i,"Anno"],msda[,4])
    if(length(loc) > 0)
    {
        data[i,"Group"]<-msda[loc[1],1]
    }else{
        data[i,"Group"]<-msdi[match(data[i,2],msdi[,3]),1]
    }
    print(i)
}

n_group<-names(table(data$Group)[table(data$Group) > 10])
n_group
df<-c()
for(i in 1:length(n_group))
{
    df<-rbind(df,data[which(n_group[i]==data$Group),])
}

# ==========================================
# 1. 基础汇总与空缺填补
# ==========================================
summary_df <- df %>%
  group_by(Species, Group) %>%
  summarise(Gene_Count = n(), .groups = "drop") %>%
  # 填补空缺：如果某个物种在某个组里是 0 个，必须补上 0
  complete(Species, Group, fill = list(Gene_Count = 0))

# ==========================================
# 2. 【核心修复】：计算 Z-score (相对丰度)
# ==========================================
summary_df <- summary_df %>%
  group_by(Group) %>%
  mutate(
    Mean_Count = mean(Gene_Count),
    SD_Count = sd(Gene_Count),
    # 如果标准差为0(大家都一样多)，Z-score设为0，否则计算 Z-score
    Z_score = ifelse(SD_Count == 0, 0, (Gene_Count - Mean_Count) / SD_Count)
  ) %>%
  ungroup()

# ==========================================
# 3. 标签美化与层级分类
# ==========================================
summary_df <- summary_df %>%
  mutate(
    # 提取缩写名 (解决 P_skrjabini_miyazakii 双下划线问题)
    Species_Abbr = case_when(
      Species == "Paragonimus_skrjabini_miyazakii" ~ "P. skrjabini_miyazakii",
      TRUE ~ str_replace(as.character(Species), "^([A-Za-z])[A-Za-z]+_(.*)$", "\\1. \\2")
    ),
    
    # 宿主器官分类 (X 轴顶部分面)
    Organ_Class = case_when(
      str_detect(Species_Abbr, "^C\\.|^F\\.") ~ "Hepatobiliary flukes",
      str_detect(Species_Abbr, "^P\\.") ~ "Lung flukes",
      TRUE ~ "Unknown"
    ),
    
    # MEROPS 大类分类 (Y 轴左侧分面)
    First_Letter = str_sub(Group, 1, 1),
    Catalytic_Type = case_when(
      First_Letter == "A" ~ "Aspartic",
      First_Letter == "C" ~ "Cysteine",
      First_Letter == "I" ~ "Inhibitor",
      First_Letter == "M" ~ "Metallo",
      First_Letter == "S" ~ "Serine",
      First_Letter == "T" ~ "Threonine",
      TRUE ~ "Unknown"
    )
  )

# ==========================================
# 4. 强行固定 X 轴和 Y 轴的顺序
# ==========================================
# 4.1 锁定 X 轴顺序
species_order <- c("F. hepatica", "C. sinensis", 
                   "P. westermani", "P. heterotremus", "P. kellicotti", 
                   "P. skrjabini_miyazakii", "P. proliferus")
summary_df$Species_Abbr <- factor(summary_df$Species_Abbr, levels = species_order)
summary_df$Organ_Class <- factor(summary_df$Organ_Class, levels = c("Hepatobiliary flukes", "Lung flukes"))

# 4.2 【核心修复】：锁定 Y 轴 (Group) 的排序，按基因总数降序或首字母排序
# 这里按基因总数排序，让大家族排在前面
group_order <- summary_df %>%
  group_by(Group) %>%
  summarise(Total = sum(Gene_Count)) %>%
  arrange(desc(Total)) %>%   # desc() 降序
  pull(Group)
summary_df$Group <- factor(summary_df$Group, levels = group_order)


# ==========================================
# 5. 定制“点名标红”的轴标签 (必须在 factor 定义之后运行！)
# ==========================================
x_colors <- ifelse(levels(summary_df$Species_Abbr) == "P. proliferus", "red", "black")
x_faces <- ifelse(levels(summary_df$Species_Abbr) == "P. proliferus", "bold.italic", "italic")

y_levels <- levels(summary_df$Group)
y_colors <- ifelse(y_levels %in% c("C01A", "I02"), "red", "black")
y_faces <- ifelse(y_levels %in% c("C01A", "I02"), "bold", "plain")


# ==========================================
# 6. 终极绘图：双向分面 (Facet_grid) + 纯白主题
# ==========================================
p_bubble_final <- ggplot(summary_df, aes(x = Species_Abbr, y = Group)) +
  geom_point(aes(size = Gene_Count, fill = Z_score), shape = 21, color = "grey30", stroke = 0.5) +
  
  # 渐变色
  scale_fill_gradient2(low = "#4575b4", mid = "white", high = "#d73027", midpoint = 0) +
  # 气泡大小范围也稍微放大一点点，配合大字体更协调
  scale_size_continuous(range = c(3, 14), breaks = c(1, 5, 10, 20, 30)) +
  
  # 十字分面
  facet_grid(Catalytic_Type ~ Organ_Class, scales = "free", space = "free", switch = "y") +
  
  # 纯白主题定制 (基础字号调大)
  theme_bw(base_size = 16) +
  theme(
    panel.background = element_rect(fill = "white"),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "grey90", linetype = "dashed"),
    
    # 极美分面标签框 (白底，加黑框，字体放大)
    # 【已修改】：加上 color="black" 让大类框有白底黑边
    strip.background = element_rect(fill = "white", color = "black", size = 0.8),
    
    # 放大左侧大类标签 (如 Cysteine, Inhibitor)
    strip.text.y.left = element_text(angle = 0, face = "bold", size = 16),
    
    # 放大顶部大类标签 (如 Lung flukes)
    strip.text.x = element_text(face = "bold", size = 16, margin = margin(b = 10, t = 10)),
    
    strip.placement = "outside",
    
    # 边框与间距
    panel.border = element_rect(color = "black", fill = NA, size = 1),
    panel.spacing = unit(0.2, "lines"),
    
    # 【关键修改】：放大动态着色的轴标签！
    # X 轴物种名 (倾斜45度，字体调到 14)
    axis.text.x = element_text(angle = 45, hjust = 1, color = x_colors, face = x_faces, size = 14),
    # Y 轴基因名 (字体调到 14)
    axis.text.y = element_text(color = y_colors, face = y_faces, size = 14),
    
    # 图例放大
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 14),
    legend.text = element_text(size = 12),
    
    # 标题放大
    plot.title = element_text(face = "bold", hjust = 0.5, size = 20, margin = margin(b = 15))
  ) +
  
  labs(x = NULL, y = NULL, 
       size = "Gene Count\n(Absolute)", 
       fill = "Z-score\n(Relative)",
       title = "Expansion of MEROPS Protease Families")

# 强制覆盖保存 (图的宽高也需要跟着字号一起放大，防止文字被切掉)
ggsave("Figure_4A_MEROPS_Bubble_Ultimate.pdf", p_bubble_final, width = 11, height = 9)

####################______________UpSet图____________________
library(UpSetR)
library(tidyverse)
library(ComplexHeatmap)
library(dplyr)
library(tibble)
library(tidyr)
library(ComplexHeatmap)
library(tidyverse)

# 通过表达量、分泌蛋白和MEROPS去筛选
og <- read.delim(
  "/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Orthogroups/Orthogroups.tsv",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
) %>% as.data.frame(.)

og_sub <- og[,1:8] %>%
  filter(Orthogroup %in% c("OG0000009","OG0000005"))

OG0000009_genes<-og_sub[match("OG0000009",og_sub$Orthogroup),6] %>% strsplit(.,split=", ") %>% unlist(.)
OG0000005_genes<-og_sub[match("OG0000005",og_sub$Orthogroup),6] %>% strsplit(.,split=", ") %>% unlist(.)

target_genes<-rbind(cbind("OG0000009",OG0000009_genes),cbind("OG0000005",OG0000005_genes))
colnames(target_genes)<-c("OGs","Genes")
target_genes<-as.data.frame(target_genes)

# 表达量
target_ogs <- c("OG0000009","OG0000005")
conuts<-readRDS("/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs/norm_exp.RDS")
expressed_genes <- rownames(conuts)
colnames(target_genes)
target_genes$has_exp<-"N"
target_genes[which(!is.na(match(target_genes[,2],expressed_genes))),"has_exp"]<-"Y"
# 分泌蛋白
ES_protein<-read.delim("/path/to/project/genome_adj/19_host/ES_protein.txt",head=F)
target_genes$has_ES<-"N"
target_genes[which(!is.na(match(target_genes[,2],ES_protein[,1]))),"has_ES"]<-"Y"
# MEROPS注释
MEROPS_data<-read.delim("/path/to/project/genome_adj/19_host/MEROPS/MEROPS_BestHit.tab",header=F)
target_genes$has_MEROPS<-"N"
target_genes[which(!is.na(match(target_genes[,2],MEROPS_data[,1]))),"has_MEROPS"]<-"Y"
# 挑选蛋白
# 1. 整理 UpSet 输入表
upset_df <- target_genes %>%
  mutate(
    OG0000009 = ifelse(OGs == "OG0000009", 1, 0),
    OG0000005 = ifelse(OGs == "OG0000005", 1, 0),
    Expressed = ifelse(has_exp == "Y", 1, 0),
    Secreted  = ifelse(has_ES == "Y", 1, 0),
    MEROPS    = ifelse(has_MEROPS == "Y", 1, 0)
  ) %>%
  dplyr::select(Genes, OG0000009, OG0000005, Expressed, Secreted, MEROPS)
# 补齐矩阵
allgenes<-read.table("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/allgenes.txt")
genes<-allgenes[-match(upset_df[,1],allgenes[,1]),1]
fill_df<-matrix(0,length(genes),ncol(upset_df))
fill_df[,1]<-genes
colnames(fill_df)<-colnames(upset_df)
fill_df[match(expressed_genes,fill_df[,1]),4]<-1
fill_df[match(ES_protein[,1],fill_df[,1]),5]<-1
fill_df[match(MEROPS_data[,1],fill_df[,1]),6]<-1
fill_df<-as.data.frame(fill_df)
upset_df<-rbind(upset_df,fill_df)
upset_df[,2]<-as.numeric(upset_df[,2])
upset_df[,3]<-as.numeric(upset_df[,3])
upset_df[,4]<-as.numeric(upset_df[,4])
upset_df[,5]<-as.numeric(upset_df[,5])
upset_df[,6]<-as.numeric(upset_df[,6])
upset_df<-upset_df[rowSums(upset_df[,2:6])!=0,]

library(ComplexHeatmap)
mat_data <- upset_df %>% 
  dplyr::select(OG0000009, OG0000005, MEROPS, Secreted, Expressed)
m <- as.matrix(mat_data)

# ==============================================================================
# 2. 核心魔法：生成“包含性”交集矩阵 (Intersect Mode)
# 这样算出来的数字，就是真实的数学交集（不排斥其他集合）
# ==============================================================================
comb_mat <- make_comb_mat(m, mode = "intersect")
target_codes <- c(
  "00011", # 1. Expressed(5) + Secreted(4)
  "00101", # 2. Expressed(5) + MEROPS(3)
  "00110", # 3. Secreted(4) + MEROPS(3)
  "00111", # 4. Expressed(5) + Secreted(4) + MEROPS(3)
  "10111", # 5. OG09(1) + Expressed(5) + Secreted(4) + MEROPS(3)
  "01111"  # 6. OG05(2) + Expressed(5) + Secreted(4) + MEROPS(3)
)
comb_mat_sub <- comb_mat[target_codes]
bar_colors <- c("black", "black", "black", "black", "#d7301f", "#3182bd")


pdf("Fig4B_UpSet_Inclusive_Custom.pdf", width = 9, height = 6)

p_upset <- UpSet(
  comb_mat_sub,
  
  # 点阵图的基础设置
  pt_size = unit(4, "mm"), # 稍微放大点距，让下半部分显得更饱满
  lwd = 2.5,               # 连线加粗，质感更强
  bg_col = "#f0f0f0",      # 极浅的高级灰背景
  bg_pt_col = "#cccccc",
  
  # 极其耀眼的定制颜色 (前2根红蓝，后4根黑色)
  comb_col = bar_colors,
  
  # 左侧分类标签样式
  set_order = c("OG0000009", "OG0000005", "MEROPS", "Secreted", "Expressed"),
  row_names_gp = gpar(fontsize = 12),
  
  # ==========================================
  # 【核心绝杀】：控制顶部柱状图的绝对高度！
  # ==========================================
  top_annotation = upset_top_annotation(
    comb_mat_sub,
    add_numbers = TRUE, 
    # 调整柱子上的数字角度，45度更活泼，不易重叠
    numbers_rot = 0, 
    numbers_gp = gpar(fontsize = 12, fontface = "bold"),
    
    annotation_name_side = "left",
    annotation_name_rot = 90,
    axis_param = list(gp = gpar(fontsize = 12)),
    
    # 【就是这一行！】强行把柱状图区域的高度撑到 10 cm！
    # 这会极大压缩下面点阵图的空间，完美实现约 2:1 的视觉比例！
    height = unit(10, "cm") 
  ),
  
  # ==========================================
  # 右侧条形图设置 (集合总大小)
  # ==========================================
  right_annotation = upset_right_annotation(
    comb_mat_sub,
    add_numbers = TRUE,
    numbers_gp = gpar(fontsize = 10),
    axis_param = list(gp = gpar(fontsize = 10)),
    
    # 强行控制右侧条形图的宽度，不要让它抢了主图的戏
    width = unit(3, "cm")
  )
)
draw(p_upset, padding = unit(c(5, 5, 5, 5), "mm"))
dev.off()


custom_intersections <- list(
  list("Expressed", "Secreted"),
  list("Expressed", "MEROPS"),                            
  list("Secreted", "MEROPS"),                            
  list("Expressed", "Secreted", "MEROPS"),                
  list("OG0000009", "Expressed", "Secreted", "MEROPS"),  
  list("OG0000005", "Expressed", "Secreted", "MEROPS")    
)
#graphics.off()
pdf("Fig4B_UpSet_OG09_OG05.pdf", width = 11, height = 6)
# par(mfrow = c(1,1)) 
# layout(matrix(1, 1, 1))
p_upset<-upset(
  comb_matrix_inclusive,  # 去掉第一列（假设为基因名），UpSetR 要求纯二进制矩阵
  #sets = c("OG0000009", "OG0000005", "Expressed", "Secreted", "MEROPS"),
  intersections = custom_intersections,
  #keep.order = TRUE,
  nintersects = 30,
  order.by = "freq",
  mb.ratio = c(0.65, 0.35),
  point.size = 3.2,
  line.size = 1,
  main.bar.color = "black",
  sets.bar.color = "grey35",
  mainbar.y.label = "Intersection size",
  sets.x.label = "Set size",
  text.scale = c(2.4, 2.0, 2.0, 1.7, 2.1, 1.8),
  queries = list(
    list(
      query = intersects,
      params = list("OG0000009", "Expressed", "Secreted", "MEROPS"),
      color = "#d7301f",
      active = TRUE
    ),
    list(
      query = intersects,
      params = list("OG0000005", "Expressed", "Secreted", "MEROPS"),
      color = "#3182bd",
      active = TRUE
    )
  )
)

#draw(p_upset)
p_upset
dev.off()
  

# 输出核心成员
core_09 <- upset_df %>%
  filter(OG0000009 == 1, Expressed == 1, Secreted == 1, MEROPS == 1) %>%
  pull(Genes)

core_05 <- upset_df %>%
  filter(OG0000005 == 1, Expressed == 1, Secreted == 1, MEROPS == 1) %>%
  pull(Genes)
write.table(core_09, "OG0000009/Paragonimus_proliferus.txt",quote=F,col.names=F,row.names=F)
write.table(core_05, "OG0000005/Paragonimus_proliferus.txt",quote=F,col.names=F,row.names=F)

# 输出其他物种的基因编号
other_og<-og[1:8]
OG0000009_og<-other_og[match("OG0000009",other_og[,1]),]
OG0000009_og<-OG0000009_og[,-6]
for(i in 2:ncol(OG0000009_og))
{
    write.table(strsplit(OG0000009_og[1,i],split=", ") %>% unlist(.),
                paste0("OG0000009/",colnames(OG0000009_og)[i],".txt"),quote=F,col.names=F,row.names=F  )
}


other_og<-og[1:8]
OG0000005_og<-other_og[match("OG0000005",other_og[,1]),]
OG0000005_og<-OG0000005_og[,-6]
for(i in 2:ncol(OG0000005_og))
{
    write.table(strsplit(OG0000005_og[1,i],split=", ") %>% unlist(.),
                paste0("OG0000005/",colnames(OG0000005_og)[i],".txt"),quote=F,col.names=F,row.names=F  )
}


#########______________连续的坐标可视化
# 再跑 cluster_09
setwd("/path/to/project/genome_adj/19_host/MEROPS/OG0000009/pep/tree")

library(treeio)
library(ggtree)
library(ggplot2)
library(dplyr)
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
clade1_genes<-read.table("/path/to/project/genome_adj/19_host/MEROPS/OG0000009/pep/tree/clade1_genes.txt")
clade2_genes<-read.table("/path/to/project/genome_adj/19_host/MEROPS/OG0000009/pep/tree/clade2_genes.txt")

gff_sort<-read.csv("/path/to/project/genome_adj/17_CAFE/Annotation_7_7spe/gff_sort2.csv")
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
clade2_data<-gff_sort[match(clade2_genes[,1],gff_sort$ID),]
clade2_data<-clade2_data[order(clade2_data$rank),]


main_ids <- clade2_data$ID
length(main_ids)
main_ids
main_targets <- gff2 %>%
  filter(gene %in% main_ids) %>%
  arrange(start)
main_targets
main_range <- main_targets %>%
  summarise(
    chr = dplyr::first(molecule),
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

title_text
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

ggsave("OG0000009_locus.pdf", p_og9_block, width = 12, height = 3)


































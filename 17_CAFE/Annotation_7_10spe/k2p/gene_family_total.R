setwd("/path/to/project/genome_adj/17_CAFE/Annotation_7_10spe/k2p")

data<-read.table("Gamma_family_results.txt")
data<-data[data[,3]=="y",]
num_data<-read.table("Gamma_change.tab",header=T)
num_data<-num_data[,1:11]
num_data<-num_data[match(data[,1],num_data[,1]),]
colnames(num_data)<-sapply(colnames(num_data),function(x){ unlist(strsplit(x,split="\\."))[1]})
num_data<-num_data[,-1]

out<-c()
for(i in 1:dim(num_data)[2])
{
    tem_data<-matrix("",1,3)
    tem_data[1,1]<-colnames(num_data)[i]
    tem_data[1,2]<-length(which(num_data[,i]>0))
    tem_data[1,3]<-length(which(num_data[,i]<0))
    out<-rbind(out,tem_data)
}
colnames(out)<-c("Species","Expansion","Contraction")
write.table(out,"Species_Expansion_Contraction.txt",row.names=F,quote=F,sep="\t")


#########__________________对所有物种的基因家族进行upset图
library(UpSetR)
library(tidyverse)
library(ComplexHeatmap)
library(dplyr)
library(tibble)
library(tidyr)
library(ComplexHeatmap)
library(tidyverse)
# --- 第一步：读取数据 ---
setwd("/path/to/project/genome_adj/17_CAFE/Annotation_7_10spe/k2p")
data<-read.table("Gamma_family_results.txt")
data<-data[data[,3]=="y",]
num_data<-read.table("Gamma_change.tab",header=T)
num_data<-num_data[,1:11]
num_data<-num_data[match(data[,1],num_data[,1]),]
colnames(num_data)<-sapply(colnames(num_data),function(x){ unlist(strsplit(x,split="\\."))[1]})
rownames(num_data)<-NULL

df <- num_data %>% 
  column_to_rownames("FamilyID")

df_binary <- as.data.frame(ifelse(df > 0, 1, 0))
species_list <- colnames(df_binary)

# --- 1. 准备数据 ---
# 假设 df_binary 是你的 0/1 矩阵，行名为 OG，列名为物种
m = make_comb_mat(df_binary)

# 获取原始物种顺序
orig_species <- set_name(m)

# ---- 动态生成目标模式 ----
# 全部共有：所有物种为1
all_pattern <- paste(rep("1", length(orig_species)), collapse = "")

# 并殖吸虫属共有：5个并殖吸虫物种为1，其余为0
paragonimus_species <- c("Paragonimus_westermani", "Paragonimus_kellicotti", 
                         "Paragonimus_heterotremus", "Paragonimus_skrjabini_miyazakii", 
                         "Paragonimus_proliferus")
paragonimus_idx <- which(orig_species %in% paragonimus_species)
paragonimus_pattern <- paste(as.numeric(seq_along(orig_species) %in% paragonimus_idx), collapse = "")

# PPRO特有：仅Paragonimus_proliferus为1
ppro_idx <- which(orig_species == "Paragonimus_proliferus")
ppro_pattern <- paste(as.numeric(seq_along(orig_species) == ppro_idx), collapse = "")

# --- 2. 计算排序顺序 ---
# 计算每个物种的基因家族总数并降序排列行 (Set Size)
s_order = order(set_size(m), decreasing = TRUE)
species_order <- c("Taenia_multiceps",
                   "Schistosoma_mansoni", 
                   "Schistosoma_japonicum", 
                   "Fasciola_hepatica", 
                   "Clonorchis_sinensis", 
                   "Paragonimus_westermani",
                   "Paragonimus_kellicotti",
                   "Paragonimus_heterotremus",
                   "Paragonimus_skrjabini_miyazakii",
                   "Paragonimus_proliferus"
                   )
# 计算每个组合的大小并降序排列列 (Intersection Size)
# 如果你想让最左边是 4368 那个大柱子，就按降序排
c_order = order(comb_size(m), decreasing = TRUE)

# --- 3. 定义颜色逻辑 ---
# 注意：即使排序变了，comb_name(m) 的位码顺序依然对应最初生成矩阵时的列顺序
all_combs = comb_name(m)
bar_colors = sapply(all_combs, function(x) {
  if (x == all_pattern) return("#86bacfff")          # 核心共有
  if (x == paragonimus_pattern) return("#f33607ff")  # 并殖吸虫属共有
  if (x == ppro_pattern) return("#f33607ff")           # PPRO特有
  return("black")                                     # 其他
})


# --- 4. 绘图 ---
pdf("UpSet_Final_Professional.pdf", width = 15, height = 6)

ht = UpSet(m, 
    # A. 排序设置
    set_order = species_order, 
    comb_order = c_order,
    
    # B. 上方柱状图设置 (调整高度比例)
    top_annotation = upset_top_annotation(m, 
        height = unit(10, "cm"),         # 显著增加上方柱子高度
        gp = gpar(fill = bar_colors, col = bar_colors),
        add_numbers = TRUE,
        numbers_gp = gpar(fontsize = 6, rot = 65)), # 数字稍微旋转防止重叠

        row_names_side = "left",             # 物种名字放到点阵左边

    # C. 左侧 Set Size 设置 (移到左边并上色)
    left_annotation = upset_left_annotation(m, 
        width = unit(3, "cm"),
        gp = gpar(fill = "#4f6d7a", border = NA)),
    
    
    # D. 关闭默认的右侧标注
    right_annotation = NULL, 
    

    # E. 文字位置与样式

    row_names_gp = gpar(
        fontsize = 9, 
        fontface = "italic",
        # 依然保持 PPRO 名字红色
        col = ifelse(set_name(m) == "Paragonimus_proliferus", "red", "black")
    ),
    
    # F. 点阵区域微调
    pt_size = unit(2.5, "mm"),
    comb_col = bar_colors
)

draw(ht)
dev.off()

rm(list=ls())
setwd("/path/to/project/genome_adj/17_CAFE/Annotation_7_10spe")
# GO/KEGG数据库构建
{
  # GO/KEGG富集
  library(tidyverse)
  library(clusterProfiler)
  emapper <- read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Emapper/emapper_Anno.emapper.annotations", sep = "\t", skip = 4, header = TRUE)
  gene_data<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/anno_info.txt")
  emapper[,1]<-gene_data[match(emapper[,1],gene_data[,1]),5]
  emapper<-emapper[!is.na(emapper[,1]),]

  colnames(emapper)
  colnames(emapper)[c(1, 10, 12)] <- c("GeneID", "GOs", "KO")
  go_anno <- emapper %>%
    dplyr::select(GeneID, GOs) %>%
    filter(GOs != "" & GOs != "-") %>%
    separate_rows(GOs, sep = ",") %>%
    dplyr::rename(GO = GOs)

  ko_anno <- emapper %>%
    dplyr::select(GeneID, KO) %>%
    filter(KO != "" & KO != "-") %>%
    separate_rows(KO, sep = ",") %>%
    mutate(KO = gsub("ko:", "", KO))

  library(GO.db)
  goterms <- AnnotationDbi::select(GO.db, keys = unique(go_anno$GO), columns = c("GOID", "TERM"), keytype = "GOID")

  run_go_enrich <- function(genes, title) {
    enricher(gene = genes,
            TERM2GENE = go_anno[, c("GO", "GeneID")],
            TERM2NAME = goterms,
            pvalueCutoff = 0.05,
            pAdjustMethod = "BH")
  }

  run_kegg_enrich <- function(genes, title) {
    # 将基因 ID 转换为 KO ID
    gene_ko <- ko_anno$KO[ko_anno$GeneID %in% genes]
    
    enrichKEGG(gene = gene_ko,
              organism = "ko", # 使用通用 KO 数据库
              keyType = "kegg",
              pvalueCutoff = 0.05)
  }
}

# 读入CAFE的显著性结果的文件
sig_data<-read.table("/path/to/project/genome_adj/17_CAFE/Annotation_7_10spe/k2p/Gamma_family_results.txt")
sig_OG<-sig_data[sig_data[,3]=="y",1]
# 读入原始的count文件
count_data<-read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Orthogroups/Orthogroups.GeneCount.tsv",
                       header=T)
# 读入P. proliferus显著的文件
change_data <- read.table(
  "/path/to/project/genome_adj/17_CAFE/Annotation_7_10spe/k2p/Gamma_change.tab",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

Expansion_OG<-change_data[match(sig_OG,change_data[,1]),] %>% .[.[,2] > 0,1:11]
colnames(Expansion_OG)<-sapply(colnames(Expansion_OG),function(x){unlist(strsplit(x,split="<"))[1] })
plot_mtx<-Expansion_OG
rownames(plot_mtx)<-plot_mtx[,1]
plot_mtx<-plot_mtx[,-1]

library(pheatmap)
my_colors <- colorRampPalette(c("#4575b4", "#f7f7f7", "#d73027"))(100)
p <- pheatmap(plot_mtx, 
         scale = "row",               # 按行标准化，突出扩张强度
         cluster_cols = TRUE,         # 对物种进行聚类
         cluster_rows = TRUE,         # 对基因家族进行聚类
         color = my_colors,           # 使用自定义色阶
         #annotation_col = anno_col,   # 增加顶部物种分类条
         #annotation_colors = ann_colors,
         border_color = "white",      # 格子间距设为白色，更清爽
         cellwidth = 30,              # 手动控制格子宽度
         cellheight = 12,             # 手动控制格子高度
         display_numbers = TRUE,      # 重要：在格子里显示原始拷贝数
         number_color = "black",      # 数字颜色
         fontsize_number = 7,         # 数字大小
         fontsize_row = 9,            # 基因名大小
         fontsize_col = 10,           # 物种名大小
         angle_col = 45,              # 物种名旋转45度
         main = "Lineage-specific Expansion of Gene Families",
         treeheight_row = 30,         # 缩小左侧聚类树高度
         treeheight_col = 20          # 缩小顶部聚类树高度
)

# 保存为高质量 PDF
ggsave("Expansion_Heatmap_Pro.pdf", p, width = 18, height = 30)















data<-read.table("k2p/PPRO_REAL_expansion.txt",header=T)
data<-data[,1:7]
loc<-c()
for(i in 1:dim(data)[1])
{
    if(data[i,4] == max(data[i,2:7]))
    {
        loc<-c(loc,i)
    }
}

group<-read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5_fasttree/Results_Feb09/Orthogroups/Orthogroups.tsv",
                    sep="\t",fill=T,header=T)

genes<-sapply(group[match(data[loc,1],group[,1]),6],function(x) { unlist(strsplit(x,split=", ")) } ) %>% unlist(.) %>% as.character(.)


KEGGterm<-run_kegg_enrich(genes)
write.csv(as.data.frame(KEGGterm),"KEGGterm.csv")
KEGG_plot <- dotplot(KEGGterm, showCategory = 10) + 
  ggtitle("KEGG Pathway Enrichment (Top 10)") +
  theme_bw()
ggsave(KEGG_plot,filename="KEGG_top10.pdf")

GOterm<-run_go_enrich(genes)
write.csv(as.data.frame(GOterm),"GOterm.csv")

go_df<-GOterm@result

clean_go <- go_df %>%
  filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|GO:", Description, ignore.case = TRUE)) %>%
  arrange(pvalue) %>% # 按显著性排序
  dplyr::slice(1:15) %>%    # 取清洗后的前10名
  mutate(
    # 自动换行，防止描述太长挤占画布
    Description = str_wrap(Description, width = 45),
    # 锁定排序顺序：按 p 值从显著到不显著排列
    Description = reorder(Description, -pvalue)
  ) %>% 
  arrange(desc(RichFactor)) %>%
  mutate(Description_Short = fct_inorder(Description))

clean_go$Description<-as.character(clean_go$Description)


clean_go$GeneRatio <- as.numeric(str_extract(clean_go$GeneRatio, "^[0-9]+")) /
  as.numeric(str_extract(clean_go$GeneRatio, "(?<=/)[0-9]+"))
clean_go<-clean_go[order(clean_go$GeneRatio),]
clean_go$Description<-factor(clean_go$Description,levels=unique(clean_go$Description))
# GO_plot <- dotplot(go_df, showCategory = 10) + 
#   ggtitle("GO Pathway Enrichment") +
#   theme_bw()
# ggsave("GO_Top15_Natural.pdf", GO_plot, width = 9, height = 7)
p_advanced<-ggplot(data = clean_go, aes(x = Description, y = GeneRatio, fill = -log10(p.adjust))) +
  geom_point(aes(size = Count), shape = 21, colour = "black") + # 绘制散点
  labs(
    x = NULL, 
    y = "GeneRatio", 
    title = "GO Enrichment", 
    fill = bquote("-"~Log[10]~"(p.adjust)"),
    size = "Gene Count"
  ) +
  scale_fill_gradientn(colours = c("#e9d8a6", "#ca6702","#9b2226")) + # 更改配色
  scale_size_continuous(range = c(4, 8)) +#散点大小范围                  
  coord_flip() + 
  theme_bw() + 
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, color = "black", face = "bold"), # 标题颜色和样式
    axis.title.y = element_text(size = 20), # y轴标题颜色
    axis.title.x = element_text(size = 10), # x轴标题颜色
    axis.text.x = element_text(size = 12), # x轴标签颜色
    axis.text.y = element_text(size = 12), # y轴标签颜色
    legend.title = element_text(size = 10), # 图例标题颜色
    legend.text = element_text(size = 10) # 图例标签颜色
  )

ggsave(p_advanced,filename="GO_Enrichment_Bubble_Advanced.pdf", width = 7, height = 7)


# 绘制拷贝热图
library(tidyverse)




target_ogs <- group %>%
  dplyr::select(Orthogroup, Paragonimus_proliferus) %>%
  # 将 PPRO 列按逗号和空格拆分
  separate_rows(Paragonimus_proliferus, sep = ", ") %>%
  # 匹配你手头的 genes 列表
  filter(Paragonimus_proliferus %in% genes) %>%
  # 提取唯一的 OG ID
  pull(Orthogroup) %>%
  unique()

gene_counts <- read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5_fasttree/Results_Feb09/Orthogroups/Orthogroups.GeneCount.tsv", header = T, sep = "\t", check.names = F)
gene_counts<-gene_counts[,1:7]

expanded_counts <- gene_counts %>%
  filter(Orthogroup %in% target_ogs)

plot_mtx <- expanded_counts %>%
  column_to_rownames("Orthogroup") %>%
  as.matrix()

library(pheatmap)
library(RColorBrewer)

# 1. 定义极其专业的配色方案 (深蓝-白-深红，学术界经典)
my_colors <- colorRampPalette(c("#4575b4", "#f7f7f7", "#d73027"))(100)

# 2. 准备列注释（物种分类：将肺吸虫和肝吸虫区分开）
# 这一步能让审稿人一眼看出演化分组
# anno_col <- data.frame(
#   Group = c("Liver fluke", "Lung fluke", "Lung fluke", "Lung fluke", "Lung fluke", "Lung fluke")
# )
# rownames(anno_col) <- colnames(plot_mtx)
# # 定义注释颜色
# ann_colors = list(
#   Group = c("Liver fluke" = "#4f6d7a", "Lung fluke" = "#d62828")
# )
library(pheatmap)
p <- pheatmap(plot_mtx, 
         scale = "row",               # 按行标准化，突出扩张强度
         cluster_cols = TRUE,         # 对物种进行聚类
         cluster_rows = TRUE,         # 对基因家族进行聚类
         color = my_colors,           # 使用自定义色阶
         #annotation_col = anno_col,   # 增加顶部物种分类条
         #annotation_colors = ann_colors,
         border_color = "white",      # 格子间距设为白色，更清爽
         cellwidth = 30,              # 手动控制格子宽度
         cellheight = 12,             # 手动控制格子高度
         display_numbers = TRUE,      # 重要：在格子里显示原始拷贝数
         number_color = "black",      # 数字颜色
         fontsize_number = 7,         # 数字大小
         fontsize_row = 9,            # 基因名大小
         fontsize_col = 10,           # 物种名大小
         angle_col = 45,              # 物种名旋转45度
         main = "Lineage-specific Expansion of Gene Families",
         treeheight_row = 30,         # 缩小左侧聚类树高度
         treeheight_col = 20          # 缩小顶部聚类树高度
)

# 保存为高质量 PDF
ggsave("Expansion_Heatmap_Pro.pdf", p, width = 18, height = 30)



plot_mtx_t <- t(plot_mtx)

# --- 2. 准备行注释（现在的行是物种） ---
anno_row <- data.frame(
  Habitat = c("Liver", "Lung", "Lung", "Lung", "Lung", "Lung")
)
rownames(anno_row) <- rownames(plot_mtx_t)

# 定义注释颜色
ann_colors = list(
  Habitat = c("Liver" = "#4f6d7a", "Lung" = "#d62828")
)

# --- 3. 绘制横向高级热图 ---
# 建议通过调整 pdf 的 width 使其横向拉长
pdf("Expansion_Heatmap_Horizontal.pdf", width = 13, height = 3.5)

pheatmap(plot_mtx_t, 
         scale = "column",            # 注意：转置后要按列(原本的行)标准化
         cluster_cols = TRUE,         # 对基因家族进行聚类
         cluster_rows = FALSE,        # 物种可以按你指定的顺序排，不一定要聚类
         color = colorRampPalette(c("#4575b4", "#f7f7f7", "#d73027"))(100),
         annotation_row = anno_row,   # 注释现在移到了左侧(行)
         annotation_colors = ann_colors,
         border_color = "white",
         display_numbers = TRUE,      # 显示原始拷贝数
         number_color = "black",
         fontsize_number = 7,
         fontsize_row = 10,           # 物种名大小
         fontsize_col = 8,            # 基因家族名大小
         angle_col = 90,              # 基因名垂直显示，防止重叠
         main = "Expanded Gene Families",
         labels_row = as.expression(lapply(rownames(plot_mtx_t), function(x) bquote(italic(.(x))))) # 物种名强制斜体
)

dev.off()

# 图E
filter_gene<-clean_go$geneID %>% sapply(.,function(x){unlist(strsplit(x,split="\\/")) }) %>% unlist %>% as.character(.) %>% unique(.)
gene_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/anno_info.txt")
gff<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Paragonimus_proliferus.sort.gff3", header = FALSE, comment.char = "#")
gff<-gff[gff[,3]=="gene",]
gff$ID<-sapply(gff[,9],function(x){ unlist(strsplit(x,split=";"))[1] %>% gsub("ID=","",.) %>% 
                gsub("gene_","",.)})
gff$rank<-1:dim(gff)[1]

filtergff<-gff[match(gene_info[match(filter_gene,gene_info[,1]),5],gff$ID),c(1:5,10,11)]
chrs<-unique(filtergff[,1])
gff_sort<-c()
for(i in 1:length(chrs))
{
    tem<-filtergff[chrs[i]==filtergff[,1],]
    gff_sort<-rbind(gff_sort,tem[order(tem[,7]),])
}
gff_sort$old_ID<-gene_info[match(gff_sort[,6],gene_info[,5]),1]

gff_sort$OG<-""
for(i in 1:dim(gff_sort))
{
    gff_sort[i,9]<-group[grep(gff_sort[i,8],group$Paragonimus_proliferus)[1],1]
}
write.csv(gff_sort,"gff_sort.csv")

# 图A 进化树绘制
library(ggtree)
tree <- read.tree("ultrametric_tree_for_cafe.txt")

cafe_data <- data.frame(
  label = c("Clonorchis_sinensis", "Paragonimus_heterotremus", 
            "Paragonimus_proliferus", "Paragonimus_skrjabini_miyazakii", 
            "Paragonimus_kellicotti", "Paragonimus_westermani"),
  change = c("+1097/-0", "+799/-436", "+389/-2925", "+516/-251", "+1002/-997", "+953/-933") # 举例，按你实际的填
)

# 4. 绘图
p <- ggtree(tree) + 
  geom_tiplab(as_italic = TRUE, size = 4, offset = 2) + # 物种名斜体，并向右偏移一点
  xlim(0, 150) + # 调大 x 轴范围，防止名字被切掉
  geom_treescale(x=0, y=0.5, width=10, label="10 units") # 增加比例尺

# 5. 在末端分支标注 CAFE 数值（初稿最快的方法）
# 利用 geom_text2 自动在末端标注
p_final <- p %<+% cafe_data + 
  geom_text2(aes(label = change), 
             hjust = -0.1,  # 数值靠左一点
             color = "red", # 扩张通常用红色，你可以后期在 PS 改
             size = 3.5)

# 6. 保存 PDF
ggsave("Figure2A_Phylogeny_Initial.pdf", p_final, width = 8, height = 5)

library(ggtree)
library(ggplot2)

# 假设 tree 是你的树对象，df_cafe 是包含 +/-(change) 的数据框
p <- ggtree(tree, size=1) + 
  # 1. 肺吸虫属背景高亮 (假设节点 8 是肺吸虫祖先)
  geom_hilight(node=8, fill="steelblue", alpha=0.1) + 
  # 2. 物种名斜体，并向右偏移
  geom_tiplab(as_italic=TRUE, size=4, offset=5) +
  # 3. 调整 X 轴范围给文字留空间
  xlim(0, 180) 

# 4. 在分支末端加不同颜色的数字
p <- p + geom_text2(aes(label=gsub("/.*", "", change)), # 只提取 +数字
                    hjust=1.2, vjust=-0.5, color="red", size=3) +
         geom_text2(aes(label=gsub(".*/", "", change)), # 只提取 -数字
                    hjust=1.2, vjust=1.5, color="blue", size=3)
ggsave("Figure2A_Phylogeny_Initial.pdf", p, width = 8, height = 5)

# 图3A

library(UpSetR)
library(tidyverse)
library(ComplexHeatmap)
library(dplyr)
library(tibble)
library(tidyr)
library(ComplexHeatmap)
library(tidyverse)
# --- 第一步：读取数据 ---
# 请确保文件名正确，且路径在当前目录下
df_raw <- read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out3/Results_Dec22/Orthogroups/Orthogroups.GeneCount.tsv", header=T, sep="\t", check.names = F)
df <- df_raw %>% 
  dplyr::select(-Total) %>% 
  column_to_rownames("Orthogroup")
df_binary <- as.data.frame(ifelse(df > 0, 1, 0))
species_list <- colnames(df_binary)

# --- 1. 准备数据 ---
# 假设 df_binary 是你的 0/1 矩阵，行名为 OG，列名为物种
m = make_comb_mat(df_binary)

# --- 2. 计算排序顺序 ---
# 计算每个物种的基因家族总数并降序排列行 (Set Size)
s_order = order(set_size(m), decreasing = TRUE)
species_order <- c("Paragonimus_proliferus",
                   "Paragonimus_skrjabini_miyazakii", 
                   "Paragonimus_heterotremus", 
                   "Paragonimus_westermani", 
                   "Paragonimus_kellicotti", 
                   "Clonorchis_sinensis",
                   )
# 计算每个组合的大小并降序排列列 (Intersection Size)
# 如果你想让最左边是 4368 那个大柱子，就按降序排
c_order = order(comb_size(m), decreasing = TRUE)

# --- 3. 定义颜色逻辑 ---
# 注意：即使排序变了，comb_name(m) 的位码顺序依然对应最初生成矩阵时的列顺序
all_combs = comb_name(m)
bar_colors = sapply(all_combs, function(x) {
  if (x == "111111") return("#86bacfff")          # 核心共有
  if (x == "111110") return("#f33607ff")          # 肺吸虫属共有
  if (x == "100000") return("#2a9d8f")          # PPRO特有
  return("black")                           # 其他背景色调淡一点，更显高级
})

# --- 4. 绘图 ---
pdf("UpSet_Final_Professional.pdf", width = 12, height = 6)

ht = UpSet(m, 
    # A. 排序设置
    set_order = species_order, 
    comb_order = c_order,
    
    # B. 上方柱状图设置 (调整高度比例)
    top_annotation = upset_top_annotation(m, 
        height = unit(10, "cm"),         # 显著增加上方柱子高度
        gp = gpar(fill = bar_colors, col = bar_colors),
        add_numbers = TRUE,
        numbers_gp = gpar(fontsize = 8, rot = 45)), # 数字稍微旋转防止重叠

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
    pt_size = unit(3.5, "mm"),
    comb_col = bar_colors
)

draw(ht)
dev.off()


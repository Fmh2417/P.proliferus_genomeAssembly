library(dplyr)
setwd("/path/to/project/genome_adj/19_host")
hmt_data<-read.table("no_tmh_ids.txt")
signalp<-read.table("/path/to/project/genome_adj/19_host/signalp_out_version7/prediction_results.txt",sep="\t")
write.table(intersect(signalp[signalp[,2]!="OTHER",1],hmt_data[,1]),"ES_protein.txt",row.names=F,col.names=F,quote=F)

# 检测我们扩张的基因家族，有哪些在分泌蛋白里面
ES_protein<-intersect(signalp[signalp[,2]!="OTHER",1],hmt_data[,1])
group<-read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Orthogroups/Orthogroups.tsv",
                    sep="\t",fill=T,header=T)
dim(group)
group<-group[which(group[,6]!=""),]

og_genes<-c()
for(i in 1:dim(group)[1])
{
    tem_str<-unlist(strsplit(group[i,6],split=", "))
    tem_data<-matrix("",length(tem_str),2)
    tem_data[,1]<-group[i,1]
    tem_data[,2]<-tem_str
    og_genes<-rbind(og_genes,tem_data)
    print(i)
}

ES_og<-cbind(og_genes[match(ES_protein,og_genes[,2]),1],ES_protein)
ES_og<-ES_og[!is.na(ES_og[,1]),]
ES_og<-ES_og[order(ES_og[,1]),]
write.csv(ES_og,"ES_og.csv",row.names=F)
colnames(ES_og)<-c("OGs","Genes")
ES_og<-as.data.frame(ES_og)

# 查看聚类的分布
cluster_path<-"/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs/mfuzz_k5"
files<-dir(cluster_path) %>% .[grep("cluster_genes",.)]

cluster_data<-c()
for(i in 1:length(files))
{
    data<-read.table(paste0(cluster_path,"/",files[i]),header=F )
    data$cluster<-paste0("cluster_",i)
    cluster_data<-rbind(cluster_data,data)
}
ES_og$cluster<-""
match(ES_og$Genes,cluster_data[,1]) # 结果发现不符合我们的预期，很多基因不属于DCG

######_____________________所以我们需要采用直接c均值模糊聚类的方法_________######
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

convert_k_to_gene <- function(k_ids, ko_anno, collapse = "/") {
  if (is.na(k_ids) || k_ids == "") return(NA_character_)
  
  ks <- unlist(strsplit(k_ids, "/", fixed = TRUE))
  ks <- unique(trimws(ks))
  
  genes <- ko_anno$GeneID[ko_anno$KO %in% ks] %>% unique()
  
  if (length(genes) == 0) return(NA_character_)
  paste(genes, collapse = collapse)
}


library(dplyr)
library(limma)
library(edgeR)
rna_path<-"/path/to/project/genome_adj/16_DiffGenes/FeatureCount_version7"
files<-dir(rna_path) %>% .[-grep(".summary",.)]
exp<-c()
for(i in 1:length(files))
{    
    data<-read.table(paste0(rna_path,"/",files[i]),header=T)
    exp<-cbind(exp,data[,7])
}
rownames(exp)<-data[,1]
colnames(exp)<- files %>% gsub("_counts.txt","",.)
group_info<-read.table("/path/to/project/genome_adj/16_DiffGenes/Version_7/sample_group.txt")
exp<-exp[,match(group_info[,1],colnames(exp))]
colnames(exp)<-group_info[,2]

# limma-voom标准化
counts <- as.matrix(exp)
# 分组
group <- sapply(colnames(exp),function(x){ unlist(strsplit(x,split="-"))[1] }) %>% as.character(.)
group <- factor(group,levels=unique(group))
# 将比对率作为协变量纳入RNAseq的差异分析中作为权重
alignment_rate <- c(74.24, 87.21, 86.67, 
                    85.63, 56.12, 58.56, 
                    84.32, 84.57, 86.59, 
                    82.17, 80.81, 81.32)
design <- model.matrix(~ 0 + group + alignment_rate)
#design2 <- model.matrix(~ 0 + group)

colnames(design)[1:length(levels(group))] <- levels(group)
dge <- DGEList(counts = exp, group = group)
dge <- dge[filterByExpr(dge, design), , keep.lib.sizes = FALSE]
dge <- calcNormFactors(dge)

# 批次效应矫正
v <- voomWithQualityWeights(dge, design, plot = TRUE)
norm_exp <- v$E

# 计算差异基因
fit <- lmFit(v, design)
cont.matrix <- makeContrasts(
  Invasion_0_14 = worm_14d - metacercarie,   # 0d 到 14d 的转变
  Maturation_14_28 = worm_28d - worm_14d,    # 14d 到 28d 的转变
  levels = design
)

# 3. 计算差异
fit2 <- contrasts.fit(fit, cont.matrix)
fit2 <- eBayes(fit2)

# 4. 提取 0-14d 上调基因 (logFC > 1, 显著性 < 0.05)
res_0_14 <- topTable(fit2, coef = "Invasion_0_14", n = Inf)
deg_0_14_genes <- rownames(res_0_14[abs(res_0_14$logFC) > 0.5 & res_0_14$adj.P.Val < 0.05, ])
GOterm<-run_go_enrich(deg_0_14_genes)
write.csv(as.data.frame(GOterm),"GO_0_14_genes.csv")
KEGGterm<-run_kegg_enrich(deg_0_14_genes)
write.csv(as.data.frame(KEGGterm),"KEGG_0_14_genes.csv")


res_0_14 <- topTable(fit2, coef = "Invasion_0_14", n = Inf)
deg_0_14_genes <- rownames(res_0_14[abs(res_0_14$logFC) > 0.5 & res_0_14$adj.P.Val < 0.05, ])
GOterm<-run_go_enrich(deg_0_14_genes)
write.csv(as.data.frame(GOterm),"GO_0_14_genes.csv")
KEGGterm<-run_kegg_enrich(deg_0_14_genes)
write.csv(as.data.frame(KEGGterm),"KEGG_0_14_genes.csv")

res_14_28 <- topTable(fit2, coef = "Maturation_14_28", n = Inf)
deg_14_28_genes <- rownames(res_14_28[abs(res_14_28$logFC) > 0.5 & res_14_28$adj.P.Val < 0.05, ])
GOterm<-run_go_enrich(deg_14_28_genes)
write.csv(as.data.frame(GOterm),"GO_14_28_genes.csv")
KEGGterm<-run_kegg_enrich(deg_14_28_genes)
write.csv(as.data.frame(KEGGterm),"KEGG_14_28_genes.csv")

saveRDS(norm_exp,"/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs/norm_exp.RDS")

# k=8
{
  #C均值模糊聚类
  library(Mfuzz)
  stage <- sapply(colnames(norm_exp), function(x) strsplit(x, "-")[[1]][1])
  stage_levels <- c("metacercarie", "worm_14d", "worm_28d", "Adult")
  expr_stage <- sapply(stage_levels, function(g){
  rowMeans(norm_exp[, stage == g, drop = FALSE])
  })
  expr_stage <- as.matrix(expr_stage)
  eset <- ExpressionSet(assayData = expr_stage)
  eset <- standardise(eset)
  m1 <- mestimate(eset)
  m1
  mfuzz_cluster <- mfuzz(eset, c=8, m=m1)
  pdf("mfuzz_cluster_8_plot.pdf",width = 13,height = 3)
  cluster_plot<-mfuzz.plot2(eset, mfuzz_cluster, centre.col = "black",
      mfrow=c(1,4), x11= FALSE,centre=TRUE, min.mem = 0.3,centre.lwd=0.2,
      time.labels=colnames(expr_stage))
  dev.off()
  cluster_mfuzz<-sapply(mfuzz_cluster$cluster %>% unique(.),function(x){ which(x==mfuzz_cluster$cluster)  } )
  names(cluster_mfuzz)<-mfuzz_cluster$cluster %>% unique(.)

  # 循环对八个mfuzz进行富集分析
  dir.create("mfuzz_k8")
  anno_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/anno_info.txt",header=T)
  for(i in 1:length(cluster_mfuzz))
  {
    write.table(names(cluster_mfuzz[[i]]),paste0("mfuzz_k8/Genes_",i,".txt"),row.names=F,col.names=F,quote=F)
    GOterm<-run_go_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(GOterm),paste0("mfuzz_k8/GO_",i,".csv"))
    if(dim(as.data.frame(GOterm))[1] > 0)
    {
      p1<-dotplot(GOterm, showCategory = 15)
      ggsave(p1,filename=paste0("mfuzz_k8/GO_",i,".pdf"),height=12)
    }

    
    KEGGterm<-run_kegg_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(KEGGterm),paste0("mfuzz_k8/KEGG_",i,".csv"))
    if(dim(as.data.frame(KEGGterm))[1] > 0)
    {
      p2<-dotplot(KEGGterm, showCategory = 15)
      ggsave(p2,filename=paste0("mfuzz_k8/KEGG_",i,".pdf"),height=12)
    }
    print(i)
  }
}

# k=6
{
  #C均值模糊聚类
  library(Mfuzz)
  stage <- sapply(colnames(norm_exp), function(x) strsplit(x, "-")[[1]][1])
  stage_levels <- c("metacercarie", "worm_14d", "worm_28d", "Adult")
  expr_stage <- sapply(stage_levels, function(g){
  rowMeans(norm_exp[, stage == g, drop = FALSE])
  })
  expr_stage <- as.matrix(expr_stage)
  eset <- ExpressionSet(assayData = expr_stage)
  eset <- standardise(eset)
  m1 <- mestimate(eset)
  m1
  mfuzz_cluster <- mfuzz(eset, c=6, m=m1)
  pdf("mfuzz_cluster_6_plot.pdf",width = 13,height = 3)
  cluster_plot<-mfuzz.plot2(eset, mfuzz_cluster, centre.col = "black",
      mfrow=c(1,4), x11= FALSE,centre=TRUE, min.mem = 0.3,centre.lwd=0.2,
      time.labels=colnames(expr_stage))
  dev.off()
  cluster_mfuzz<-sapply(mfuzz_cluster$cluster %>% unique(.),function(x){ which(x==mfuzz_cluster$cluster)  } )
  names(cluster_mfuzz)<-mfuzz_cluster$cluster %>% unique(.)

  # 循环对八个mfuzz进行富集分析
  dir.create("mfuzz_k6")
  anno_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/anno_info.txt",header=T)
  for(i in 1:length(cluster_mfuzz))
  {
    write.table(names(cluster_mfuzz[[i]]),paste0("mfuzz_k6/Genes_",i,".txt"),row.names=F,col.names=F,quote=F)
    GOterm<-run_go_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(GOterm),paste0("mfuzz_k6/GO_",i,".csv"))
    if(dim(as.data.frame(GOterm))[1] > 0)
    {
      p1<-dotplot(GOterm, showCategory = 15)
      ggsave(p1,filename=paste0("mfuzz_k6/GO_",i,".pdf"),height=12)
    }

    KEGGterm<-run_kegg_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(KEGGterm),paste0("mfuzz_k6/KEGG_",i,".csv"))
    if(dim(as.data.frame(KEGGterm))[1] > 0)
    {
      p2<-dotplot(KEGGterm, showCategory = 15)
      ggsave(p2,filename=paste0("mfuzz_k6/KEGG_",i,".pdf"),height=12)
    }
    print(i)
  }
}

# k=5
{
  set.seed(12345)
  #C均值模糊聚类
  library(Mfuzz)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(Biobase)

  # -----------------------------
  # 1. 前面你的 Mfuzz 聚类部分不变
  # -----------------------------
  stage <- sapply(colnames(norm_exp), function(x) strsplit(x, "-")[[1]][1])
  stage_levels <- c("metacercarie", "worm_14d", "worm_28d", "Adult")
  stage_labels <- c("0d", "14d", "28d", "56d")

  expr_stage <- sapply(stage_levels, function(g){
    rowMeans(norm_exp[, stage == g, drop = FALSE])
  })
  expr_stage <- as.matrix(expr_stage)

  eset <- ExpressionSet(assayData = expr_stage)
  eset <- standardise(eset)

  m1 <- mestimate(eset)
  mfuzz_cluster <- mfuzz(eset, c = 5, m = m1)

  expr_data <- exprs(eset)
  gene_ids <- rownames(exprs(eset))

# # 提取每个基因被硬分配到的 Cluster 编号 (1 到 5)
# cluster_assignments <- mfuzz_cluster$cluster

# # 提取极其关键的 Membership 矩阵 (行是基因，列是 1-5 个 Cluster 的归属度概率)
# membership_matrix <- mfuzz_cluster$membership

# # 提取每个基因在它所属的那个 Cluster 中的“最大归属度” (也就是它有多像这个簇的核心轨迹)
# max_membership <- apply(membership_matrix, 1, max)
# mfuzz_results_df <- data.frame(
#   GeneID = gene_ids,
#   Cluster = paste0("Cluster_", cluster_assignments), # 加上前缀方便看，如 "Cluster_3"
#   Membership = max_membership,
#   stringsAsFactors = FALSE
# )
# # ==========================================
# # 2. 拼装成一张极其高大上的“全知全能表”
# # ==========================================
# c <- data.frame(
#   GeneID = gene_ids,
#   Cluster = paste0("Cluster_", cluster_assignments), # 加上前缀方便看，如 "Cluster_3"
#   Membership = max_membership,
#   stringsAsFactors = FALSE
# )

# # ==========================================
# # 3. 按 Cluster 分组，并按 Membership 降序排列 (极其关键的排序！)
# # 这保证了你打开表格时，排在最前面的都是这个簇的“绝对核心基因 (Core genes)”
# # ==========================================
# mfuzz_results_df <- mfuzz_results_df %>%
#   arrange(Cluster, desc(Membership))

# # 看一眼你的战果 (前 10 个最核心的基因)
# head(mfuzz_results_df, 10)
# write.csv(mfuzz_results_df, "Mfuzz_k5_All_Genes_Clustering.csv", row.names = FALSE)
# mfuzz_results_df[match(genes_09,mfuzz_results_df[,1]),2]
# mfuzz_results_df[match(genes_05,mfuzz_results_df[,1]),2]

membership_val <- apply(mfuzz_cluster$membership, 1, max)
cluster_id <- mfuzz_cluster$cluster
plot_df <- data.frame(
  GeneID = rownames(expr_data),
  Cluster = paste0("Cluster ", cluster_id),
  Membership = membership_val,
  expr_data
)

# plot_df <- plot_df %>%
#   mutate(
#     Cluster = case_when(
#       Cluster == "Cluster 1" ~ "Cluster_TEMP_3", # 把现在的1改成暂时的3
#       Cluster == "Cluster 2" ~ "Cluster_TEMP_5", 
#       Cluster == "Cluster 3" ~ "Cluster_TEMP_1", 
#       Cluster == "Cluster 4" ~ "Cluster_TEMP_4", 
#       Cluster == "Cluster 5" ~ "Cluster_TEMP_2", 
#       TRUE ~ Cluster
#     )
#   ) %>%
#   # 把 TEMP 去掉，变成最终的纯净名字
#   mutate(Cluster = gsub("_TEMP_", " ", Cluster))

# 重命名完成后，再进行后续的 pivot_longer 和排序
plot_df_long <- pivot_longer(
  plot_df,
  cols = all_of(stage_levels),
  names_to = "TimePoint",
  values_to = "Expression"
)

plot_df_long$Cluster <- factor(plot_df_long$Cluster, levels = paste0("Cluster ", 1:5))

plot_df_long$TimePoint <- factor(plot_df_long$TimePoint, levels = stage_levels, labels = stage_labels)
plot_df_long$Cluster <- factor(plot_df_long$Cluster, levels = paste0("Cluster ", 1:5))

# 计算每个 cluster 的加权中心线
centroid_df <- plot_df_long %>%
  group_by(Cluster, TimePoint) %>%
  summarise(
    Centroid_Expr = sum(Expression * Membership) / sum(Membership),
    .groups = "drop"
  )

# 只保留 membership > 0.3 的基因
plot_df_clean <- plot_df_long %>%
  filter(Membership > 0.3) %>%
  arrange(Membership)

# -----------------------------
# 2. 给每个 Cluster 设一个底色
#    然后按 Membership 渐变到红色
# -----------------------------
cluster_base_cols <- c(
  "Cluster 1" = "#ffddd2",  
  "Cluster 2" = "#d8e2dc", 
  "Cluster 3" = "#e7c6ff",  
  "Cluster 4" = "#eaf2d7",  
  "Cluster 5" = "#b3dee2"   
)

high_col <- "#C81D25"  # 中心高归属度统一渐变到红色

# 颜色插值函数：base_color -> red
make_cluster_gradient <- function(base_col, membership, low = 0.3, high = 1, high_col = "#C81D25") {
  x <- (membership - low) / (high - low)
  x <- pmin(pmax(x, 0), 1)

  ramp_fun <- grDevices::colorRamp(c(base_col, high_col))
  rgb_mat <- ramp_fun(x)

  grDevices::rgb(
    rgb_mat[, 1],
    rgb_mat[, 2],
    rgb_mat[, 3],
    maxColorValue = 255
  )
}

# 给每一行分配颜色
plot_df_clean$LineColor <- NA_character_

for (cl in levels(plot_df_clean$Cluster)) {
  idx <- plot_df_clean$Cluster == cl
  plot_df_clean$LineColor[idx] <- make_cluster_gradient(
    base_col = cluster_base_cols[cl],
    membership = plot_df_clean$Membership[idx],
    low = 0.3,
    high = 1,
    high_col = high_col
  )
}

library(ggplot2)
library(dplyr)
library(patchwork)

cluster_strip_cols  <- c(
  "Cluster 1" = "#ffddd2",  
  "Cluster 2" = "#d8e2dc", 
  "Cluster 3" = "#e7c6ff",  
  "Cluster 4" = "#eaf2d7",  
  "Cluster 5" = "#b3dee2"   
)

# 所有字体放大 1.5 倍
base_font_size <- 13 * 1.5
strip_font_size <- 5 * 1.5

make_strip_plot <- function(title, fill_col) {
  ggplot() +
    annotate("rect", xmin = 0, xmax = 1, ymin = 0, ymax = 1,
             fill = fill_col, color = "black", linewidth = 0.8) +
    annotate("text", x = 0.5, y = 0.5, label = title,
             fontface = "bold", size = strip_font_size) +
    theme_void() +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE)
}

make_cluster_main <- function(cl_name) {
  ggplot() +
    geom_line(
      data = plot_df_clean %>% filter(Cluster == cl_name),
      aes(
        x = TimePoint,
        y = Expression,
        group = GeneID,
        color = LineColor,
        alpha = Membership,
        size = Membership
      )
    ) +
    scale_color_identity() +
    scale_alpha_continuous(range = c(0.08, 0.8), guide = "none") +
    scale_size_continuous(range = c(0.2, 1.2), guide = "none") +
    geom_line(
      data = centroid_df %>% filter(Cluster == cl_name),
      aes(x = TimePoint, y = Centroid_Expr, group = 1),
      color = "black",
      linewidth = 1.1
    ) +
    geom_point(
      data = centroid_df %>% filter(Cluster == cl_name),
      aes(x = TimePoint, y = Centroid_Expr),
      shape = 21, fill = "white", color = "black",
      size = 2.3, stroke = 0.9
    ) +
    theme_classic(base_size = base_font_size) +
    theme(
      panel.grid = element_blank(),
      panel.border = element_blank(),   # 不显示上边框和右边框
      axis.line = element_line(color = "black", linewidth = 0.8), # 只保留x/y轴
      axis.text.x = element_text(face = "bold", color = "black", size = base_font_size),
      axis.text.y = element_text(color = "black", size = base_font_size),
      axis.title.x = element_text(face = "bold", size = base_font_size),
      axis.title.y = element_text(face = "bold", size = base_font_size),
      plot.margin = margin(2, 4, 4, 4)
    ) +
    labs(
      x = "Developmental Stage",
      y = "Standardized Expression (Z-score)"
    )
}

plot_list <- lapply(names(cluster_strip_cols), function(cl) {
  strip_p <- make_strip_plot(cl, cluster_strip_cols[cl])
  main_p  <- make_cluster_main(cl)

  strip_p / main_p + plot_layout(heights = c(0.12, 1))
})

# 拼成一排
final_plot <- wrap_plots(plot_list, ncol = 5)

ggsave("Figure_5A_split_ready.pdf", final_plot, width = 28, height = 6)

# 和默认参数的图作比较，以防比错了
  pdf("mfuzz_cluster_5_plot.pdf",width = 13,height = 3)
  cluster_plot<-mfuzz.plot2(eset, mfuzz_cluster, centre.col = "black",
      mfrow=c(1,4), x11= FALSE,centre=TRUE, min.mem = 0.3,centre.lwd=0.2,
      time.labels=colnames(expr_stage))
  dev.off()
  cluster_mfuzz<-sapply(mfuzz_cluster$cluster %>% unique(.),function(x){ which(x==mfuzz_cluster$cluster)  } )
  names(cluster_mfuzz)<-mfuzz_cluster$cluster %>% unique(.)





# 计算09/05与不同cluster的交集
library(dplyr)
library(ggplot2)
library(tidyr)
library(scales)

#--------------------------
# 1. 读取 05 / 09 基因列表
#--------------------------
genes_09 <- read.table(
  "/path/to/project/genome_adj/19_host/MEROPS/OG0000009/Paragonimus_proliferus.txt",
  stringsAsFactors = FALSE
)

genes_05 <- read.table(
  "/path/to/project/genome_adj/19_host/MEROPS/OG0000005/Paragonimus_proliferus.txt",
  stringsAsFactors = FALSE
)

genes_09 <- unique(as.character(genes_09[[1]]))
genes_05 <- unique(as.character(genes_05[[1]]))

#--------------------------
# 2. cluster 信息表
#--------------------------
gene_cluster_df <- data.frame(
  GeneID = rownames(expr_data),
  Cluster = paste0("Cluster ", cluster_id),
  Membership = membership_val,
  stringsAsFactors = FALSE
)
# 检测是否匹配
gene_cluster_df[match(names(cluster_mfuzz[[5]]),gene_cluster_df[,1]),2]



# 如果你想只用高置信度基因，可以打开这行
# gene_cluster_df <- gene_cluster_df %>% filter(Membership > 0.5)

#--------------------------
# 3. 只保留 05 和 09 的基因，并标记所属 family
#--------------------------
family_cluster_df <- gene_cluster_df %>%
  filter(GeneID %in% c(genes_05, genes_09)) %>%
  mutate(
    Family = case_when(
      GeneID %in% genes_05 ~ "OG0000005",
      GeneID %in% genes_09 ~ "OG0000009"
    )
  )

# 设置因子顺序
family_cluster_df$Family <- factor(
  family_cluster_df$Family,
  levels = c("OG0000005", "OG0000009")
)

family_cluster_df$Cluster <- factor(
  family_cluster_df$Cluster,
  levels = paste0("Cluster ", 1:5)
)

#--------------------------
# 4. 统计每个 family 在不同 cluster 中的基因数
#--------------------------
plot_df <- family_cluster_df %>%
  count(Family, Cluster, name = "Count") %>%
  complete(Family, Cluster, fill = list(Count = 0)) %>%   # 没有的组合补 0
  group_by(Family) %>%
  mutate(Percent = Count / sum(Count)) %>%
  ungroup()

print(plot_df)




#--------------------------
# 5. cluster 颜色：和你之前保持一致
#--------------------------
cluster_strip_cols <- c(
  "Cluster 1" = "#ffddd2",
  "Cluster 2" = "#d8e2dc",
  "Cluster 3" = "#e7c6ff",
  "Cluster 4" = "#eaf2d7",
  "Cluster 5" = "#b3dee2"
)

#--------------------------
# 6. 画竖着的百分比堆积图
#--------------------------
p_stack <- ggplot(plot_df, aes(x = Family, y = Percent, fill = Cluster)) +
  geom_col(width = 0.7, color = "black", linewidth = 0.3) +
  scale_fill_manual(values = cluster_strip_cols) +
  scale_y_continuous(
    labels = percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  labs(
    x = NULL,
    y = "Percentage within family",
    fill = NULL
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.text.x = element_text(face = "bold", color = "black", size = 13),
    axis.text.y = element_text(color = "black", size = 12),
    axis.title.y = element_text(face = "bold", size = 13),
    legend.position = "right"
  )

#print(p_stack)

ggsave(
  "OG0000005_OG0000009_cluster_percent_stacked_bar.pdf",
  p_stack,
  width = 5,
  height = 5
)

# -----------------------------
# 3. 作图
# -----------------------------
p_mfuzz_custom <- ggplot() +

  # 背景基因线：每个 Cluster 自己的颜色体系，向红色渐变
  geom_line(
    data = plot_df_clean,
    aes(
      x = TimePoint,
      y = Expression,
      group = GeneID,
      color = LineColor,
      alpha = Membership,
      size = Membership
    )
  ) +

  # 颜色直接使用预计算值
  scale_color_identity() +

  # Membership 仍然通过透明度和线宽表达
  scale_alpha_continuous(range = c(0.08, 0.8), guide = "none") +
  scale_size_continuous(range = c(0.2, 1.2), guide = "none") +

  # # 黑色中心趋势线
  # geom_line(
  #   data = centroid_df,
  #   aes(x = TimePoint, y = Centroid_Expr, group = 1),
  #   color = "black",
  #   linewidth = 1.2,
  #   alpha = 0.95
  # ) +

  # # 黑框白心点
  # geom_point(
  #   data = centroid_df,
  #   aes(x = TimePoint, y = Centroid_Expr),
  #   color = "black",
  #   fill = "white",
  #   shape = 21,
  #   size = 2.5,
  #   stroke = 1
  # ) +

  facet_wrap(~ Cluster, ncol = 5) +

  theme_bw(base_size = 15) +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey90", color = "black", linewidth = 1),
    strip.text = element_text(face = "bold", size = 16),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1.2),
    axis.text.x = element_text( color = "black", face = "bold", size = 13),
    axis.text.y = element_text(color = "black", size = 13),
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 20, hjust = 0.5, margin = margin(b = 15))
  ) +
  labs(
    x = "Developmental Stage",
    y = "Standardized Expression (Z-score)",
    title = "Temporal Transcriptomic Dynamics"
  )

# 保存
ggsave(
  "Figure_5A_Custom_Mfuzz_k5_5ColorsToRed.pdf",
  p_mfuzz_custom,
  width = 21,
  height = 5
)


  # 循环对八个mfuzz进行富集分析
  dir.create("mfuzz_k5")
  anno_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/anno_info.txt",header=T)
  for(i in 1:length(cluster_mfuzz))
  {
    tem_loc<-gene_cluster_df[match(names(cluster_mfuzz[[i]]),gene_cluster_df[,1]),2] %>% unique(.) %>% strsplit(.,split=" ") %>% unlist(.) %>% .[2]
    write.table(names(cluster_mfuzz[[i]]),paste0("mfuzz_k5/Genes_",tem_loc,".txt"),row.names=F,col.names=F,quote=F)
    GOterm<-run_go_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(GOterm),paste0("mfuzz_k5/GO_",tem_loc,".csv"))
    if(dim(as.data.frame(GOterm))[1] > 0)
    {
      p1<-dotplot(GOterm, showCategory = 15)
      ggsave(p1,filename=paste0("mfuzz_k5/GO_",tem_loc,".pdf"),height=12)
    }

    
    KEGGterm<-run_kegg_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(KEGGterm),paste0("mfuzz_k5/KEGG_",tem_loc,".csv"))
    if(dim(as.data.frame(KEGGterm))[1] > 0)
    {
      p2<-dotplot(KEGGterm, showCategory = 15)
      ggsave(p2,filename=paste0("mfuzz_k5/KEGG_",tem_loc,".pdf"),height=12)
    }
    print(i)
  }

### 查看我的扩张的基因都主要在哪些通路里面
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(grid)

GO_2<-read.csv("mfuzz_k5/GO_2.csv")
KEGG_2<-read.csv("mfuzz_k5/KEGG_2.csv")

GO_09<-run_go_enrich(genes_09)
write.csv(as.data.frame(GO_09),paste0("mfuzz_k5/GO_09.csv"))
KEGG_09<-run_kegg_enrich(genes_09)
write.csv(as.data.frame(KEGG_09),paste0("mfuzz_k5/KEGG_09.csv"))

GO_05<-run_go_enrich(genes_05)
write.csv(as.data.frame(GO_05),paste0("mfuzz_k5/GO_05.csv"))
KEGG_05<-run_kegg_enrich(genes_05)
write.csv(as.data.frame(KEGG_05),paste0("mfuzz_k5/KEGG_05.csv"))

anno<-c()
GO_all<-c()
KEGG_all<-c()
for(i in 1:5)
{
  KEGG<-read.csv(paste0("mfuzz_k5/KEGG_",i,".csv"))
  KEGG_all<-rbind(KEGG_all,KEGG)
  GO<-read.csv(paste0("mfuzz_k5/GO_",i,".csv"))
  GO_all<-rbind(GO_all,GO)
  anno<-c(anno,paste0("cluster_",i),"GO",GO$Description,"KEGG",KEGG$Description)
}
GO_all<-rbind(GO_all,read.csv("GO_0_14_genes.csv"),read.csv("GO_14_28_genes.csv"))

KEGG_all$GeneID_converted <- sapply(KEGG_all$geneID, convert_k_to_gene, ko_anno = ko_anno)
write.csv(anno,"mfuzz_k5/anno_cluster.csv")


# 读入关心的通路
funpaths<-read.csv("pick_paths2.csv",header=F)
funpaths$genes<-""

funpaths[which(!is.na(match(funpaths[,2],GO_all$Description))),3]<- GO_all[match(funpaths[,2],GO_all$Description) %>% .[!is.na(.)],"geneID"]
funpaths[which(!is.na(match(funpaths[,2],KEGG_all$Description))),3]<- KEGG_all[match(funpaths[,2],KEGG_all$Description) %>% .[!is.na(.)],"GeneID_converted"]
funpaths<-funpaths[""!=funpaths[,3],]

# 查看09位于哪些通路
KEGG_09<-read.csv("mfuzz_k5/KEGG_09.csv")
GO_09<-read.csv("mfuzz_k5/GO_09.csv")
combined_09 <- bind_rows(KEGG_09, GO_09)
write.csv(combined_09,"combined_09.csv")
combined_09<-combined_09[combined_09$p.adjust < 0.05,]
funpaths[match(combined_09$Description,funpaths[,2]) %>% .[!is.na(.)],2]


# 对基因进行拆分
models<-unique(funpaths[,1])

pick_genes<-c()
for(i in 1:length(models))
{
  tem_data<-cbind(models[i],funpaths[which(models[i]==funpaths),3] %>% sapply(.,function(x){  unlist(strsplit(x,split="\\/")) }) %>% 
  unlist(.) %>% unique(.))
  pick_genes<-rbind(pick_genes,tem_data)
}

pick_genes<-pick_genes[!is.na(pick_genes[,2]),]
pick_genes<-pick_genes[pick_genes[,2]!="",]
pick_genes <- as.data.frame(pick_genes)
pick_genes <- pick_genes[!grepl("K",pick_genes[,2]),]
pick_genes <- pick_genes[!is.na(match(pick_genes[,2],rownames(norm_exp))),] 


colnames(pick_genes) <- c("Model", "GeneID")
raw_exp_mat <- norm_exp[match(pick_genes[,2],rownames(norm_exp) ),]
m <- t(scale(t(raw_exp_mat)))
rownames(m) <- paste0(pick_genes$GeneID, "_", 1:nrow(pick_genes))
#m<-m[which(!is.na(m[,1])),]
target_genes <- rbind(as.matrix(cbind(read.table("/path/to/project/genome_adj/19_host/MEROPS/OG0000005/Paragonimus_proliferus.txt"),"OG0000005")),
                      as.matrix(cbind(read.table("/path/to/project/genome_adj/19_host/MEROPS/OG0000009/Paragonimus_proliferus.txt"),"OG0000009")))
colnames(target_genes)<-c("Genes","OGs")
target_genes<-as.data.frame(target_genes)

is_OG09 <- pick_genes$GeneID %in% target_genes$Genes[target_genes$OGs == "OG0000009"]
is_OG05 <- pick_genes$GeneID %in% target_genes$Genes[target_genes$OGs == "OG0000005"]
which(is_OG09)
which(is_OG05)

col_split <- sapply(colnames(m), function(x) strsplit(x, "-")[[1]][1])
col_split <- factor(col_split, levels = c("metacercarie", "worm_14d", "worm_28d", "Adult"))

# 顶部时间轴的颜色块
top_ha <- HeatmapAnnotation(
  Stage = anno_block(
    gp = gpar(fill = c("#124e78", "#ffffb3", "#f2bb05", "#d74e09"), col = "NA"),
    labels = levels(col_split),
    labels_gp = gpar(col = "NA", fontsize = 12, fontface = "bold")
  )
)

# 构建左侧注释条：红蓝两色极度抢眼，其他背景设为白色隐藏
family_status <- case_when(
  is_OG09 ~ "OG0000009 (Spear)",
  is_OG05 ~ "OG0000005 (Shield)",
  TRUE ~ "Background"
)

left_ha <- rowAnnotation(
  Family = family_status,
  col = list(Family = c("OG0000009 (Spear)" = "#e41a1c", 
                        "OG0000005 (Shield)" = "#377eb8", 
                        "Background" = "white")),
  show_annotation_name = FALSE,
  width = unit(4, "mm"),
  annotation_legend_param = list(title = "Expanded Families")
)

# --- 行切片 (功能模块) ---
row_split <- factor(pick_genes$Model, levels = unique(pick_genes$Model))

# 生成足够多的右侧模块颜色
model_colors <- RColorBrewer::brewer.pal(max(3, length(levels(row_split))), "Set3")[1:length(levels(row_split))]

# 构建右侧注释条：色块 + 空白文本区 (留给后面手动画字)
right_ha <- rowAnnotation(
  block = anno_block(gp = gpar(fill = model_colors, col = NA), width = unit(3, "mm")),
  empty_text = anno_empty(border = FALSE, width = unit(6, "cm")) # 给右侧文字留足 6cm 空间
)

col_fun <- colorRamp2(c(-2, 0, 2), c("#4575b4", "white", "#d73027"))


ht <- Heatmap(
  m,
  name = "Z-score",
  col = col_fun,
  
  # 聚类设置 (列绝不能聚类，行可以在模块内部聚类)
  cluster_columns = FALSE, 
  cluster_rows = TRUE,
  show_row_dend = FALSE,   # <- 关键：隐藏左侧行树
  # 切片设置
  row_split = row_split,
  column_split = col_split,
  cluster_row_slices = FALSE, # 保持你设置的模块顺序，不打乱
  
  # 外观设置
  show_row_names = FALSE,
  show_column_names = FALSE,
  row_title = NULL,
  column_title = NULL,
  
  # 加入我们的高定注释条
  top_annotation = top_ha,
  left_annotation = left_ha,
  right_annotation = right_ha,
  
  # 间距与边框
  border = FALSE,
  row_gap = unit(2, "mm"),
  column_gap = unit(2, "mm")
)
#ht
# ==========================================
# 5. 渲染图表并手工写上右侧模块名 (The Final Touch)
# ==========================================
pdf("Figure_5_Functional_Module_Heatmap2.pdf", width = 12, height = 10)

# 必须先 draw 出来，才能在上面加字
ht_drawn <- draw(ht, padding = unit(c(2, 10, 2, 2), "cm")) # 增加右侧留白

# 获取画出来的模块顺序
model_names <- levels(row_split)

# 循环在右侧空缺处写字！
for(i in 1:length(model_names)) {
  decorate_annotation("empty_text", slice = i, {
    # 巧妙利用 strwrap 自动折行，防止名字太长超出画框
    formatted_text <- paste(strwrap(model_names[i], width = 35), collapse = "\n")
    grid.text(formatted_text, x = unit(2, "mm"), just = "left", 
              gp = gpar(fontsize = 12, fontface = "bold"))
  })
}

dev.off()

stage_labels <- c("0d", "14d", "28d", "56d")
colnames(norm_exp)<-gsub("metacercarie","0d",colnames(norm_exp))
colnames(norm_exp)<-gsub("worm_14d","14d",colnames(norm_exp))
colnames(norm_exp)<-gsub("worm_28d","28d",colnames(norm_exp))
colnames(norm_exp)<-gsub("Adult","56d",colnames(norm_exp))

dir.create("Paths")
target_models <- c("Reproductive Protein Synthesis", 
                   "Host-Parasite Interaction", 
                   "Lysosomal Degradation", 
                   "Phagosome-Autophagy Turnover")
tmodel_path<-c()
for(i in 1:length(target_models))
{
  tem_data<-funpaths[which(target_models[i]==funpaths[,1]),]
  for(j in 1:dim(tem_data)[1])
  {
    tem_path<-paste0("Paths/",tem_data[j,1]) %>% gsub(" ","_",.)
    dir.create(tem_path)
    gene_ids <- unlist(strsplit(tem_data[j, 3], split = "/"))
    valid_genes <- gene_ids[gene_ids %in% rownames(norm_exp)]
    plot_mat <- norm_exp[valid_genes, , drop = FALSE]
    plot_m <- t(scale(t(plot_mat)))
    pdf_path <- paste0(tem_path, "/",gsub(" ","_",tem_data[j, 2]) ,".pdf")
        pdf(pdf_path, width = 7, height = 9)
    
    p <- Heatmap(
      plot_m,
      name = "Z-score",
      column_title = paste0(tem_data[j, 1], "\n", tem_data[j, 2]),
      col = col_fun,
      cluster_columns = FALSE,    # 时间轴不聚类
      cluster_rows = TRUE,       # 基因间聚类看趋势
      column_split = col_split,  # 按时间阶段切分
      show_row_names = length(valid_genes) < 50, # 基因太多就不显示名字
      row_names_gp = gpar(fontsize = 14),
      border = TRUE,
      heatmap_legend_param = list(
          title_gp = gpar(fontsize = 16),              # 图例标题字体大小
          labels_gp = gpar(fontsize = 12)              # 图例标签字体大小
      )
    )
    print(p)
    dev.off()
  }
}







}

# k=4
{
  #C均值模糊聚类
  library(Mfuzz)
  stage <- sapply(colnames(norm_exp), function(x) strsplit(x, "-")[[1]][1])
  stage_levels <- c("metacercarie", "worm_14d", "worm_28d", "Adult")
  expr_stage <- sapply(stage_levels, function(g){
  rowMeans(norm_exp[, stage == g, drop = FALSE])
  })
  expr_stage <- as.matrix(expr_stage)
  eset <- ExpressionSet(assayData = expr_stage)
  eset <- standardise(eset)
  m1 <- mestimate(eset)
  m1
  mfuzz_cluster <- mfuzz(eset, c=4, m=m1)
  pdf("mfuzz_cluster_4_plot.pdf",width = 13,height = 3)
  cluster_plot<-mfuzz.plot2(eset, mfuzz_cluster, centre.col = "black",
      mfrow=c(1,4), x11= FALSE,centre=TRUE, min.mem = 0.3,centre.lwd=0.2,
      time.labels=colnames(expr_stage))
  dev.off()
  cluster_mfuzz<-sapply(mfuzz_cluster$cluster %>% unique(.),function(x){ which(x==mfuzz_cluster$cluster)  } )
  names(cluster_mfuzz)<-mfuzz_cluster$cluster %>% unique(.)

  # 循环对八个mfuzz进行富集分析
  dir.create("mfuzz_k4")
  anno_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/anno_info.txt",header=T)
  for(i in 1:length(cluster_mfuzz))
  {
    write.table(names(cluster_mfuzz[[i]]),paste0("mfuzz_k4/Genes_",i,".txt"),row.names=F,col.names=F,quote=F)
    GOterm<-run_go_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(GOterm),paste0("mfuzz_k4/GO_",i,".csv"))
    if(dim(as.data.frame(GOterm))[1] > 0)
    {
      p1<-dotplot(GOterm, showCategory = 15)
      ggsave(p1,filename=paste0("mfuzz_k4/GO_",i,".pdf"),height=12)
    }

    
    KEGGterm<-run_kegg_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(KEGGterm),paste0("mfuzz_k4/KEGG_",i,".csv"))
    if(dim(as.data.frame(KEGGterm))[1] > 0)
    {
      p2<-dotplot(KEGGterm, showCategory = 15)
      ggsave(p2,filename=paste0("mfuzz_k4/KEGG_",i,".pdf"),height=12)
    }
    print(i)
  }
}


######_____________________目前来说，k=5的效果是最好的，所以我们使用_________######
# 查看聚类的分布
cluster_path<-"/path/to/project/genome_adj/19_host/mfuzz_k5"
files<-dir(cluster_path) %>% .[grep("Genes_",.)]

cluster_data<-c()
for(i in 1:length(files))
{
    data<-read.table(paste0(cluster_path,"/",files[i]),header=F )
    data$cluster<-paste0("cluster_",i)
    cluster_data<-rbind(cluster_data,data)
}
ES_og$cluster<-""
ES_og[!is.na(match(ES_og$Genes,cluster_data[,1])) ,3]<-cluster_data[match(ES_og$Genes,cluster_data[,1]) %>% .[!is.na(.)],2]
write.csv(ES_og,"mfuzz_k5/ES_og.csv",row.names=F)






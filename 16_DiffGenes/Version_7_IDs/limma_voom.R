rm(list=ls())
library(dplyr)
library(limma)
library(edgeR)
setwd("/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs")
rna_path<-"/path/to/project/genome_adj/16_DiffGenes/FeatureCount"
files<-dir(rna_path) %>% .[-grep(".summary",.)]

exp<-c()

for(i in 1:length(files))
{    
    data<-read.table(paste0(rna_path,"/",files[i]),header=T)
    exp<-cbind(exp,data[,7])
}
rownames(exp)<-data[,1]

colnames(exp)<- files %>% gsub("_counts.txt","",.)

#write.table(colnames(tpm),"sample_group.txt",sep="\t",quote=F,row.names=F,col.names=F)

group_info<-read.table("../sample_group.txt")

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
#v2 <- voomWithQualityWeights(dge, design2, plot = TRUE)
sample_weights <- data.frame(Sample = colnames(v$E), Weight = v$targets$sample.weights)
#sample_weights2 <- data.frame(Sample = colnames(v2$E), Weight = v2$targets$sample.weights)
# v_corrected <- removeBatchEffect(v$E, 
#                                  covariates = alignment_rate, 
#                                  design = model.matrix(~ 0 + group))
# norm_exp<-v_corrected

## 标准化
# dge <- DGEList(counts = counts, group = group)
# dge <- dge[filterByExpr(dge), , keep.lib.sizes = FALSE]
# # 查看权重
# v <- voomWithQualityWeights(dge, design, plot = TRUE)
# sample_weights <- data.frame(Sample = colnames(v$E), Weight = v$targets$sample.weights)
# design_with_rate <- model.matrix(~ 0 + group + alignment_rate)
# # 重新运行voom
# v <- voom(dge, design_with_rate, plot=TRUE)
# norm_exp <- v$E
# dge <- calcNormFactors(dge, method = "TMM")
# design <- model.matrix(~ 0 + group)
# colnames(design) <- levels(group)
# norm_logcpm <- cpm(dge, log = TRUE, prior.count = 1)




# 相关性计算
library(pheatmap)
library(RColorBrewer)
# 计算 Pearson 相关系数矩阵
cor_matrix <- cor(norm_exp, method = "pearson")

# 绘制热图
pdf("heatmap_samples.pdf")
pheatmap(cor_matrix, 
         clustering_distance_rows = "euclidean",
         clustering_distance_cols = "euclidean",
         clustering_method = "complete",
         color = colorRampPalette(c("blue", "white", "red"))(100),
         display_numbers = TRUE,  # 显示具体数值
         main = "Sample Correlation Heatmap")
dev.off()

# PCA
library(ggplot2)

# 1. 进行 PCA 计算 (注意要对矩阵进行转置，PCA 要求行是样本，列是基因)
pca_res <- prcomp(t(norm_exp), scale. = TRUE)

# 2. 提取绘图数据
pca_data <- as.data.frame(pca_res$x)
pca_data$Sample <- rownames(pca_data)

# 3. 添加分组信息 (根据你的样本名规律自动提取)
# 假设格式是 "Adult-1", "worm_14d-1"
pca_data$Group <- gsub("-\\d+$", "", pca_data$Sample) 

# 4. 计算方差贡献率 (用于坐标轴标签)
percentVar <- round(100 * pca_res$sdev^2 / sum(pca_res$sdev^2))

# 5. 绘制 PCA 图
p1<-ggplot(pca_data, aes(x = PC1, y = PC2, color = Group, label = Sample)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_text(vjust = 1.5, size = 3) + # 显示样本名，方便查看离群点
  xlab(paste0("PC1: ", percentVar[1], "% variance")) +
  ylab(paste0("PC2: ", percentVar[2], "% variance")) +
  theme_bw() +
  ggtitle("PCA Plot of Samples") +
  theme(aspect.ratio = 1)
ggsave(p1,filename="PCA_samples.pdf")

# 差异计算,不使用批次效应矫正
fit <- lmFit(v, design)

# 先使用maSigPro去计算整体趋势
dir.create("maSigPro")
library(maSigPro)
Time <- rep(c(0, 14, 28, 42), each = 3)
Replicates <- rep(1:4, each = 3)
Group <- rep(1, 12)
edesign <- data.frame(Time = Time, Replicates = Replicates, Group = Group)
rownames(edesign) <- colnames(exp)
edesign
design_masig <- make.design.matrix(edesign, degree = 4)
design_masig$dis <- cbind(design_masig$dis, alignment_rate = alignment_rate)
head(design_masig$dis)
fit_p <- p.vector(as.matrix(norm_exp), design_masig, Q = 0.05, MT.adjust = "BH")
fit_t <- T.fit(fit_p, step.method = "backward", alfa = 0.05)
sigs <- get.siggenes(fit_t, rsq = 0.4, vars = "all")
DCG_genes<-sigs$sig.genes$sig.profiles
dim(DCG_genes)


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


# k=8
{
  #C均值模糊聚类
  library(Mfuzz)
  df_mean <- data.frame(
    Meta = rowMeans(DCG_genes[, 1:3]),
    W14d = rowMeans(DCG_genes[, 4:6]),
    W28d = rowMeans(DCG_genes[, 7:9]),
    Adult = rowMeans(DCG_genes[, 10:12])
  )
  eset <- new("ExpressionSet", exprs = as.matrix(df_mean))
  eset <- standardise(eset)
  m1 <- mestimate(eset)
  mfuzz_cluster <- mfuzz(eset, c=8, m=mestimate(eset))
  pdf("mfuzz_cluster_8_plot.pdf",width = 13,height = 3)
  cluster_plot<-mfuzz.plot2(eset, mfuzz_cluster, centre.col = "black",
      mfrow=c(1,4), x11= FALSE,centre=TRUE, min.mem = 0.3,centre.lwd=0.2,
      time.labels=colnames(df_mean))
  dev.off()
  cluster_mfuzz<-sapply(mfuzz_cluster$cluster %>% unique(.),function(x){ which(x==mfuzz_cluster$cluster)  } )
  names(cluster_mfuzz)<-mfuzz_cluster$cluster %>% unique(.)
  saveRDS(cluster_mfuzz,"cluster_mfuzz.RDS")

  # 循环对八个mfuzz进行富集分析
  dir.create("mfuzz_k8")
  anno_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/anno_info.txt",header=T)

  for(i in 1:length(cluster_mfuzz))
  {
    #genes<-anno_info[match(names(cluster_mfuzz[[i]]),anno_info[,5]),1] %>% .[!is.na(.)]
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
  df_mean <- data.frame(
    Meta = rowMeans(DCG_genes[, 1:3]),
    W14d = rowMeans(DCG_genes[, 4:6]),
    W28d = rowMeans(DCG_genes[, 7:9]),
    Adult = rowMeans(DCG_genes[, 10:12])
  )
  eset <- new("ExpressionSet", exprs = as.matrix(df_mean))
  eset <- standardise(eset)
  m1 <- mestimate(eset)
  mfuzz_cluster <- mfuzz(eset, c=6, m=mestimate(eset))
  pdf("mfuzz_cluster_6_plot.pdf",width = 13,height = 3)
  cluster_plot<-mfuzz.plot2(eset, mfuzz_cluster, centre.col = "black",
      mfrow=c(1,4), x11= FALSE,centre=TRUE, min.mem = 0.3,centre.lwd=0.2,
      time.labels=colnames(df_mean))
  dev.off()
  cluster_mfuzz<-sapply(mfuzz_cluster$cluster %>% unique(.),function(x){ which(x==mfuzz_cluster$cluster)  } )
  names(cluster_mfuzz)<-mfuzz_cluster$cluster %>% unique(.)
  saveRDS(cluster_mfuzz,"cluster_6_mfuzz.RDS")

  # 循环对六个mfuzz进行富集分析
  dir.create("mfuzz_k6")
  #anno_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/anno_info.txt",header=T)

  for(i in 1:length(cluster_mfuzz))
  {
    #genes<-anno_info[match(names(cluster_mfuzz[[i]]),anno_info[,5]),1]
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
  #C均值模糊聚类
  library(Mfuzz)
  df_mean <- data.frame(
    Meta = rowMeans(DCG_genes[, 1:3]),
    W14d = rowMeans(DCG_genes[, 4:6]),
    W28d = rowMeans(DCG_genes[, 7:9]),
    Adult = rowMeans(DCG_genes[, 10:12])
  )
  eset <- new("ExpressionSet", exprs = as.matrix(df_mean))
  eset <- standardise(eset)
  m1 <- mestimate(eset)
  mfuzz_cluster <- mfuzz(eset, c=5, m=mestimate(eset))
  pdf("mfuzz_cluster_5_plot.pdf",width = 13,height = 3)
  cluster_plot<-mfuzz.plot2(eset, mfuzz_cluster, centre.col = "black",
      mfrow=c(1,4), x11= FALSE,centre=TRUE, min.mem = 0.3,centre.lwd=0.2,
      time.labels=colnames(df_mean))
  dev.off()
  cluster_mfuzz<-sapply(mfuzz_cluster$cluster %>% unique(.),function(x){ which(x==mfuzz_cluster$cluster)  } )
  names(cluster_mfuzz)<-mfuzz_cluster$cluster %>% unique(.)
  saveRDS(cluster_mfuzz,"cluster_5_mfuzz.RDS")

  # 循环对六个mfuzz进行富集分析
  dir.create("mfuzz_k5")
  #anno_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/anno_info.txt",header=T)

  for(i in 1:length(cluster_mfuzz))
  {
    #genes<-anno_info[match(names(cluster_mfuzz[[i]]),anno_info[,5]),1]
    write.table(names(cluster_mfuzz[[i]]),paste0("mfuzz_k5/cluster_genes",i,".txt"),row.names=F,col.names=F,quote=F)
    GOterm<-run_go_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(GOterm),paste0("mfuzz_k5/GO_",i,".csv"))
    if(dim(as.data.frame(GOterm))[1] > 0)
    {
      p1<-dotplot(GOterm, showCategory = 15)
      ggsave(p1,filename=paste0("mfuzz_k5/GO_",i,".pdf"),height=12)
    }

    
    KEGGterm<-run_kegg_enrich(names(cluster_mfuzz[[i]]))
    write.csv(as.data.frame(KEGGterm),paste0("mfuzz_k5/KEGG_",i,".csv"))
    if(dim(as.data.frame(KEGGterm))[1] > 0)
    {
      p2<-dotplot(KEGGterm, showCategory = 15)
      ggsave(p2,filename=paste0("mfuzz_k5/KEGG_",i,".pdf"),height=12)
    }
    print(i)
  }
}

# k=4
{
  #C均值模糊聚类
  library(Mfuzz)
  df_mean <- data.frame(
    Meta = rowMeans(DCG_genes[, 1:3]),
    W14d = rowMeans(DCG_genes[, 4:6]),
    W28d = rowMeans(DCG_genes[, 7:9]),
    Adult = rowMeans(DCG_genes[, 10:12])
  )
  eset <- new("ExpressionSet", exprs = as.matrix(df_mean))
  eset <- standardise(eset)
  m1 <- mestimate(eset)
  mfuzz_cluster <- mfuzz(eset, c=4, m=mestimate(eset))
  pdf("mfuzz_cluster_4_plot.pdf",width = 13,height = 3)
  cluster_plot<-mfuzz.plot2(eset, mfuzz_cluster, centre.col = "black",
      mfrow=c(1,4), x11= FALSE,centre=TRUE, min.mem = 0.3,centre.lwd=0.2,
      time.labels=colnames(df_mean))
  dev.off()
  cluster_mfuzz<-sapply(mfuzz_cluster$cluster %>% unique(.),function(x){ which(x==mfuzz_cluster$cluster)  } )
  names(cluster_mfuzz)<-mfuzz_cluster$cluster %>% unique(.)
  saveRDS(cluster_mfuzz,"cluster_4_mfuzz.RDS")

  # 循环对六个mfuzz进行富集分析
  dir.create("mfuzz_k4")
  #anno_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/anno_info.txt",header=T)

  for(i in 1:length(cluster_mfuzz))
  {
    #genes<-anno_info[match(names(cluster_mfuzz[[i]]),anno_info[,5]),1]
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

########################################################____________________________第二部分_____________________________________________________
pre_data<-function(x){
  clean_kegg <- x %>%
  filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|kegg:", Description, ignore.case = TRUE)) %>%
  arrange(pvalue) %>% # 按显著性排序
#  dplyr::slice(1:15) %>%    # 取清洗后的前10名
  mutate(
    # 自动换行，防止描述太长挤占画布
    Description = str_wrap(Description, width = 45),
    # 锁定排序顺序：按 p 值从显著到不显著排列
    Description = reorder(Description, -pvalue)
  ) %>% 
  arrange(desc(RichFactor)) %>%
  mutate(Description_Short = fct_inorder(Description))

  clean_kegg$Description<-as.character(clean_kegg$Description)


  clean_kegg$GeneRatio <- as.numeric(str_extract(clean_kegg$GeneRatio, "^[0-9]+")) /
    as.numeric(str_extract(clean_kegg$GeneRatio, "(?<=/)[0-9]+"))
  clean_kegg<-clean_kegg[order(clean_kegg$GeneRatio),]
  clean_kegg$Description<-factor(clean_kegg$Description,levels=unique(clean_kegg$Description))
  return(clean_kegg)
}



###########----------------------------------------第一簇可视化
genes<-anno_info[match(names(cluster_mfuzz[[1]]),anno_info[,5]),1]
KEGGterm<-run_kegg_enrich(genes)

kegg_df<-KEGGterm@result
cluster1<-read.table("mfuzz_k4/cluster1.txt",sep="\t")
kegg_df<-kegg_df[match(cluster1[,1],kegg_df$Description),]


clean_kegg <- kegg_df %>%
  filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|kegg:", Description, ignore.case = TRUE)) %>%
  arrange(pvalue) %>% # 按显著性排序
#  dplyr::slice(1:15) %>%    # 取清洗后的前10名
  mutate(
    # 自动换行，防止描述太长挤占画布
    Description = str_wrap(Description, width = 45),
    # 锁定排序顺序：按 p 值从显著到不显著排列
    Description = reorder(Description, -pvalue)
  ) %>% 
  arrange(desc(RichFactor)) %>%
  mutate(Description_Short = fct_inorder(Description))

clean_kegg$Description<-as.character(clean_kegg$Description)


clean_kegg$GeneRatio <- as.numeric(str_extract(clean_kegg$GeneRatio, "^[0-9]+")) /
  as.numeric(str_extract(clean_kegg$GeneRatio, "(?<=/)[0-9]+"))
clean_kegg<-clean_kegg[order(clean_kegg$GeneRatio),]
clean_kegg$Description<-factor(clean_kegg$Description,levels=unique(clean_kegg$Description))

p<-ggplot(data = clean_kegg, aes(x = Description, y = GeneRatio, fill = -log10(p.adjust))) +
  geom_point(aes(size = Count), shape = 21, colour = "black") + # 绘制散点
  labs(
    x = NULL, 
    y = "GeneRatio", 
    title = "KEGG Enrichment", 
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
ggsave(p,filename="mfuzz_k4/cluster1_Enrichment.pdf", width = 8, height = 7)


###########----------------------------------------第二簇可视化
genes<-anno_info[match(names(cluster_mfuzz[[1]]),anno_info[,5]),1]
cluster2<-read.table("mfuzz_k4/cluster2.txt",sep="\t")
KEGGterm<-run_kegg_enrich(genes)
GOterm<-run_go_enrich(genes)

kegg_df <- KEGGterm@result
go_df <- GOterm@result

colnames(kegg_df)
colnames(go_df)
merged_df <- bind_rows(kegg_df, go_df)
merged_df<-merged_df[match(cluster2[,1],merged_df$Description),]

df<-pre_data(merged_df)

p<-ggplot(data = df, aes(x = Description, y = GeneRatio, fill = -log10(p.adjust))) +
  geom_point(aes(size = Count), shape = 21, colour = "black") + # 绘制散点
  labs(
    x = NULL, 
    y = "GeneRatio", 
    title = "KEGG/GO Enrichment", 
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
ggsave(p,filename="mfuzz_k4/cluster2_Enrichment.pdf", width = 8, height = 7)

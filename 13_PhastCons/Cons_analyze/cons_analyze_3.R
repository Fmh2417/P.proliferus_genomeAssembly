# ==============================================================================
# 最终版：基于 50% 比对背景与低保守前景的 GO/KEGG 富集与可视化
# ==============================================================================
rm(list = ls())
library(dplyr)
library(ggplot2)
library(tidyverse)
library(scales)
library(clusterProfiler)
library(GO.db)
library(httr)

# 避免 KEGG 在线连接超时与证书报错
set_config(config(ssl_verifypeer = 0L, ssl_verifyhost = 0L))
options(timeout = 600)

setwd("/path/to/project/genome_adj/13_PhastCons/Cons_analyze")

message(">>> 1. 正在读取最终基因名单并进行 ID 映射...")
anno_info_path <- "/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/anno_info.txt"
if (!file.exists(anno_info_path)) {
  anno_info_path <- "/path/to/project/genome_adj/14_GeneAnnotation/anno_info.txt"
}
anno_info <- read.delim(anno_info_path, header = TRUE)

# 读取最终敲定的前景 (5482) 与背景 (7139)
fg_ppro <- readLines("foreground_genes_final.txt")
bg_ppro <- readLines("background_genes_final.txt")

fg_genes <- na.omit(unique(anno_info$ID[match(fg_ppro, anno_info$NewID)]))
bg_genes <- na.omit(unique(anno_info$ID[match(bg_ppro, anno_info$NewID)]))

message(paste0(">>> 成功匹配前景基因 (evm ID): ", length(fg_genes)))
message(paste0(">>> 成功匹配背景基因 (evm ID): ", length(bg_genes)))

message(">>> 2. 正在解析 eggNOG 注释...")
emapper_path <- "/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Emapper/emapper_Anno.emapper.annotations"
emapper <- read.delim(emapper_path, sep = "\t", skip = 4, header = TRUE)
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

goterms <- AnnotationDbi::select(GO.db, keys = unique(go_anno$GO), columns = c("GOID", "TERM"), keytype = "GOID")

# 严格定义来自可评估背景的 Universe
go_universe <- intersect(bg_genes, unique(go_anno$GeneID))
ko_universe <- unique(ko_anno$KO[ko_anno$GeneID %in% bg_genes])

# ==============================================================================
# 3. 运行 GO 富集与可视化出图
# ==============================================================================
message(">>> 3. 正在运行最终 GO 富集分析...")
GOterm <- enricher(gene = fg_genes,
                   universe = go_universe,  # 严格传入 7139 背景
                   TERM2GENE = go_anno[, c("GO", "GeneID")],
                   TERM2NAME = goterms,
                   pvalueCutoff = 0.05,
                   pAdjustMethod = "BH")

write.csv(GOterm@result, "uncons_gene_GO_final.csv", row.names = FALSE)
message(">>> 成功保存表格: uncons_gene_GO_final.csv")

# 绘图清洗
go_df <- GOterm@result
clean_go <- go_df %>%
  filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|GO:", Description, ignore.case = TRUE)) %>%
  arrange(pvalue) %>%
  dplyr::slice(1:15) %>%
  mutate(
    Description = str_wrap(Description, width = 45),
    Description = reorder(Description, -pvalue)
  )

clean_go$Description <- as.character(clean_go$Description)
clean_go$GeneRatio <- as.numeric(str_extract(clean_go$GeneRatio, "^[0-9]+")) /
  as.numeric(str_extract(clean_go$GeneRatio, "(?<=/)[0-9]+"))
clean_go <- clean_go[order(clean_go$GeneRatio), ]
clean_go$Description <- factor(clean_go$Description, levels = unique(clean_go$Description))

p1 <- ggplot(data = clean_go, aes(x = Description, y = GeneRatio, fill = -log10(pvalue))) +
  geom_point(aes(size = Count), shape = 21, colour = "black") +
  labs(
    x = NULL, 
    y = "GeneRatio", 
    title = "GO Enrichment (Assessable Low-Conservation vs Universe)", 
    fill = bquote("-"~Log[10]~"(raw p)"),
    size = "Gene Count"
  ) +
  scale_fill_gradientn(colours = c("#e9d8a6", "#ca6702", "#9b2226")) +
  scale_size_continuous(range = c(4, 8)) +
  coord_flip() + 
  theme_bw() + 
  theme(
    plot.title = element_text(hjust = 0.5, size = 15, color = "black", face = "bold"),
    axis.title.y = element_text(size = 18),
    axis.title.x = element_text(size = 10),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 10)
  )

ggsave("GO_Enrichment_final.pdf", plot = p1, width = 7.5, height = 7)
message(">>> 成功导出高清图: GO_Enrichment_final.pdf")

# ==============================================================================
# 4. 运行 KEGG 富集与可视化出图
# ==============================================================================
message(">>> 4. 正在运行最终 KEGG 富集分析...")
fg_kos <- unique(ko_anno$KO[ko_anno$GeneID %in% fg_genes])

tryCatch({
  KEGGterm <- enrichKEGG(gene = fg_kos,
                         universe = ko_universe,
                         organism = "ko",
                         keyType = "kegg",
                         pvalueCutoff = 0.05)
  write.csv(KEGGterm@result, "uncons_gene_KEGG_final.csv", row.names = FALSE)
  message(">>> 成功保存表格: uncons_gene_KEGG_final.csv")
  
  kegg_df <- KEGGterm@result
  clean_kegg <- kegg_df %>%
    filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|kegg:", Description, ignore.case = TRUE)) %>%
    arrange(pvalue) %>%
    dplyr::slice(1:15) %>%
    mutate(
      Description = str_wrap(Description, width = 45),
      Description = reorder(Description, -pvalue)
    )
  
  clean_kegg$Description <- as.character(clean_kegg$Description)
  clean_kegg$GeneRatio <- as.numeric(str_extract(clean_kegg$GeneRatio, "^[0-9]+")) /
    as.numeric(str_extract(clean_kegg$GeneRatio, "(?<=/)[0-9]+"))
  clean_kegg <- clean_kegg[order(clean_kegg$GeneRatio), ]
  clean_kegg$Description <- factor(clean_kegg$Description, levels = unique(clean_kegg$Description))
  
  p2 <- ggplot(data = clean_kegg, aes(x = Description, y = GeneRatio, fill = -log10(pvalue))) +
    geom_point(aes(size = Count), shape = 21, colour = "black") +
    labs(
      x = NULL, 
      y = "GeneRatio", 
      title = "KEGG Enrichment (Assessable Low-Conservation vs Universe)", 
      fill = bquote("-"~Log[10]~"(raw p)"),
      size = "Gene Count"
    ) +
    scale_fill_gradientn(colours = c("#e9d8a6", "#ca6702", "#9b2226")) +
    scale_size_continuous(range = c(4, 8)) +
    coord_flip() + 
    theme_bw() + 
    theme(
      plot.title = element_text(hjust = 0.5, size = 15, color = "black", face = "bold"),
      axis.title.y = element_text(size = 18),
      axis.title.x = element_text(size = 10),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      legend.title = element_text(size = 10),
      legend.text = element_text(size = 10)
    )
  ggsave("KEGG_Enrichment_final.pdf", plot = p2, width = 7.5, height = 7)
  message(">>> 成功导出高清图: KEGG_Enrichment_final.pdf")
}, error = function(e) {
  message(">>> KEGG 网络连接受限，跳过 KEGG 重新绘图。")
})

message(">>> 全部终极可视化任务圆满完成！")
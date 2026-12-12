rm(list=ls())
library(dplyr)
library(ggplot2)
library(tidyverse)
library(scales)
library(clusterProfiler)
library(GO.db)

setwd("/path/to/project/genome_adj/13_PhastCons/Cons_analyze")

# ==============================================================================
# 第一部分：全基因组保守性差异计算与画图
# ==============================================================================
chr_locs<-read.table("windows.bed") # 读入坐标
consdata<-chr_locs
consdata$meanCons<-0
colnames(consdata)[1:3] <- c("Chr", "Start", "End")
bed_cons<-read.table("bedCsons.bed",sep="\t",fill=T)
for(i in 1:dim(consdata)[1])
{
  consum<-bed_cons[(bed_cons[,1]==consdata[i,1]) & (bed_cons[,2] > consdata[i,2]) & (bed_cons[,3] <= consdata[i,3]),4] %>% as.numeric(.) %>% sum(.)
  consdata[i,4]<- consum/(consdata[i,3]-consdata[i,2])
}
consdata<-as.data.frame(consdata)
colnames(consdata) <- c("Chr", "Start", "End","meanCons")

consdata$Chr<-gsub("scaffold_","Chr",consdata$Chr)
consdata$Start<-consdata$Start/1000000
consdata$End<-consdata$End/1000000
consdata$Consdiff<-consdata[,4]-mean(consdata[,4])

df<-consdata
df$Chr<-factor(df$Chr,levels =unique(df$Chr))

color_palette <- c("Positive" = "#377EB8", "Negative" = "#FF7F00")

p <- ggplot(df) +
  geom_rect(aes(xmin = Start, 
                xmax = End, 
                ymin = 0, 
                ymax = Consdiff, 
                fill = ifelse(Consdiff > 0, "Positive", "Negative")),
            alpha = 1) +
  scale_fill_manual(values = color_palette, 
                    name = "Cons. Difference",
                    labels = c("Positive" = "> 0 (More Conserved)", 
                               "Negative" = "< 0 (Less Conserved)")) +
  facet_grid(Chr ~ ., scales = "free_x", space = "free_x") +
  geom_hline(yintercept = 0, color = "black", size = 0.2) +
  scale_x_continuous(labels = label_number(scale = 1, suffix = " Mb"), expand = c(0, 0)) +
  theme_bw() +
  theme(
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95"),
    strip.text = element_text(face = "bold"),
    legend.position = "top",
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black")
  ) +
  labs(x = "Genomic Position (Mb)", 
       y = "Conservation Difference (Consdiff)",
       title = "Genome-wide Conservation Difference Profile")

ggsave("Consdiff_Visualization_2.pdf", p, width = 4, height = 7)

# ==============================================================================
# 第二部分：扫描连续负值区域
# ==============================================================================
fout<-c()
franges<-c()
Chrs<-consdata$Chr %>% unique(.)
for(j in 1:length(Chrs))
{
    temconsdata<-consdata[consdata$Chr==Chrs[j],]
    lines<-0
    out<-0
    ranges<-matrix("",1,5)
    outranges<-matrix("",1,5)
    for(i in 1:dim(temconsdata)[1])
    {
        if(temconsdata[i,5] > 0)
        {
            lines <- 0
            ranges<-matrix("",1,5)
        }else{
            lines <- lines + 1
            ranges<-rbind(ranges,as.matrix(temconsdata[i,]))
        }
        out<-max(out,lines)
        if(dim(ranges)[1] > nrow(outranges))
        {
            outranges<-ranges
        }
    }
    fout<-c(fout,out)
    franges<-rbind(franges,outranges)
}

# ==============================================================================
# 第三部分：GO/KEGG 富集（审稿人要求的增加 Background Universe）
# ==============================================================================
# 读入正确的 anno_info.txt
anno_info <- read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/anno_info.txt", header=T)

# 提取目标基因
genes <- readLines("old_115_genes.txt")
genes <- na.omit(unique(genes))

# 读入 eggNOG 注释
emapper <- read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Emapper/emapper_Anno.emapper.annotations", sep = "\t", skip = 4, header = TRUE)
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

# --- 核心改进：直接从 anno_info 定义全基因组背景集，无需额外包 ---
assessable_genes <- unique(na.omit(anno_info[,1]))
go_universe <- intersect(assessable_genes, unique(go_anno$GeneID))
ko_universe <- unique(ko_anno$KO[ko_anno$GeneID %in% assessable_genes])

run_go_enrich <- function(genes, universe_genes) {
  enricher(gene = genes,
           universe = universe_genes, # 加上背景集参数
           TERM2GENE = go_anno[, c("GO", "GeneID")],
           TERM2NAME = goterms,
           pvalueCutoff = 0.05,
           pAdjustMethod = "BH")
}

run_kegg_enrich <- function(genes, universe_kos) {
  gene_ko <- ko_anno$KO[ko_anno$GeneID %in% genes]
  enrichKEGG(gene = gene_ko,
             universe = universe_kos, # 加上背景集参数
             organism = "ko",
             keyType = "kegg",
             pvalueCutoff = 0.05)
}
GOterm <- run_go_enrich(genes, go_universe)
write.csv(GOterm@result, "uncons_gene_GO_2.csv")

KEGGterm <- run_kegg_enrich(genes, ko_universe)
write.csv(KEGGterm@result, "uncons_gene_KEGG_2.csv")

# ==============================================================================
# 第四部分：画图与导出（全部为 _2.pdf）
# ==============================================================================
go_df <- GOterm@result

clean_go <- go_df %>%
  filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|GO:", Description, ignore.case = TRUE)) %>%
  arrange(pvalue) %>%
  dplyr::slice(1:15) %>%
  mutate(
    Description = str_wrap(Description, width = 45),
    Description = reorder(Description, -pvalue)
  ) %>% 
  arrange(desc(RichFactor)) %>%
  mutate(Description_Short = fct_inorder(Description))

clean_go$Description <- as.character(clean_go$Description)
clean_go$GeneRatio <- as.numeric(str_extract(clean_go$GeneRatio, "^[0-9]+")) /
  as.numeric(str_extract(clean_go$GeneRatio, "(?<=/)[0-9]+"))
clean_go <- clean_go[order(clean_go$GeneRatio),]
clean_go$Description <- factor(clean_go$Description, levels=unique(clean_go$Description))

p1 <- ggplot(data = clean_go, aes(x = Description, y = GeneRatio, fill = -log10(p.adjust))) +
  geom_point(aes(size = Count), shape = 21, colour = "black") +
  labs(
    x = NULL, 
    y = "GeneRatio", 
    title = "GO Enrichment", 
    fill = bquote("-"~Log[10]~"(p.adjust)"),
    size = "Gene Count"
  ) +
  scale_fill_gradientn(colours = c("#e9d8a6", "#ca6702","#9b2226")) +
  scale_size_continuous(range = c(4, 8)) +
  coord_flip() + 
  theme_bw() + 
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, color = "black", face = "bold"),
    axis.title.y = element_text(size = 20),
    axis.title.x = element_text(size = 10),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 10)
  )
ggsave(p1, filename="GO_Enrichment_2.pdf", width = 7.5, height = 7)

kegg_df <- KEGGterm@result

clean_kegg <- kegg_df %>%
  filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|kegg:", Description, ignore.case = TRUE)) %>%
  arrange(pvalue) %>%
  dplyr::slice(1:15) %>%
  mutate(
    Description = str_wrap(Description, width = 45),
    Description = reorder(Description, -pvalue)
  ) %>% 
  arrange(desc(RichFactor)) %>%
  mutate(Description_Short = fct_inorder(Description))

clean_kegg$Description <- as.character(clean_kegg$Description)
clean_kegg$GeneRatio <- as.numeric(str_extract(clean_kegg$GeneRatio, "^[0-9]+")) /
  as.numeric(str_extract(clean_kegg$GeneRatio, "(?<=/)[0-9]+"))
clean_kegg <- clean_kegg[order(clean_kegg$GeneRatio),]
clean_kegg$Description <- factor(clean_kegg$Description, levels=unique(clean_kegg$Description))

p2 <- ggplot(data = clean_kegg, aes(x = Description, y = GeneRatio, fill = -log10(p.adjust))) +
  geom_point(aes(size = Count), shape = 21, colour = "black") +
  labs(
    x = NULL, 
    y = "GeneRatio", 
    title = "KEGG Enrichment", 
    fill = bquote("-"~Log[10]~"(p.adjust)"),
    size = "Gene Count"
  ) +
  scale_fill_gradientn(colours = c("#e9d8a6", "#ca6702","#9b2226")) +
  scale_size_continuous(range = c(4, 8)) +
  coord_flip() + 
  theme_bw() + 
  theme(
    plot.title = element_text(hjust = 0.5, size = 18, color = "black", face = "bold"),
    axis.title.y = element_text(size = 20),
    axis.title.x = element_text(size = 10),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    legend.title = element_text(size = 10),
    legend.text = element_text(size = 10)
  )
ggsave(p2, filename="KEGG_Enrichment_2.pdf", width = 7.5, height = 7)

message(">>> 全部顺利完成！生成了带 _2 的新图片与表格！")
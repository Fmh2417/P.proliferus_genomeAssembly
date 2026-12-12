rm(list=ls())
setwd("/path/to/project/genome_adj/17_CAFE/Annotation_7_7spe")
# GO/KEGG数据库构建
# 把这段代码喂给ai，可以重点写一下这个非模式生物功能富集的方法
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
sig_data<-read.table("/path/to/project/genome_adj/17_CAFE/Annotation_7_7spe/k2p/Gamma_family_results.txt")
sig_OG<-sig_data[sig_data[,3]=="y",1]
# 读入原始的count文件
count_data<-read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Orthogroups/Orthogroups.GeneCount.tsv",
                       header=T)
# 减去其他物种，保留7个物种
count_data<-count_data[,-c(9:12)]
# 读入P. proliferus显著的文件
change_data <- read.table(
  "/path/to/project/genome_adj/17_CAFE/Annotation_7_7spe/k2p/Gamma_change.tab",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

Expansion_OG<-change_data[match(sig_OG,change_data[,1]),] %>% .[.[,2] > 0,1:8]
colnames(Expansion_OG)<-sapply(colnames(Expansion_OG),function(x){unlist(strsplit(x,split="<"))[1] })
plot_mtx<-Expansion_OG
rownames(plot_mtx)<-plot_mtx[,1]
plot_mtx<-plot_mtx[,-1]

# 提取top
other_cols <- setdiff(colnames(plot_mtx), "Paragonimus_proliferus")
plot_mtx$PPRO_specificity <- plot_mtx[["Paragonimus_proliferus"]] - rowMeans(plot_mtx[, other_cols, drop = FALSE])

top_mtx <- plot_mtx[order(plot_mtx$PPRO_specificity, decreasing = TRUE), ]
top_mtx <- top_mtx[1:40,]
top_plot <- top_mtx[,-8]


match(c("OG0000005","OG0000009","OG0000020"),rownames(top_mtx) )
match(c("OG0000005","OG0000009","OG0000020"),rownames(top_plot) )



desired_order <- c(
  "Fasciola_hepatica",
  "Clonorchis_sinensis",
  "Paragonimus_heterotremus",
  "Paragonimus_kellicotti",
  "Paragonimus_proliferus",
  "Paragonimus_skrjabini_miyazakii",
  "Paragonimus_westermani"
)

top_plot <- top_plot[, desired_order]


library(pheatmap)
my_colors <- colorRampPalette(c("#4575b4", "#f7f7f7", "#d73027"))(100)

anno_col <- data.frame(
  Group = c("Hepatobiliary fluke", "Hepatobiliary fluke","Lung fluke", "Lung fluke", "Lung fluke", "Lung fluke", "Lung fluke")
)
rownames(anno_col) <- colnames(top_plot)
# 定义注释颜色
ann_colors = list(
  Group = c("Hepatobiliary fluke" = "#4f6d7a", "Lung fluke" = "#d62828")
)

p <- pheatmap(top_plot, 
         scale = "row",               # 按行标准化，突出扩张强度
         cluster_cols = FALSE,         # 对物种进行聚类
         cluster_rows = TRUE,         # 对基因家族进行聚类
         color = my_colors,           # 使用自定义色阶
         annotation_col = anno_col,   # 增加顶部物种分类条
         annotation_colors = ann_colors,
         border_color = "white",      # 格子间距设为白色，更清爽
         cellwidth = 30,              # 手动控制格子宽度
         cellheight = 12,             # 手动控制格子高度
         #display_numbers = TRUE,      # 重要：在格子里显示原始拷贝数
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
ggsave("Expansion_Heatmap_Pro_top.pdf", p, width = 7, height = 10)

#########__________________对扩张的基因家族进行功能分析
group<-read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Orthogroups/Orthogroups.tsv",
                    sep="\t",fill=T,header=T)
genes<-sapply(group[match(rownames(plot_mtx),group[,1]),6],function(x) { unlist(strsplit(x,split=", ")) } ) %>% unlist(.) %>% as.character(.)
write.table(genes,"/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs/gene_family/Ex_genes.txt",quote=F,sep="\t",row.names=F,col.names=F)
genes<-read.table("/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs/gene_family/Ex_genes.txt")
conuts<-readRDS("/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs/counts_exp.rds")
group_OGs<-group[which(group[,2]!=""),c(1,6)]
keep_genes <- rowSums(counts > 0) > 0
expressed_genes <- rownames(counts)[rowSums(counts > 0) > 0]
head(group_OGs)
# library(stringr)
# library(tidyverse)   # 推荐使用，代码更简洁

# group_OGs_new <- group_OGs %>%
#   mutate(
#     all_genes = strsplit(Paragonimus_proliferus, ", ?"),
#     n_total = lengths(all_genes),
#     expressed = lapply(all_genes, intersect, expressed_genes),
#     expressed_genes = sapply(expressed, function(x) paste(x, collapse = ", ")),
#     n_expressed = lengths(expressed),
#     expressed_pct = paste0(n_expressed, "/", n_total)
#   ) %>%
#   select(Orthogroup, Paragonimus_proliferus, expressed_genes, expressed_pct,n_expressed,n_total) %>%
#   arrange(desc(n_expressed / n_total))

# length(group_OGs_new$n_expressed[group_OGs_new$n_expressed!=0])
# # [1] 5882
# # 0G0000009 0G0000020, 0G0000005
# group_OGs_new[match(c("OG0000009","OG0000020", "OG0000005"),group_OGs_new[,1]),]
# #      Orthogroup  expressed_pct n_expressed n_total
# # 5341  OG0000009  34/37          34      37
# # 5381  OG0000020  11/14          11      14
# # 5363  OG0000005  23/28          23      28
# write.csv(group_OGs_new,file="/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs/group_OGs.csv")

# library(dplyr)
# library(ggplot2)
# target_ogs <- c("OG0000009", "OG0000020", "OG0000005")
# og_genes <- group_OGs %>%
#   filter(Orthogroup %in% target_ogs) %>%
#   mutate(
#     genes = strsplit(Paragonimus_proliferus, ",[[:space:]]*")
#   ) %>%
#   select(Orthogroup, genes) %>%
#   deframe()

# mean_expr_long <- lapply(names(og_genes), function(og) {
#   genes_in_og <- intersect(og_genes[[og]], rownames(counts))
#   if (length(genes_in_og) == 0) return(NULL)
  
#   data.frame(
#     sample     = colnames(counts),
#     mean_expr  = colMeans(counts[genes_in_og, , drop = FALSE]),
#     Orthogroup = og,
#     stringsAsFactors = FALSE
#   )
# }) %>% bind_rows()
# mean_expr_long <- mean_expr_long %>%
#   mutate(
#     stage = NA_character_,
#     stage = if_else(grepl("metacercarie", sample, ignore.case = TRUE), "Metacercariae", stage),
#     stage = if_else(grepl("worm_14d",     sample, ignore.case = TRUE), "Worm_14d",     stage),
#     stage = if_else(grepl("worm_28d",     sample, ignore.case = TRUE), "Worm_28d",     stage),
#     stage = if_else(grepl("Adult",        sample, ignore.case = TRUE), "Adult",        stage)
#   ) %>%
#   mutate(
#     stage = factor(stage, levels = c("Metacercariae", "Worm_14d", "Worm_28d", "Adult"))
#   )
# mean_expr <- mean_expr_long %>%
#   group_by(Orthogroup, stage) %>%
#   summarise(mean_expr = mean(mean_expr, na.rm = TRUE), .groups = "drop") %>%
#   filter(!is.na(stage))

# p<-ggplot(mean_expr, aes(x = stage, y = mean_expr, color = Orthogroup, group = Orthogroup)) +
#   geom_line(linewidth = 1) +
#   geom_point(size = 2.5) +
#   scale_color_brewer(palette = "Set1") +
#   labs(
#     title    = "Mean expression of selected Orthogroups across stages",
#     x        = "Developmental stage",
#     y        = "Mean raw counts",
#     color    = "Orthogroup"
#   ) +
#   theme_minimal(base_size = 14) +
#   theme(
#     axis.text.x = element_text(angle = 30, hjust = 1),
#     legend.position = "top"
#   )
# ggsave(p,file="/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs/Fold_line.pdf")



KEGGterm<-run_kegg_enrich(genes)
write.csv(as.data.frame(KEGGterm),"KEGGterm.csv")
KEGG_plot <- dotplot(KEGGterm, showCategory = 10) + 
  ggtitle("KEGG Pathway Enrichment (Top 10)") +
  theme_bw()
ggsave(KEGG_plot,filename="KEGG_top10.pdf")

GOterm<-run_go_enrich(genes[,1])
write.csv(as.data.frame(GOterm),"GOterm.csv")
go_df<-GOterm@result

# clean_go <- go_df %>%
#   filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|GO:", Description, ignore.case = TRUE)) %>%
#   arrange(pvalue) %>% # 按显著性排序
#   dplyr::slice(1:15) %>%    # 取清洗后的前10名
#   mutate(
#     # 自动换行，防止描述太长挤占画布
#     Description = str_wrap(Description, width = 45),
#     # 锁定排序顺序：按 p 值从显著到不显著排列
#     Description = reorder(Description, -pvalue)
#   ) %>% 
#   arrange(desc(RichFactor)) %>%
#   mutate(Description_Short = fct_inorder(Description))

# clean_go$Description<-as.character(clean_go$Description)
# clean_go$GeneRatio <- as.numeric(str_extract(clean_go$GeneRatio, "^[0-9]+")) /
#   as.numeric(str_extract(clean_go$GeneRatio, "(?<=/)[0-9]+"))
# clean_go<-clean_go[order(clean_go$GeneRatio),]
# clean_go$Description<-factor(clean_go$Description,levels=unique(clean_go$Description))

selected_go <- c(
  "cysteine-type endopeptidase activity",
  "peptidase activity",
  "endopeptidase activity",
  "protein catabolic process",
  "proteolysis involved in protein catabolic process",
  "lysosome",
  "lysosomal lumen",
  "endolysosome lumen",
  "extracellular space",
  "extracellular matrix",
  "collagen catabolic process",
  "endosome lumen",
  "cysteine-type peptidase activity"
)

clean_go<-go_df[match(selected_go,go_df$Description),]
clean_go$GeneRatio <- sapply(clean_go$GeneRatio,function(x){
  a<-unlist(strsplit(x,split="\\/"))[1] %>% as.numeric(.)
  b<-unlist(strsplit(x,split="\\/"))[2] %>% as.numeric(.)
  a/b
})
clean_go<-clean_go[order(clean_go$GeneRatio),]
clean_go$Description <- str_wrap(clean_go$Description, width = 30)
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

#########__________________找出关键扩张的基因家族,且需要在基因组上面连续排列的
filter_gene<-clean_go$geneID %>% sapply(.,function(x){unlist(strsplit(x,split="\\/")) }) %>% unlist %>% as.character(.) %>% unique(.)
gene_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/anno_info.txt")
gff<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.gff3", header = FALSE, comment.char = "#")
fog<-c()
for(i in 1:length(filter_gene))
{
  fog<-c(fog,group[grep(filter_gene[i],group[,6]),1])
}
fog<-unique(fog)

fog_out<-c()
for(i in 1:length(fog))
{
  tem_str<-group[match(fog[i],group[,1]),6] %>% strsplit(.,split=", ") %>% unlist(.)
  tem_data<-matrix("",length(tem_str),3)
  tem_data[,1]<-fog[i]
  tem_data[,2]<-tem_str
  tem_data[,3]<-"N"
  fog_out<-rbind(fog_out,tem_data)
}
fog_out[match(filter_gene,fog_out[,2]),3]="Y"
filter_gene<-fog_out[,2]
gff<-gff[gff[,3]=="gene",]


gff$ID<-sapply(gff[,9],function(x){ unlist(strsplit(x,split=";"))[1] %>% gsub("ID=","",.) %>% 
                gsub("gene_","",.)})
gff$rank<-1:dim(gff)[1]

filtergff<-gff[match(gene_info[match(filter_gene,gene_info[,5]),5],gff$ID),c(1:5,10,11)]
chrs<-unique(filtergff[,1])
gff_sort<-c()
for(i in 1:length(chrs))
{
    tem<-filtergff[chrs[i]==filtergff[,1],]
    gff_sort<-rbind(gff_sort,tem[order(tem[,7]),])
}
gff_sort$old_ID<-gene_info[match(gff_sort[,6],gene_info[,5]),1]

gff_sort$OG<-""
for(i in 1:dim(gff_sort)[1])
{
    gff_sort[i,9]<-group[grep(gff_sort[i,6],group$Paragonimus_proliferus)[1],1]
}
write.csv(gff_sort,"gff_sort2.csv")
# 结果表明，OG0000009在CHr1上面有一段超长的连续簇
# 其他的比如OG0000020,OG0000196,OG0000005同样值得关注
# 接下来对这些同源对的注释进行查看
OGs<-c("OG0000009","OG0000020","OG0000196","OG0000005")
OGs_out<-c()
for(i in 1:length(OGs))
{
  tem_data<-matrix("",length(which(OGs[i]==gff_sort$OG)),3)
  tem_data[,1]<-OGs[i]
  tem_data[,2]<-gff_sort[which(OGs[i]==gff_sort$OG),"ID"]
  tem_data[,3]<-gene_info[match(gff_sort[which(OGs[i]==gff_sort$OG),"ID"],gene_info[,5]),3]
  OGs_out<-rbind(OGs_out,tem_data)
}
write.csv(OGs_out,"OGs_out.csv")

# 基因家族纯化
OGs_out <- as.data.frame(OGs_out, stringsAsFactors = FALSE)
colnames(OGs_out) <- c("OG", "GeneID", "Annotation")

target_ogs <- c("OG0000009","OG0000005")
target_genes <- OGs_out %>%
  filter(OG %in% target_ogs)
write.table(target_genes$GeneID,"05_09_ID.txt",row.names=F,col.names=F,quote=F,sep="\t")
# 通过表达量、分泌蛋白和MEROPS去筛选
# 表达量
conuts<-readRDS("/path/to/project/genome_adj/16_DiffGenes/Version_7_IDs/counts_exp.rds")
expressed_genes <- rownames(conuts)[rowSums(conuts) > 0]
colnames(target_genes)
target_genes$has_exp<-"N"
target_genes[which(!is.na(match(target_genes[,2],expressed_genes))),"has_exp"]<-"Y"
# 分泌蛋白
ES_protein<-read.delim("/path/to/project/genome_adj/19_host/ES_protein.txt",head=F)
target_genes$has_ES<-"N"
target_genes[which(!is.na(match(target_genes[,2],ES_protein[,1]))),"has_ES"]<-"Y"
# MEROPS注释
MEROPS_data<-read.delim("/path/to/project/genome_adj/19_host/MEROPS/05_09.tab",header=F)
#MEROPS_data[,11]<=1e-5 # 均小于1e-5
target_genes$has_MEROPS<-"N"
target_genes[which(!is.na(match(target_genes[,2],MEROPS_data[,1]))),"has_MEROPS"]<-"Y"
table(target_genes$has_MEROPS)
target_genes$MEROPS_ID<-""
target_genes[which(!is.na(match(target_genes[,2],MEROPS_data[,1]))),"MEROPS_ID"]<-MEROPS_data[match(target_genes[,2],MEROPS_data[,1]) %>% .[!is.na(.)],2]

MEROPS_anno<-read.csv("/path/to/project/genome_adj/19_host/MEROPS/MEROPS_GenesAnno.csv")
target_genes$MEROPS_Anno<-""
target_genes[which(!is.na(match(target_genes[,"MEROPS_ID"],MEROPS_anno[,1]))),"MEROPS_Anno"]<-MEROPS_anno[match(target_genes[,"MEROPS_ID"],MEROPS_anno[,1]) %>% .[!is.na(.)],2]
write.csv(target_genes,"target_genes.csv",row.names=F)

table(target_genes[target_genes$OG=="OG0000009","MEROPS_Anno"])
table(target_genes[target_genes$OG=="OG0000005","MEROPS_Anno"])


# ipr <- read.delim(
#   "/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Interpro/interpro_results.tsv",
#   header = FALSE,
#   stringsAsFactors = FALSE,
#   quote = ""
# )

# ipr[,1]<-gene_info[match(ipr[,1],gene_info[,1]),5]
# colnames(ipr) <- c(
#   "ProteinID", "MD5", "Length", "Analysis", "SignatureAccession",
#   "SignatureDescription", "Start", "End", "Score", "Status",
#   "Date", "InterProAccession", "InterProDescription", "GO", "Pathway"
# )
# ipr_target <- ipr %>%
#   filter(ProteinID %in% target_genes$GeneID)

# ipr_target <- ipr_target %>%
#   mutate(
#     DomainText = paste(
#       Analysis,
#       SignatureDescription,
#       InterProDescription,
#       SignatureAccession,
#       InterProAccession,
#       sep = " | "
#     )
#   )

# member_domain_summary <- target_genes %>%
#   left_join(ipr_target, by = c("GeneID" = "ProteinID")) %>%
#   group_by(OG, GeneID, Annotation) %>%
#   summarise(
#     Domains = paste(unique(na.omit(DomainText)), collapse = " || "),
#     .groups = "drop"
#   )

# core_patterns <- c(
#   "cathepsin",
#   "peptidase c1",
#   "cysteine peptidase",
#   "cysteine protease",
#   "papain"
# )

# exclude_patterns <- c(
#   "cystatin",
#   "transporter",
#   "phosphatase",
#   "transpos",
#   "polymerase",
#   "rab",
#   "wd repeat",
#   "armadillo",
#   "adenylate kinase",
#   "ttll",
#   "kunitz"
# )

# member_domain_summary <- member_domain_summary %>%
#   mutate(
#     all_text = str_to_lower(paste(Annotation, Domains, sep = " || ")),
#     has_core = str_detect(all_text, str_c(core_patterns, collapse = "|")),
#     has_exclude = str_detect(all_text, str_c(exclude_patterns, collapse = "|")),
#     is_hypo = str_detect(all_text, "hypothetical|uncharacterized"),
    
#     UseClass = case_when(
#       has_core & !has_exclude ~ "usable_core",
#       has_core & has_exclude ~ "uncertain_mixed",
#       !has_core & has_exclude ~ "exclude",
#       is_hypo & has_core ~ "usable_core",
#       is_hypo & !has_core ~ "uncertain",
#       TRUE ~ "uncertain"
#     )
#   ) %>%
#   arrange(OG, UseClass, GeneID)

# usable_core_members <- member_domain_summary %>%
#   filter(UseClass == "usable_core")

# uncertain_members <- member_domain_summary %>%
#   filter(UseClass %in% c("uncertain", "uncertain_mixed"))

# exclude_members <- member_domain_summary %>%
#   filter(UseClass == "exclude")

# write.csv(usable_core_members,"usable_core_members.csv")
# write.csv(uncertain_members,"uncertain_members.csv")
# write.csv(exclude_members,"exclude_members.csv")

# out<-as.data.frame(usable_core_members)
# out1<-out[out[,1]=="OG0000009",]
# out2<-out[out[,1]=="OG0000020",]
# out3<-out[out[,1]=="OG0000005",]

# write.table(  out1,"OG0000009_Genes.tsv",sep = "\t", quote = FALSE, row.names = FALSE)
# write.table(  out2,"OG0000020_Genes.tsv",sep = "\t", quote = FALSE, row.names = FALSE)

# 提取对应的蛋白做系统发育树
# 读入 Orthogroups.tsv
library(dplyr)
og <- read.delim(
  "/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Orthogroups/Orthogroups.tsv",
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
) %>% as.data.frame(.)

# 只保留你关心的 7 个物种
og_sub <- og[,1:8] %>%
  filter(Orthogroup %in% c("OG0000009", "OG0000020","OG0000005"))
og_sub<-og_sub[,-match("Paragonimus_proliferus",colnames(og_sub))]

for(i in 1:dim(og_sub)[1])
{
  tem_data<-og_sub[i,]
  for(j in 2 :dim(tem_data)[2])
  {
    dir.create(og_sub[i,1])
    write.table(unlist(strsplit(tem_data[i,j],split=", ")),
    paste0(og_sub[i,1],"/",colnames(og_sub)[j],".txt"),quote=F,col.names=F,row.names=F)

    write.table(out[out[,1]==og_sub[i,1],2],
    paste0(og_sub[i,1],"/Paragonimus_proliferus.txt"),quote=F,col.names=F,row.names=F)
  }
}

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
# 请确保文件名正确，且路径在当前目录下
df_raw <- read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Orthogroups/Orthogroups.GeneCount.tsv", header=T, sep="\t", check.names = F)
# 读入CAFE的显著性结果的文件
sig_data<-read.table("/path/to/project/genome_adj/17_CAFE/Annotation_7_10spe/k2p/Gamma_family_results.txt")
sig_OG<-sig_data[sig_data[,3]=="y",1]
df_raw<-df_raw[match(sig_OG,df_raw[,1]),]
rownames(df_raw)<-NULL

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
  if (x == "1111111111") return("#86bacfff")          # 核心共有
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
        numbers_gp = gpar(fontsize = 6, rot = 45)), # 数字稍微旋转防止重叠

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







#data<-read.table("k2p/PPRO_REAL_expansion.txt",header=T)
# data<-data[,1:7]
# loc<-c()
# for(i in 1:dim(data)[1])
# {
#     if(data[i,4] == max(data[i,2:7]))
#     {
#         loc<-c(loc,i)
#     }
# }

# group<-read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5_fasttree/Results_Feb09/Orthogroups/Orthogroups.tsv",
#                     sep="\t",fill=T,header=T)

# genes<-sapply(group[match(data[loc,1],group[,1]),6],function(x) { unlist(strsplit(x,split=", ")) } ) %>% unlist(.) %>% as.character(.)


# KEGGterm<-run_kegg_enrich(genes)
# write.csv(as.data.frame(KEGGterm),"KEGGterm.csv")
# KEGG_plot <- dotplot(KEGGterm, showCategory = 10) + 
#   ggtitle("KEGG Pathway Enrichment (Top 10)") +
#   theme_bw()
# ggsave(KEGG_plot,filename="KEGG_top10.pdf")

# GOterm<-run_go_enrich(genes)
# write.csv(as.data.frame(GOterm),"GOterm.csv")

# go_df<-GOterm@result

# clean_go <- go_df %>%
#   filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|GO:", Description, ignore.case = TRUE)) %>%
#   arrange(pvalue) %>% # 按显著性排序
#   dplyr::slice(1:15) %>%    # 取清洗后的前10名
#   mutate(
#     # 自动换行，防止描述太长挤占画布
#     Description = str_wrap(Description, width = 45),
#     # 锁定排序顺序：按 p 值从显著到不显著排列
#     Description = reorder(Description, -pvalue)
#   ) %>% 
#   arrange(desc(RichFactor)) %>%
#   mutate(Description_Short = fct_inorder(Description))

# clean_go$Description<-as.character(clean_go$Description)


# clean_go$GeneRatio <- as.numeric(str_extract(clean_go$GeneRatio, "^[0-9]+")) /
#   as.numeric(str_extract(clean_go$GeneRatio, "(?<=/)[0-9]+"))
# clean_go<-clean_go[order(clean_go$GeneRatio),]
# clean_go$Description<-factor(clean_go$Description,levels=unique(clean_go$Description))
# # GO_plot <- dotplot(go_df, showCategory = 10) + 
# #   ggtitle("GO Pathway Enrichment") +
# #   theme_bw()
# # ggsave("GO_Top15_Natural.pdf", GO_plot, width = 9, height = 7)
# p_advanced<-ggplot(data = clean_go, aes(x = Description, y = GeneRatio, fill = -log10(p.adjust))) +
#   geom_point(aes(size = Count), shape = 21, colour = "black") + # 绘制散点
#   labs(
#     x = NULL, 
#     y = "GeneRatio", 
#     title = "GO Enrichment", 
#     fill = bquote("-"~Log[10]~"(p.adjust)"),
#     size = "Gene Count"
#   ) +
#   scale_fill_gradientn(colours = c("#e9d8a6", "#ca6702","#9b2226")) + # 更改配色
#   scale_size_continuous(range = c(4, 8)) +#散点大小范围                  
#   coord_flip() + 
#   theme_bw() + 
#   theme(
#     plot.title = element_text(hjust = 0.5, size = 18, color = "black", face = "bold"), # 标题颜色和样式
#     axis.title.y = element_text(size = 20), # y轴标题颜色
#     axis.title.x = element_text(size = 10), # x轴标题颜色
#     axis.text.x = element_text(size = 12), # x轴标签颜色
#     axis.text.y = element_text(size = 12), # y轴标签颜色
#     legend.title = element_text(size = 10), # 图例标题颜色
#     legend.text = element_text(size = 10) # 图例标签颜色
#   )

# ggsave(p_advanced,filename="GO_Enrichment_Bubble_Advanced.pdf", width = 7, height = 7)


# # 绘制拷贝热图
# library(tidyverse)




# target_ogs <- group %>%
#   dplyr::select(Orthogroup, Paragonimus_proliferus) %>%
#   # 将 PPRO 列按逗号和空格拆分
#   separate_rows(Paragonimus_proliferus, sep = ", ") %>%
#   # 匹配你手头的 genes 列表
#   filter(Paragonimus_proliferus %in% genes) %>%
#   # 提取唯一的 OG ID
#   pull(Orthogroup) %>%
#   unique()

# gene_counts <- read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5_fasttree/Results_Feb09/Orthogroups/Orthogroups.GeneCount.tsv", header = T, sep = "\t", check.names = F)
# gene_counts<-gene_counts[,1:7]

# expanded_counts <- gene_counts %>%
#   filter(Orthogroup %in% target_ogs)

# plot_mtx <- expanded_counts %>%
#   column_to_rownames("Orthogroup") %>%
#   as.matrix()

# library(pheatmap)
# library(RColorBrewer)

# # 1. 定义极其专业的配色方案 (深蓝-白-深红，学术界经典)
# my_colors <- colorRampPalette(c("#4575b4", "#f7f7f7", "#d73027"))(100)

# # 2. 准备列注释（物种分类：将肺吸虫和肝吸虫区分开）
# # 这一步能让审稿人一眼看出演化分组
# # anno_col <- data.frame(
# #   Group = c("Liver fluke", "Lung fluke", "Lung fluke", "Lung fluke", "Lung fluke", "Lung fluke")
# # )
# # rownames(anno_col) <- colnames(plot_mtx)
# # # 定义注释颜色
# # ann_colors = list(
# #   Group = c("Liver fluke" = "#4f6d7a", "Lung fluke" = "#d62828")
# # )
# library(pheatmap)
# p <- pheatmap(plot_mtx, 
#          scale = "row",               # 按行标准化，突出扩张强度
#          cluster_cols = TRUE,         # 对物种进行聚类
#          cluster_rows = TRUE,         # 对基因家族进行聚类
#          color = my_colors,           # 使用自定义色阶
#          #annotation_col = anno_col,   # 增加顶部物种分类条
#          #annotation_colors = ann_colors,
#          border_color = "white",      # 格子间距设为白色，更清爽
#          cellwidth = 30,              # 手动控制格子宽度
#          cellheight = 12,             # 手动控制格子高度
#          display_numbers = TRUE,      # 重要：在格子里显示原始拷贝数
#          number_color = "black",      # 数字颜色
#          fontsize_number = 7,         # 数字大小
#          fontsize_row = 9,            # 基因名大小
#          fontsize_col = 10,           # 物种名大小
#          angle_col = 45,              # 物种名旋转45度
#          main = "Lineage-specific Expansion of Gene Families",
#          treeheight_row = 30,         # 缩小左侧聚类树高度
#          treeheight_col = 20          # 缩小顶部聚类树高度
# )

# # 保存为高质量 PDF
# ggsave("Expansion_Heatmap_Pro.pdf", p, width = 18, height = 30)



# plot_mtx_t <- t(plot_mtx)

# # --- 2. 准备行注释（现在的行是物种） ---
# anno_row <- data.frame(
#   Habitat = c("Liver", "Lung", "Lung", "Lung", "Lung", "Lung")
# )
# rownames(anno_row) <- rownames(plot_mtx_t)

# # 定义注释颜色
# ann_colors = list(
#   Habitat = c("Liver" = "#4f6d7a", "Lung" = "#d62828")
# )

# # --- 3. 绘制横向高级热图 ---
# # 建议通过调整 pdf 的 width 使其横向拉长
# pdf("Expansion_Heatmap_Horizontal.pdf", width = 13, height = 3.5)

# pheatmap(plot_mtx_t, 
#          scale = "column",            # 注意：转置后要按列(原本的行)标准化
#          cluster_cols = TRUE,         # 对基因家族进行聚类
#          cluster_rows = FALSE,        # 物种可以按你指定的顺序排，不一定要聚类
#          color = colorRampPalette(c("#4575b4", "#f7f7f7", "#d73027"))(100),
#          annotation_row = anno_row,   # 注释现在移到了左侧(行)
#          annotation_colors = ann_colors,
#          border_color = "white",
#          display_numbers = TRUE,      # 显示原始拷贝数
#          number_color = "black",
#          fontsize_number = 7,
#          fontsize_row = 10,           # 物种名大小
#          fontsize_col = 8,            # 基因家族名大小
#          angle_col = 90,              # 基因名垂直显示，防止重叠
#          main = "Expanded Gene Families",
#          labels_row = as.expression(lapply(rownames(plot_mtx_t), function(x) bquote(italic(.(x))))) # 物种名强制斜体
# )

# dev.off()

# # 图E
# filter_gene<-clean_go$geneID %>% sapply(.,function(x){unlist(strsplit(x,split="\\/")) }) %>% unlist %>% as.character(.) %>% unique(.)
# gene_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/anno_info.txt")
# gff<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Paragonimus_proliferus.sort.gff3", header = FALSE, comment.char = "#")
# gff<-gff[gff[,3]=="gene",]
# gff$ID<-sapply(gff[,9],function(x){ unlist(strsplit(x,split=";"))[1] %>% gsub("ID=","",.) %>% 
#                 gsub("gene_","",.)})
# gff$rank<-1:dim(gff)[1]

# filtergff<-gff[match(gene_info[match(filter_gene,gene_info[,1]),5],gff$ID),c(1:5,10,11)]
# chrs<-unique(filtergff[,1])
# gff_sort<-c()
# for(i in 1:length(chrs))
# {
#     tem<-filtergff[chrs[i]==filtergff[,1],]
#     gff_sort<-rbind(gff_sort,tem[order(tem[,7]),])
# }
# gff_sort$old_ID<-gene_info[match(gff_sort[,6],gene_info[,5]),1]

# gff_sort$OG<-""
# for(i in 1:dim(gff_sort))
# {
#     gff_sort[i,9]<-group[grep(gff_sort[i,8],group$Paragonimus_proliferus)[1],1]
# }
# write.csv(gff_sort,"gff_sort.csv")

# # 图A 进化树绘制
# library(ggtree)
# tree <- read.tree("ultrametric_tree_for_cafe.txt")

# cafe_data <- data.frame(
#   label = c("Clonorchis_sinensis", "Paragonimus_heterotremus", 
#             "Paragonimus_proliferus", "Paragonimus_skrjabini_miyazakii", 
#             "Paragonimus_kellicotti", "Paragonimus_westermani"),
#   change = c("+1097/-0", "+799/-436", "+389/-2925", "+516/-251", "+1002/-997", "+953/-933") # 举例，按你实际的填
# )

# # 4. 绘图
# p <- ggtree(tree) + 
#   geom_tiplab(as_italic = TRUE, size = 4, offset = 2) + # 物种名斜体，并向右偏移一点
#   xlim(0, 150) + # 调大 x 轴范围，防止名字被切掉
#   geom_treescale(x=0, y=0.5, width=10, label="10 units") # 增加比例尺

# # 5. 在末端分支标注 CAFE 数值（初稿最快的方法）
# # 利用 geom_text2 自动在末端标注
# p_final <- p %<+% cafe_data + 
#   geom_text2(aes(label = change), 
#              hjust = -0.1,  # 数值靠左一点
#              color = "red", # 扩张通常用红色，你可以后期在 PS 改
#              size = 3.5)

# # 6. 保存 PDF
# ggsave("Figure2A_Phylogeny_Initial.pdf", p_final, width = 8, height = 5)

# library(ggtree)
# library(ggplot2)

# # 假设 tree 是你的树对象，df_cafe 是包含 +/-(change) 的数据框
# p <- ggtree(tree, size=1) + 
#   # 1. 肺吸虫属背景高亮 (假设节点 8 是肺吸虫祖先)
#   geom_hilight(node=8, fill="steelblue", alpha=0.1) + 
#   # 2. 物种名斜体，并向右偏移
#   geom_tiplab(as_italic=TRUE, size=4, offset=5) +
#   # 3. 调整 X 轴范围给文字留空间
#   xlim(0, 180) 

# # 4. 在分支末端加不同颜色的数字
# p <- p + geom_text2(aes(label=gsub("/.*", "", change)), # 只提取 +数字
#                     hjust=1.2, vjust=-0.5, color="red", size=3) +
#          geom_text2(aes(label=gsub(".*/", "", change)), # 只提取 -数字
#                     hjust=1.2, vjust=1.5, color="blue", size=3)
# ggsave("Figure2A_Phylogeny_Initial.pdf", p, width = 8, height = 5)

# # 图3A

# library(UpSetR)
# library(tidyverse)
# library(ComplexHeatmap)
# library(dplyr)
# library(tibble)
# library(tidyr)
# library(ComplexHeatmap)
# library(tidyverse)
# # --- 第一步：读取数据 ---
# # 请确保文件名正确，且路径在当前目录下
# df_raw <- read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out3/Results_Dec22/Orthogroups/Orthogroups.GeneCount.tsv", header=T, sep="\t", check.names = F)
# df <- df_raw %>% 
#   dplyr::select(-Total) %>% 
#   column_to_rownames("Orthogroup")
# df_binary <- as.data.frame(ifelse(df > 0, 1, 0))
# species_list <- colnames(df_binary)

# # --- 1. 准备数据 ---
# # 假设 df_binary 是你的 0/1 矩阵，行名为 OG，列名为物种
# m = make_comb_mat(df_binary)

# # --- 2. 计算排序顺序 ---
# # 计算每个物种的基因家族总数并降序排列行 (Set Size)
# s_order = order(set_size(m), decreasing = TRUE)
# species_order <- c("Paragonimus_proliferus",
#                    "Paragonimus_skrjabini_miyazakii", 
#                    "Paragonimus_heterotremus", 
#                    "Paragonimus_westermani", 
#                    "Paragonimus_kellicotti", 
#                    "Clonorchis_sinensis",
#                    )
# # 计算每个组合的大小并降序排列列 (Intersection Size)
# # 如果你想让最左边是 4368 那个大柱子，就按降序排
# c_order = order(comb_size(m), decreasing = TRUE)

# # --- 3. 定义颜色逻辑 ---
# # 注意：即使排序变了，comb_name(m) 的位码顺序依然对应最初生成矩阵时的列顺序
# all_combs = comb_name(m)
# bar_colors = sapply(all_combs, function(x) {
#   if (x == "111111") return("#86bacfff")          # 核心共有
#   if (x == "111110") return("#f33607ff")          # 肺吸虫属共有
#   if (x == "100000") return("#2a9d8f")          # PPRO特有
#   return("black")                           # 其他背景色调淡一点，更显高级
# })

# # --- 4. 绘图 ---
# pdf("UpSet_Final_Professional.pdf", width = 12, height = 6)

# ht = UpSet(m, 
#     # A. 排序设置
#     set_order = species_order, 
#     comb_order = c_order,
    
#     # B. 上方柱状图设置 (调整高度比例)
#     top_annotation = upset_top_annotation(m, 
#         height = unit(10, "cm"),         # 显著增加上方柱子高度
#         gp = gpar(fill = bar_colors, col = bar_colors),
#         add_numbers = TRUE,
#         numbers_gp = gpar(fontsize = 8, rot = 45)), # 数字稍微旋转防止重叠

#         row_names_side = "left",             # 物种名字放到点阵左边

#     # C. 左侧 Set Size 设置 (移到左边并上色)
#     left_annotation = upset_left_annotation(m, 
#         width = unit(3, "cm"),
#         gp = gpar(fill = "#4f6d7a", border = NA)),
    
    
#     # D. 关闭默认的右侧标注
#     right_annotation = NULL, 
    

#     # E. 文字位置与样式

#     row_names_gp = gpar(
#         fontsize = 9, 
#         fontface = "italic",
#         # 依然保持 PPRO 名字红色
#         col = ifelse(set_name(m) == "Paragonimus_proliferus", "red", "black")
#     ),
    
#     # F. 点阵区域微调
#     pt_size = unit(3.5, "mm"),
#     comb_col = bar_colors
# )

# draw(ht)
# dev.off()


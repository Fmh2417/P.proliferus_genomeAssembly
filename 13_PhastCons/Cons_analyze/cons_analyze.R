rm(list=ls())
library(dplyr)
setwd("/path/to/project/genome_adj/13_PhastCons/Cons_analyze")
chr_locs<-read.table("windows.bed") # 读入坐标
consdata<-chr_locs
consdata$meanCons<-0
colnames(consdata)[1:3] <- c("Chr", "Start", "End")
bed_cons<-read.table("bedCsons.bed",sep="\t",fill=T)
for(i in 1:dim(consdata)[1])
{
  consum<-bed_cons[(bed_cons[,1]==consdata[i,1]) & (bed_cons[,2] > consdata[i,2]) & (bed_cons[,3] <= consdata[i,3]),4] %>% as.numeric(.) %>% sum(.)
  consdata[i,4]<- consum/(consdata[i,3]-consdata[i,2])
  print(i)
}
consdata<-as.data.frame(consdata)
colnames(consdata) <- c("Chr", "Start", "End","meanCons")

consdata$Chr<-gsub("scaffold_","Chr",consdata$Chr)
consdata$Start<-consdata$Start/1000000
consdata$End<-consdata$End/1000000
consdata$Consdiff<-consdata[,4]-mean(consdata[,4])

df<-consdata
df$Chr<-factor(df$Chr,levels =unique(df$Chr))
library(ggplot2)
library(tidyverse)
library(scales) # 用于格式化坐标轴
# 定义颜色：橙色和蓝色
color_palette <- c("Positive" = "#377EB8",  # 蓝色 (Blue)
                   "Negative" = "#FF7F00")  # 橙色 (Orange)

p <- ggplot(df) +
  # 使用 geom_rect 绘制矩形条
  # 逻辑：ymin固定为0，ymax是具体数值；
  # 颜色填充依据 Consdiff 是否大于 0
  geom_rect(aes(xmin = Start, 
                xmax = End, 
                ymin = 0, 
                ymax = Consdiff, 
                fill = ifelse(Consdiff > 0, "Positive", "Negative")),
            alpha = 1) + # alpha=1 不透明
  
  # 设置填充颜色
  scale_fill_manual(values = color_palette, 
                    name = "Cons. Difference",
                    labels = c("Positive" = "> 0 (More Conserved)", 
                               "Negative" = "< 0 (Less Conserved)")) +
  
  # 分面展示：如果你有多个染色体，这行会自动把它们分开画
  facet_grid(Chr ~ ., scales = "free_x", space = "free_x") +
  
  # 添加一条 0 的水平参考线
  geom_hline(yintercept = 0, color = "black", size = 0.2) +
  
  # 美化坐标轴
  scale_x_continuous(labels = label_number(scale = 1, suffix = " Mb"), # 假设你的单位已经是Mb
                     expand = c(0, 0)) + # 去除左右留白
  
  # 美化主题
  theme_bw() +
  theme(
    panel.grid.major = element_blank(), # 去除网格线，让图更像 Track
    panel.grid.minor = element_blank(),
    strip.background = element_rect(fill = "grey95"), # 分面标题背景
    strip.text = element_text(face = "bold"),
    legend.position = "top", # 图例放上面
    axis.text.x = element_text(color = "black"),
    axis.text.y = element_text(color = "black")
  ) +
  
  # 标签
  labs(x = "Genomic Position (Mb)", 
       y = "Conservation Difference (Consdiff)",
       title = "Genome-wide Conservation Difference Profile")

# =======================================================
# 3. 输出图片
# =======================================================
print(p)

# 保存为宽长图，适合展示全基因组
ggsave("Consdiff_Visualization.pdf", p, width = 4, height = 7)


# RIdeogram可视化
library(RIdeogram)
library(tidyverse)










# 计算连续负数最长的区域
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

target_cons <- consdata[consdata$Chr == "Chr_9" & consdata$Start >= 5 & consdata$End <= 26, ]

# 计算重复区域分数 失败，换另一个方案
# chr_locs<-read.table("windows.bed") # 读入坐标
# TE_data<-read.table("/path/to/project/genome_adj/6_Repeat_2/major.fasta.out",fill=T)
# TE_data<-TE_data[-c(1,2),]
# TE_data$type <- TE_data[,11] %>% sapply(.,function(x){ unlist(strsplit(x,split="/"))[1]  })
# DNA_data<- TE_data[!is.na(TE_data$type),c(5,6,7,16)]
# DNAdensity<-chr_locs
# DNAdensity$Density=0
# colnames(DNAdensity) <- c("Chr", "Start", "End","Density")
# DNA_data[,2]<-as.numeric(DNA_data[,2])
# DNA_data[,3]<-as.numeric(DNA_data[,3])
# for(i in 1:dim(DNAdensity)[1])
# {
#   tem_DNA<-DNA_data[(DNAdensity[i,1]==DNA_data[,1]) & (DNA_data[,2] > DNAdensity[i,2]) & (DNA_data[,3] <= DNAdensity[i,3]),]
#   DNAdensity[i,4]<-(sum(tem_DNA[,3]-tem_DNA[,2])+dim(tem_DNA)[1])/(DNAdensity[i,3]-DNAdensity[i,2])
#   print(i)
# }
# DNAdensity$Chr<-gsub("scaffold_","Chr",DNAdensity$Chr)
# DNAdensity$Start<-DNAdensity$Start/1000000
# DNAdensity$End<-DNAdensity$End/1000000
# target_repeat <- DNAdensity[DNAdensity$Chr == "Chr_9" & DNAdensity$Start >= 5 & DNAdensity$End <= 26, ]
# combined_data <- merge(target_cons, target_repeat, by = c("Chr", "Start", "End"))
# res <- cor.test(combined_data$Consdiff, combined_data$Density, method = "pearson")

# 全基因组范围内扫描连续不保守的区域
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
            out<-c(out,lines)
            outranges<-rbind(outranges,ranges)
            lines <- 0
            ranges<-matrix("",1,5)
        }else{
            lines <- lines + 1
            ranges<-rbind(ranges,as.matrix(temconsdata[i,]))
        }
    }
    fout<-c(fout,out)
    franges<-rbind(franges,outranges)
}

target_cons <- consdata[consdata$Chr == "Chr_9" & consdata$Start >= 5 & consdata$End <= 26, ]
target_cons2 <- consdata[consdata$Chr == "Chr_9" & consdata$Start >= 5 & consdata$End <= 26, ]

which(fout > 15)
fout[which(fout > 15)]
which(""==franges[,1])[369]
franges[370:389,]

# 提取gtf文件中该区域的基因
library(rtracklayer)
library(GenomicRanges)
library(tidyverse)

gff_data <- import("/path/to/project/genome_adj/14_GeneAnnotation/Paragonimus_proliferus.sort.gff3")
all_genes <- as.data.frame(gff_data) %>% filter(type == "gene")
target_region_genes <- all_genes %>%
  filter(seqnames == "Chr_9",
         start >= 5000000,
         end <= 26000000)

nrow(target_region_genes)

# GO/KEGG富集
library(tidyverse)
library(clusterProfiler)
anno_info<-read.delim("/path/to/project/genome_adj/14_GeneAnnotation/anno_info.txt",header=T)
# 基因提取
genes<-read.delim("lineage_specific_genes.txt",header=F)
genes$Name <- sub(".*Name=([^;]+).*", "\\1", genes$V4)
genes <- anno_info[match(genes$Name,anno_info$NewID),1]
emapper <- read.delim("/path/to/project/genome_adj/14_GeneAnnotation/Emapper/emapper_anno.emapper.annotations", sep = "\t", skip = 4, header = TRUE)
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

KEGGterm<-run_kegg_enrich(genes)
GOterm<-run_go_enrich(genes)

write.csv(GOterm@result,"uncons_gene_GO.csv")
write.csv(KEGGterm@result,"uncons_gene_KEGG.csv")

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

p1<-ggplot(data = clean_go, aes(x = Description, y = GeneRatio, fill = -log10(p.adjust))) +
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
ggsave(p1,filename="GO_Enrichment.pdf", width = 7.5, height = 7)


kegg_df<-KEGGterm@result

clean_kegg <- kegg_df %>%
  filter(!grepl("plasmodesma|apoplast|symplast|chloroplast|plastid|fusome|vacuole|vacuolar|lytic|kegg:", Description, ignore.case = TRUE)) %>%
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

clean_kegg$Description<-as.character(clean_kegg$Description)


clean_kegg$GeneRatio <- as.numeric(str_extract(clean_kegg$GeneRatio, "^[0-9]+")) /
  as.numeric(str_extract(clean_kegg$GeneRatio, "(?<=/)[0-9]+"))
clean_kegg<-clean_kegg[order(clean_kegg$GeneRatio),]
clean_kegg$Description<-factor(clean_kegg$Description,levels=unique(clean_kegg$Description))
p2<-ggplot(data = clean_kegg, aes(x = Description, y = GeneRatio, fill = -log10(p.adjust))) +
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
ggsave(p2,filename="KEGG_Enrichment.pdf", width = 7.5, height = 7)

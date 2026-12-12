rm(list=ls())
library(dplyr)
setwd("/path/to/project/genome_adj/20_LTR_geneFamily")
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

# 提取OG对应的id
group<-read.table("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5/Results_Jan30/Orthogroups/Orthogroups.tsv",
                    sep="\t",fill=T,header=T)
exp_genes<-group[match( rownames(plot_mtx),group[,1] ),6] %>% sapply(.,function(x){ unlist(strsplit(x,split=", "))   }) %>% 
                    unlist(.) %>% as.character(.) 
write.table(exp_genes,"Expanded_genes.txt",quote=F,row.names=F,col.names=F)

# 读入GFF3
gff <- read.table("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7/Paragonimus_proliferus.gff3", sep = "\t", header = FALSE, comment.char = "#", quote = "", stringsAsFactors = FALSE)
colnames(gff) <- c("chr","source","feature","start","end","score","strand","phase","attr")

# 只保留gene行
gene_gff <- gff %>% filter(feature == "gene")

# 从属性列提取GeneID
gene_gff$GeneID <- sapply(gene_gff$attr,function(x){ 
                a<-unlist(strsplit(x,split=";"))[2]
                b<-unlist(strsplit(a,split="="))[2]

                } )
# 提取扩增基因坐标
expanded_bed <- gene_gff %>%
  filter(GeneID %in% exp_genes) %>%
  dplyr::select(chr, start, end, GeneID, strand)
write.table(expanded_bed, "expanded_genes.bed", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
expanded_bed[,2]<-expanded_bed[,2]-20000
expanded_bed[,3]<-expanded_bed[,3]+20000
write.table(expanded_bed, "expanded_genes_20kb.bed", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)


background_bed <- gene_gff %>%
  filter(!(GeneID %in% exp_genes)) %>%
  dplyr::select(chr, start, end, GeneID, strand)
write.table(background_bed, "background_genes.bed", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
background_bed[,2]<-background_bed[,2]-20000
background_bed[,3]<-background_bed[,3]+20000
write.table(background_bed, "background_genes_20kb.bed", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)


# LTR提取
divsum <- read.table(
  "/path/to/project/genome_adj/6_Repeat_2/major.divsum.table",
  skip = 6,   # 跳过说明和 ---- 那一行
  header = FALSE,
  stringsAsFactors = FALSE
)

colnames(divsum) <- c("ClassFamily", "Repeat", "absLen", "wellCharLen", "Kimura")
head(divsum)

rm_out <- read.table(
  "/path/to/project/genome_adj/6_Repeat_2/major.fasta.out",
  skip = 3,
  header = FALSE,
  stringsAsFactors = FALSE,
  fill = TRUE
)

colnames(rm_out)[1:15] <- c(
  "SW_score", "Div", "Del", "Ins",
  "Chr", "Start", "End", "Left1",
  "Strand", "Repeat", "ClassFamily",
  "RepStart", "RepEnd", "Left2", "ID"
)

head(rm_out[, c("Chr","Start","End","Repeat","ClassFamily","Div")])

divsum$key <- paste(divsum$Repeat, divsum$ClassFamily, sep = "___")
rm_out$key  <- paste(rm_out$Repeat, rm_out$ClassFamily, sep = "___")

rm_out$Kimura_family <- divsum$Kimura[match(rm_out$key, divsum$key)] %>% as.numeric(.)

sum(!is.na(rm_out$Kimura_family))
sum(is.na(rm_out$Kimura_family))
mean(!is.na(rm_out$Kimura_family))

young_ltr_familyKimura <- rm_out %>%
  filter(grepl("^LTR", ClassFamily),
         !is.na(Kimura_family),
         Kimura_family < 5)

head(young_ltr_familyKimura[, c("Chr","Start","End","Repeat","ClassFamily","Kimura_family")])

young_ltr_familyKimura_bed <- young_ltr_familyKimura %>%
  transmute(
    Chr = Chr,
    Start = Start - 1,
    End = End,
    Name = paste(Repeat, ClassFamily, paste0("Kimura=", Kimura_family), sep = ";")
  )

head(young_ltr_familyKimura_bed)

write.table(
  young_ltr_familyKimura_bed,
  "young_LTR_familyKimura_lt5.bed",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)


expanded_total <- nrow(read.table("expanded_20kb.bed", stringsAsFactors = FALSE))
expanded_with  <- nrow(read.table("expanded_with_ltr_20kb.bed", stringsAsFactors = FALSE))
background_total <- nrow(read.table("background_20kb.bed", stringsAsFactors = FALSE))
background_with  <- nrow(read.table("background_with_ltr_20kb.bed", stringsAsFactors = FALSE))

mat <- matrix(c(
  expanded_with, expanded_total - expanded_with,
  background_with, background_total - background_with
), nrow = 2, byrow = TRUE)

fisher.test(mat)

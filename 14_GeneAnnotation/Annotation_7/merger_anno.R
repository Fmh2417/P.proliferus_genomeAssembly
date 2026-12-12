rm(list=ls())
setwd("/path/to/project/genome_adj/14_GeneAnnotation/Annotation_7")
library(dplyr)
# cat /path/to/project/genome_adj/9_EVM/EVM_model_final7/PASA/pasa.pep | grep '>' | sed 's/>//g' > proteins.txt

#files<-dir() %>% .[grep("Paragonimus",.)] %>% .[-grep("\\.",.)]
files<-dir() %>% .[grep("Paragonimus",.)] %>% .[!grepl("\\.",.)]
data<-read.table("proteins.txt")


# 循环读入表格
redata<-list()
for(i in 1:length(files))
{   
    temdata<-read.delim(paste0(files[i],"/blast_annotation.tsv"), header = FALSE, comment.char = "#")
    #temdata<-read.table( paste0(files[i],"/blast_annotation.tsv"),sep="\t",comment.char = "#"  )
    redata<-c(redata,list(temdata))
}
names(redata)<-files

# 循环提取信息，计算出最佳的适配蛋白
res_protein<-matrix("",dim(data)[1],7)
rownames(res_protein)<-data[,1]
colnames(res_protein)<-c(files,"Swi","emapper","nr")
res_anno<-matrix("",dim(data)[1],7)
rownames(res_anno)<-data[,1]
colnames(res_anno)<-c(files,"Swi","emapper","nr")

for(i in 1:dim(data)[1])
{
    for(j in 1:length(redata))
    {
        temdata<-redata[[j]]
        temdf<-temdata[which(data[i,1]==temdata[,1]),]
        if(nrow(temdf)!=0)
        {
            #if(temdf[,3]>40 & temdf[,11]<1e-5 & temdf[,13]>50) 
            if(temdf[,11]<1e-5)
            {
                res_protein[i,j]<-temdf[,2]
                res_anno[i,j]<-unlist(strsplit(temdf[,14],split=" \\["))[1] %>% gsub( paste0(temdf[,2]," "),"",. )
            }
        }

    }
    print(i)
}

# Swi
Swidata<-read.delim("Swi/blast_annotation.tsv", header = FALSE, comment.char = "#")
for(i in 1:dim(res_protein)[1])
{
    tloc<-which(rownames(res_protein)[i]==Swidata[,1])
    if(length(tloc) > 0)
    {
        temdf<-Swidata[tloc,]
        if(temdf[,11]<1e-5 ) 
        {
            res_protein[i,5]=Swidata[tloc,2]
            res_anno[i,5]=unlist(strsplit(temdf[,14],split=" OS="))[1] %>% strsplit(.,split=" ") %>% unlist(.) %>% .[2:length(.)] %>% paste(.,collapse = " ")
        }
    }
    print(i)
}

# Emapper
Emapper<-read.delim("Emapper/emapper_Anno.emapper.annotations", header = FALSE, comment.char = "#")
for(i in 1:dim(res_protein)[1])
{
    tloc<-which(rownames(res_protein)[i]==Emapper[,1])
    if(length(tloc) > 0)
    {
        temdf<-Emapper[tloc,]
        if(temdf[,4]>200 & temdf[,3]<1e-5) 
        {
            res_protein[i,6]=temdf[,9]
            res_anno[i,6]=temdf[,8]
        }
    }
    print(i)
}

# NR
NR<-read.delim("NR/blast_annotation.tsv", header = FALSE, comment.char = "#")
for(i in 1:dim(res_protein)[1])
{
    tloc<-which(rownames(res_protein)[i]==NR[,1])
    if(length(tloc) > 0)
    {
        temdf<-NR[tloc,]
        if(temdf[,11]<1e-5 ) 
        {
            res_protein[i,7]=NR[tloc,2]
            res_anno[i,7]=unlist(strsplit(temdf[,14],split=" ")) %>% .[2:length(.)] %>% paste(.,collapse = " ")
        }
    }
    print(i)
}


# 挑选最佳注释
best_anno<-matrix("",dim(res_anno)[1],4)
best_anno[,1]<-rownames(res_anno)

# 先使用NR的注释
# Swi
nr_anno<-res_protein[which(res_protein[,7]!="" & res_protein[,7]!=""),7]
nr_anno2<-res_anno[which(res_anno[,7]!="" & res_anno[,7]!=""),7]
best_anno[match(names(nr_anno),best_anno[,1]),2]=nr_anno
best_anno[match(names(nr_anno2),best_anno[,1]),3]=nr_anno2
best_anno[match(names(nr_anno),best_anno[,1]),4]="NR"
best_anno[grep("hypothetical protein",best_anno[,3]),2:4]=""

# 近缘物种挑选评分最高的
for(i in 1:dim(best_anno)[1])
{
    tloc<-which(res_anno[i,1:4] != "")
    if(length(tloc) > 0 & best_anno[i,4]=="")
    {
        bvalue<-c()
        for(j in 1:length(tloc))
        {
            tdf<-redata[[tloc[j]]]
            bvalue<-c(bvalue,tdf[match(best_anno[i,1],tdf[,1]),12])
        }
        best_anno[i,2]<-res_protein[i,tloc[match(max(bvalue),bvalue)]]
        best_anno[i,3]<-res_anno[i,tloc[match(max(bvalue),bvalue)]]
        best_anno[i,4]<-colnames(res_protein)[tloc[match(max(bvalue),bvalue)]]
    }
    print(i)
}

# Swi
swi_anno<-res_protein[which(res_protein[,5]!="" & res_protein[,6]!="5"),5]
swi_anno2<-res_anno[which(res_anno[,5]!="" & res_anno[,6]!="5"),5]
best_anno[match(names(swi_anno),best_anno[,1]),2]=swi_anno
best_anno[match(names(swi_anno2),best_anno[,1]),3]=swi_anno2
best_anno[match(names(swi_anno),best_anno[,1]),4]="swi_anno"

# Emapper
emapper_anno<-res_protein[which(res_protein[,6]!="" & res_protein[,6]!="-"),6]
emapper_anno2<-res_anno[which(res_anno[,6]!="" & res_anno[,6]!="-"),6]
best_anno[match(names(emapper_anno),best_anno[,1]),2]=emapper_anno
best_anno[match(names(emapper_anno2),best_anno[,1]),3]=emapper_anno2
best_anno[match(names(emapper_anno),best_anno[,1]),4]="emapper"

table(best_anno[,4])

which(best_anno[,4]!="") %>% length(.)

best_anno_gene<-best_anno[best_anno[,3]!="",1]

setdiff(which(best_anno[,3]!=""),which(best_anno[,2]!=""))
best_anno[44,]
# # 
# res_anno[,5] %>% table(.) %>% sort(.)

# loc<-c()
# for(k in 1:dim(res_protein)[2])
# {
#     loc<-c(loc,which(res_protein[,k]!=""))
# }

# 根据表达量进行过滤
# rna_path<-"/path/to/project/genome_adj/12_RNAseq/EVM_count"
# files<-dir(rna_path) %>% .[-grep(".summary",.)]

# exp<-c()

# for(i in 1:length(files))
# {    
#     data<-read.table(paste0(rna_path,"/",files[i]),header=T)
#     exp<-cbind(exp,data[,7])

# }
# rownames(exp)<-data[,1]

# kb<-data[,6]/1000
# rpk<-exp/kb
# tpm <- t(t(rpk)/colSums(rpk) * 1000000)

# # 挑选TPM表达在3个样本以上都大于1的转录本
# tpmloc<-c()
# for(i in 1:dim(tpm)[1])
# {
#     if(length(which(tpm[i,] >= 0.2)) >= 2)
#     {
#         tpmloc<-c(tpmloc,i)
#     } 
# }

# c(rownames(tpm[tpmloc,]),best_anno_gene) %>% unique(.) %>% length(.)

# intersect(rownames(tpm[tpmloc,]),best_anno_gene) %>% unique(.)

# 单外显子基因排除
library(tidyverse)
library(rtracklayer)
#gff_df <- import("/path/to/project/genome_adj/9_EVM/EVM_model_final/evm_out.EVM.gff3") %>% as.data.frame(.)
gff_df <- import("/path/to/project/genome_adj/9_EVM/EVM_model_final7/PASA/PASA.sqlite.gene_structures_post_PASA_updates.55783.gff3") %>% as.data.frame(.)

exon_stats <- gff_df %>%
  filter(type == "exon") %>%
  mutate(Transcript_ID = as.character(unlist(Parent))) %>% # 关键步骤：解开 list
  group_by(Transcript_ID) %>%
  summarise(Exon_Count = n()) %>% as.data.frame(.)
which(exon_stats[,2]==1) %>% length(.)

cgenes<-sapply(exon_stats[,1],function(x) 
{
    unlist(strsplit(x,split="\\."))[3]
} ) 
cgenes %>% table(.)



# 保留所有有蛋白
table(best_anno[,4])

# 合并
genes<-best_anno[,1]

cgenes<-sapply(genes,function(x) 
{
    unlist(strsplit(x,split="\\."))[3]
} ) 
cgenes %>% table(.)
# Chr_1 Chr_10 Chr_11  Chr_2  Chr_3  Chr_4  Chr_5  Chr_6  Chr_7  Chr_8  Chr_9 
# 3472    704    563   2303   1973   1930   1530    742    707    585    649 

# 排序提取对应的蛋白和基因
chrs<-paste0("Chr_",1:11)
final_genes<-c()
for(i in 1:length(chrs))
{
    tgene<-genes[which(cgenes==chrs[i])]
    sort_gene<-tgene[sapply(tgene,function(x) 
    {
        unlist(strsplit(x,split="\\."))[4]
    } ) %>% as.numeric(.) %>% order(.)]
    final_genes<-c(final_genes,sort_gene)
}

write.table(final_genes,"genes_filter.txt",quote=F,row.names=F,col.names=F)

# 输出注释信息
anno_info<-matrix("",length(final_genes),5)
colnames(anno_info)<-c("ID","Genes","Anno","Spe","NewID")
anno_info[,1]<-final_genes
anno_info[match(best_anno[best_anno[,3]!="",1],anno_info[,1]),1:4]<-best_anno[best_anno[,3]!="",]
anno_info[grep("hypothetical protein",anno_info[,3]),2:4]<-""
anno_info[which(anno_info[,2]==""),2]=paste0("fakerPPRO_",1:length(which(anno_info[,2]=="")))
anno_info[,5]=paste0("PPRO_",str_pad(1:(dim(anno_info)[1]), width = 5, side = "left", pad = "0") )
anno_info[which(anno_info[,3]==""),3]=paste0("hypothetical protein PPRO",1:length(which(anno_info[,3]=="")))
anno_info[which(anno_info[,4]==""),4]="hypothetical protein"
write.table(anno_info,"anno_info.txt",row.names=F,quote=F,sep="\t")

# id替换
# pep<-readLines("final_genes.pep")
# cds<-readLines("final_genes.cds")

# 提取序列shell
# cd /path/to/project/genome_adj/14_GeneAnnotation/Annotation_7
# awk '{print $1}' anno_info.txt | tail -n +2 > id.list
# ln -s /path/to/project/genome_adj/9_EVM/EVM_model_final7/PASA/pasa.pep
# ln -s /path/to/project/genome_adj/9_EVM/EVM_model_final7/PASA/pasa.cds
# seqkit grep -f id.list -n pasa.cds > pasa_target.cds
# seqkit grep -f id.list -n pasa.pep > pasa_target.pep

pep<-readLines("pasa_target.pep")
cds<-readLines("pasa_target.cds")
peploc<-grep(">",pep)
cdsloc<-grep(">",cds)
for(i in 1:dim(anno_info)[1])
{
    tem_id<-pep[peploc[i]] %>% strsplit(.,split=" ") %>% unlist(.) %>% .[1] %>%  gsub(">","",.)
    pep[peploc[i]]<-paste0(">",anno_info[match(tem_id,anno_info[,1]),5])

    tem_id<-cds[cdsloc[i]] %>% strsplit(.,split=" ") %>% unlist(.) %>% .[1] %>%  gsub(">","",.)
    cds[cdsloc[i]]<-paste0(">",anno_info[match(tem_id,anno_info[,1]),5]) 
}

write.table(pep,"Paragonimus_proliferus.pep",quote=F,sep="\t",row.names=F,col.names=F)
write.table(cds,"Paragonimus_proliferus.cds",quote=F,sep="\t",row.names=F,col.names=F)

# GTF文件构建
#sh gff_file_making.sh













# 注释信息更改
#ln -s /path/to/project/genome_adj/9_EVM/EVM_model_final2/PASA/PASA.sqlite.gene_structures_post_PASA_updates.106163.gff3 genome.gff


# gtf_file <- "/path/to/project/genome_adj/9_EVM/EVM_model_final/evm_out.EVM.gff3" 
# gtf_data <- import(gtf_file)
# gtf_df <- as.data.frame(gtf_data)

# # 3. 统计外显子数目 (严谨逻辑)
# # 逻辑：先算出每个转录本有几个外显子，再算出每个基因"最多"有几个外显子
# gene_exon_stats <- gtf_df %>%
#   # 1. 只保留外显子行
#   filter(type == "exon") %>%
  
#   # 2. 按转录本分组计数 (这一步算出每个 isoform 的外显子数)
#   group_by(transcript_id, gene_id) %>%
#   summarise(n_exons = n(), .groups = "drop") %>%
  
#   # 3. 按基因分组，取最大值 (代表该基因最复杂的结构)
#   group_by(gene_id) %>%
#   summarise(
#     Max_Exon_Count = max(n_exons),       # 最多有多少个外显子
#     Isoform_Count = n_distinct(transcript_id) # 该基因有多少个转录本(可选)
#   ) %>% as.data.frame(.)
# which(as.numeric(gene_exon_stats[,2]) ==1 ) %>% length(.)
# dim(gene_exon_stats)




library(dplyr)
library(GenomicFeatures)

setwd("/path/to/project/genome_adj/9_EVM/EVM_filter")
files<-dir("/path/to/project/genome_adj/12_RNAseq/EVM_count") %>% .[-grep(".summary",.)]
files_path<-paste0("/path/to/project/genome_adj/12_RNAseq/EVM_count/",files)




# 读入表达谱
exp<-c()
for(i in 1:length(files_path))
{
    data<-read.table(files_path[i],sep="\t",header=T)
    exp<-cbind(exp,data[,7])
}
rownames(exp)<-data[,1] %>% gsub("evm.model.","",.)
colnames(exp)<-files %>% gsub("_counts.txt","",.)


Counts2TPM <- function(counts, effLen){
  rate <- log(counts) - log(effLen)
  denom <- log(sum(exp(rate)))
  exp(rate - denom + log(1e6))
}

gene_length_kb <- data[,6]/ 1000
data_rpk <- exp/gene_length_kb
tpmexp <- t(t(data_rpk) / colSums(data_rpk) * 1000000)
rownames(tpmexp)<-data[,1] %>% gsub("evm.model.","",.)
colnames(tpmexp)<-files %>% gsub("_counts.txt","",.)

tpm_loc<-c()
for(i in 1:dim(tpmexp)[1])
{
    if( length(which(tpmexp[i,]>=0.5)) >=2 )
    {
        tpm_loc<-c(tpm_loc,i)
    }
    print(i)
}
length(tpm_loc)
saveRDS(exp,"rawexp.RDS")
saveRDS(tpmexp,"tpmexp.RDS")


# 单外显子
txdb <- makeTxDbFromGFF("/path/to/project/genome_adj/9_EVM/EVM_model5/evm_out.EVM.gff3", format = "auto")
exons_list <- exonsBy(txdb, by = "gene")
exon_counts <- lengths(exons_list)
exon_counts_df <- data.frame(
  GeneID = names(exon_counts) %>% gsub(" ",".",.) %>% gsub("EVM.prediction.","",.),
  ExonCount = as.numeric(exon_counts)
)

# 计算 TPM>1且Exon大于1的
Geneset1<-exon_counts_df[(exon_counts_df[match(rownames(tpmexp[tpm_loc,]) %>% gsub("evm.model.","",.),exon_counts_df[,1] %>% gsub("EVM.prediction.","",.)),2] > 1 )%>% which(.),1] %>%
          gsub("EVM.prediction.","",.)
length(Geneset1)

# 计算 Exon 等于1 但是表达特别高的
Exon_1<-exon_counts_df[exon_counts_df[,2]==1,]
Exon_df<-tpmexp[match(Exon_1[,1] %>% gsub("EVM.prediction.","",.),rownames(tpmexp) %>% gsub("evm.model.","",.)),]

exon_loc<-c()
for(i in 1:dim(Exon_df)[1])
{
    if( length(which(Exon_df[i,]>=5)) >=2 )
    {
        exon_loc<-c(exon_loc,i)
    }
    print(i)
}
length(exon_loc)
head(Exon_df[exon_loc,])
Geneset2<-rownames(Exon_df[exon_loc,])

# 合并
Geneset<-c(Geneset1,Geneset2)

Geneset<-Geneset[order(sapply(Geneset,function(x){ a<-unlist(strsplit(x,split="_"))[2]  
                            b<-unlist(strsplit(a,split="\\."))[1]   }) %>% as.numeric(.))]

Geneset_sort<-c()
Geneset_chr<-sapply(Geneset,function(x){ a<-unlist(strsplit(x,split="\\."))[1]}) %>% unique(.)
for(i in 1:length(Geneset_chr))
{
    tem_char<-paste0(Geneset_chr[i],"\\.")
    tem_set<-Geneset[grep(tem_char,Geneset)]
    tem_set<-tem_set[order(sapply(tem_set,function(x){ a<-unlist(strsplit(x,split="\\."))[2]}) %>% as.numeric(.))]
    Geneset_sort<-c(Geneset_sort,tem_set)
}
length(Geneset_sort)
write.table(Geneset_sort,"Geneset_sort.txt",quote=F,row.names=F,col.names=F)

sapply(Geneset,function(x){ a<-unlist(strsplit(x,split="\\."))[1]}) %>% table(.)
# 注释有问题，需要再看一下

sapply(rownames(exp),function(x){ a<-unlist(strsplit(x,split="\\."))[1]}) %>% table(.)


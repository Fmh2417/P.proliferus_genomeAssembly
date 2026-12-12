library(dplyr)
setwd("/path/to/project/genome_adj/8_Trinity/Salmon2")
files<-dir() %>% .[grep("_quant",.)]

tpmexp<-c()
for(i in 1:length(files))
{
    data<-read.table( paste0(files[i],"/quant.sf"),header=T)
    tpmexp<-cbind(data[,4],tpmexp)
}
rownames(tpmexp)<-data[,1]
colnames(tpmexp)<-files

# 提取出TPM大于1的转录本
tpm_loc<-c()
for(i in 1:dim(tpmexp)[1])
{
    if( length(which(tpmexp[i,]>=1)) >=2 )
    {
        tpm_loc<-c(tpm_loc,i)
    }
    print(i)
}

# 提取出有表达的pep和gff3文件
exp<-tpmexp[tpm_loc,]
write.table(rownames(exp),"Trinity_TpmGenes.txt",row.names=F,quote=F,sep="\t")




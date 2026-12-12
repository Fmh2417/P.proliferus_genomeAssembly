rm(list=ls())
library(dplyr)
setwd("/path/to/project/genome_adj/8_Blast/Paragonimus_heterotremus")
col_names <- c("qseqid", "sseqid", "pident", "length", "mismatch", 
               "gapopen", "qstart", "qend", "sstart", "send", 
               "evalue", "bitscore")
data<-read.table("/path/to/project/genome_adj/8_Blast/Paragonimus_heterotremus/Paragonimus_heterotremus_blastp.txt")
colnames(data)<-col_names
        # tem_out<-matrix("",1,5)
        # tem_out[,1]<-proteins[i]
        # tem_out[,2]<-tem_chr
        # tem_out[,3]<-min(tem_data[,9])
        # tem_out[,4]<-max(tem_data[,10])
        # tem_out[,5]<-sum(tem_data[,8])
        # tem_out<-tem_out[match(max(tem_out[,5]),tem_out[,5]),]
proteins<-unique(data[,1])

# 相位相减函数
del<-function(x)
{
    del_out<-c()
    for(k in 2:dim(x)[1])
    {
        del_out<-c(del_out,x[k,9]-x[k-1,10])
    }
    return(del_out)
}  


max_inter<-50000
ident_score<-0.85
# 合并蛋白的最佳匹配片段
out<-c()
for(i in 1:length(proteins))
{
    tem_data<-data[proteins[i]==data[,1],]
    for(j in 1:dim(tem_data)[1])
    {
        tstar<-tem_data[j,9]
        tend<-tem_data[j,10]
        if(tend-tstar < 0 )
        {
           tem_data[j,9]<-tend
           tem_data[j,10]<-tstar
        }
    }
    # 排序
    tem_data<-tem_data[order(tem_data[,9]),]
    tem_chr<-unique(tem_data[,2])

    # 一条染色体上面先排序，后根据最大内含子区域进行拆分
    if(length(tem_chr)==1)
    {
        tem_out<-c()
        tem_sum<-c()
        tdata<-tem_data
        tloc<-del(tdata)
        # 根据最大内含子区划分段落
        splitloc<-which(tloc > max_inter)
        splitloc<-c(0,splitloc,length(tloc)+1)
        tem_sum<-matrix("",length(splitloc)-1,12)
        tem_sum<-matrix("",length(splitloc)-1,12)       
        for(k in 2:length(splitloc) )
        {
            tem_split_data<-tdata[(splitloc[k-1]+1):(splitloc[k]),]
            tem_split_data<-tem_split_data[!is.na(tem_split_data[,3]),]
            if( dim(tem_split_data)[1]==1 )
            {
                tem_sum[k-1,]<-as.matrix(tem_split_data[1,])
            }else{
                # 如果不符合要求，则需要做计算
                tem_sum[k-1,]<-as.matrix(tem_split_data[1,])
                tem_sum[k-1,3]<-tem_split_data[,3] %>% mean(.)
                tem_sum[k-1,4]<-tem_split_data[,4] %>% mean(.)
                tem_sum[k-1,5]<-tem_split_data[,5] %>% mean(.)
                tem_sum[k-1,6]<-tem_split_data[,6] %>% mean(.)
                tem_sum[k-1,7]<-tem_split_data[,7] %>% mean(.)
                tem_sum[k-1,8]<-tem_split_data[,8] %>% sum(.)
                tem_sum[k-1,9]<-tem_split_data[,9] %>% min(.)
                tem_sum[k-1,10]<-tem_split_data[,10] %>% max(.)
                tem_sum[k-1,11]<-tem_split_data[,11] %>% mean(.)
                tem_sum[k-1,12]<-tem_split_data[,12] %>% mean(.)
            }
        }
        tem_out<-rbind(tem_out,tem_sum)
        tem_out<-tem_out[match(max(as.numeric(tem_out[,12]) ),tem_out[,12]),c(1,2,9,10,12,3)]
    }else{
        tem_out<-c()
        tem_sum<-c()
        for(j in 1:length(tem_chr))
        {
            tdata<-tem_data[tem_data[,2]==tem_chr[j],]
            tloc<-del(tdata)
            # 根据最大内含子区划分段落
            splitloc<-which(tloc > max_inter)
            splitloc<-c(0,splitloc,length(tloc)+1)
            tem_sum<-matrix("",length(splitloc)-1,12)       
            for(k in 2:length(splitloc) )
            {
                tem_split_data<-tdata[(splitloc[k-1]+1):(splitloc[k]),]
                tem_split_data<-tem_split_data[!is.na(tem_split_data[,3]),]
                if( dim(tem_split_data)[1]==1 )
                {
                    tem_sum[k-1,]<-as.matrix(tem_split_data[1,])
                }else{
                    # 如果不符合要求，则需要做计算
                    tem_sum[k-1,]<-as.matrix(tem_split_data[1,])
                    tem_sum[k-1,3]<-tem_split_data[,3] %>% mean(.)
                    tem_sum[k-1,4]<-tem_split_data[,4] %>% mean(.)
                    tem_sum[k-1,5]<-tem_split_data[,5] %>% mean(.)
                    tem_sum[k-1,6]<-tem_split_data[,6] %>% mean(.)
                    tem_sum[k-1,7]<-tem_split_data[,7] %>% mean(.)
                    tem_sum[k-1,8]<-tem_split_data[,8] %>% sum(.)
                    tem_sum[k-1,9]<-tem_split_data[,9] %>% min(.)
                    tem_sum[k-1,10]<-tem_split_data[,10] %>% max(.)
                    tem_sum[k-1,11]<-tem_split_data[,11] %>% mean(.)
                    tem_sum[k-1,12]<-tem_split_data[,12] %>% mean(.)
                }
            }
            tem_out<-rbind(tem_out,tem_sum)
        }
        tem_out<-tem_out[match(max(as.numeric(tem_out[,12])),tem_out[,12]),c(1,2,9,10,12,3)]
    }
    out<-rbind(out,tem_out)
    print(i)
}
out<-as.data.frame(out)
#out<-read.table("besthit.txt")
out[,3]<-as.numeric(out[,3])-2000
out[,4]<-as.numeric(out[,4])+2000
out<-out[which(out[,6]>80),]
write.table(out,"besthit2.txt",quote=F,row.names=F,col.names=F,sep="\t")

iden<-out[,4]-out[,3]
max(iden)
dim(out)

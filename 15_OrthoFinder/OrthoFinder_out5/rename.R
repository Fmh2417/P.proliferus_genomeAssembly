library(dplyr)
setwd("/path/to/project/genome_adj/15_OrthoFinder/OrthoFinder_out5")

pep_paths<-"/path/to/project/genome_adj/15_OrthoFinder/pep5/primary_transcripts"

files<-dir(pep_paths)

names_data<-c()
for(i in 1:length(files))
{
    data<-read.delim(paste0(pep_paths,"/",files[i]),header=F)
    tem_data<-cbind(sapply(data[grep(">",data[,1]),1],function(x){
        unlist(strsplit(x,split=" "))[1]
    }) %>% as.character(.),gsub(".pep","",files[i]) )
    names_data<-rbind(names_data,tem_data)
}

# 开始改名字
files<-dir("02_trimal")
for(i in 1:length(files))
{
    data<-read.delim(paste0("02_trimal/",files[i]),header=F)
    locs<-grep(">",data[,1])
    for(j in 1:length(locs))
    {
        data[locs[j],1]<-paste0(">",names_data[match(data[locs[j],1],names_data[,1]),2])
    }
    write.table(data,paste0("03_rename/",files[i]),row.names=F,col.names=F,quote=F,sep="\t")
}






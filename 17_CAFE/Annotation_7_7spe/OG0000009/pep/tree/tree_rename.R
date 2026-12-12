setwd("/path/to/project/genome_adj/17_CAFE/Annotation_7_7spe/OG0000009/pep/tree")
pepfile<-read.delim("OG0000009.pep",header=F)
loc<-grep(">",pepfile[,1])

# 提取出所有物种的蛋白编号以及对应的物种信息
paths<-"/path/to/project/genome_adj/15_OrthoFinder/pep5/primary_transcripts"
files<-dir(paths)
all_ids<-c()
for(i in 1:length(files))
{
    data<-read.delim(paste0(paths,"/",files[i]),header=F)
    tem_data<-cbind(unlist(strsplit(files[i],split="\\."))[1],
    sapply(data[grep(">",data[,1]),1],function(x){ unlist(strsplit(x,split=" "))[1] }) %>% as.character(.) %>% gsub(">","",.))
    all_ids<-rbind(all_ids,tem_data)
}
write.csv(all_ids,"all_ids.csv",row.names=F)

# 开始修改名称
for(i in 1:length(loc))
{
    tem_str<-pepfile[loc[i],1] %>%  strsplit(.,split=" ") %>% unlist(.) %>%.[1] %>% gsub(">","",.)
    pepfile[loc[i],1]<-paste0(">",
                              tem_str,
                              "|",
                              all_ids[match(tem_str,all_ids[,2]),1])
    print(i)
}
write.table(pepfile,"OG0000009_adj.pep",quote=F,sep="\t",row.names=F,col.names=F)

setwd("/path/to/project/genome_adj/19_host/MEROPS")
data<-read.table("ES_vs_MEROPS.tab")
anno_info<-read.delim("MEROPS_anno.txt",sep="\t",header=F)

out<-c()
for(i in 1:dim(data)[1])
{
    str<-anno_info[grep(paste0('>',data[i,2]),anno_info[,1]),1]
    tem_data<-matrix("",1,3)
    tem_data[,1]<-unlist(strsplit(str,split="-"))[1] %>% gsub(" ","",.) %>% gsub(">","",.)
    tem_data[,2]<-unlist(strsplit(str,split="-"))[2] %>% strsplit(.,split="\\(") %>% unlist(.) %>% .[1] %>% gsub("^\\s+|\\s+$", "", .)
    tem_data[,3]<-unlist(strsplit(str,split="-"))[2] %>% strsplit(.,split="\\(") %>% unlist(.) %>% .[2:length(.)] %>% 
                  paste0(., collapse = "(") %>% paste0("(",.)
    out<-rbind(out,tem_data)
    print(i)
}
write.csv(out,"MEROPS_GenesAnno.csv",row.names=F)
table(out[,2])

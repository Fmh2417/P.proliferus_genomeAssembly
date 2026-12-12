setwd("/path/to/project/genome_adj/13_PhastCons/Paragonimus_skrjabini_miyazakii_split_runcode")
fl<-dir("/path/to/project/genome_adj/13_PhastCons/major_split")
data<-as.data.frame(readLines("UCSC_pipline.sh"))
for(i in 1:length(fl) )
{
    tem_data<-data
    tem_data[,1]<-gsub("@x",fl[i],tem_data[,1] )
    tem_data[,1]<-gsub("@y",gsub(".fa","",fl[i]),tem_data[,1] )
    write.table(tem_data,paste0("UCSC_pipline_",fl[i],".sh"),row.names=F,col.names=F,quote=F )
}


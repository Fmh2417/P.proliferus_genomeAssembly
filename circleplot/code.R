rm(list=ls()) 
setwd("/path/to/project/genome_adj/circleplot")
library(circlize)
library(dplyr)
library(RColorBrewer)
chr<-read.table("major.fasta.fai")
colnames(chr) <- c("Chr", "length", "start_position", "sequence_quality", "extra_info")
chr$Chr<-gsub("scaffold_","Chr",chr$Chr)
chr$lengthMB<-chr$length/1000000

# 单独染色体可视化
# library(RColorBrewer)
# pdf("circlize.pdf", width = 8, height = 8)
# # 初始化 Circos 图
# # color = c("#66C2A5", "#FC8D62", "#8DA0CB", "#E78AC3","#325771",
# #           "#f8bd4f","#4c918f","#fd6735","#e42538","#bc6c25","#73a700")
# #color = brewer.pal(11, "Set3")
# color = rep("#325771",11)
# n_sectors <- nrow(chr)
# gaps <- rep(0.6, n_sectors)  # 创建默认间隔向量
# gaps[n_sectors] <- 20  # 将最后一个间隔设置为 20 度（可根据需要调整）
# # 使用自定义的 gap.after
# circos.par(start.degree = 80, gap.after = gaps)
# circos.initialize(factors = chr$Chr, xlim = cbind(rep(0, nrow(chr)), chr$lengthMB))
# # 第一个 track 用于显示染色体名称和轴
# circos.track(ylim = c(0, 1),
#     panel.fun = function(x, y) {
#     circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1, 
#         col = color[CELL_META$sector.numeric.index], border = "black")
#     circos.text(CELL_META$xcenter, CELL_META$cell.ylim[2] + mm_y(5), CELL_META$sector.index, 
#         facing = "downward",adj = c(1,0),cex = 1)
#     circos.axis(h = 1, minor.ticks = 1,
#         labels.cex = 0.7)
# }, track.height = 0.1, bg.border = NA)

# # 清空 Circos 图的设置
# circos.clear()
# # 关闭 PDF 输出
# dev.off()

# GC含量
# GC_file <- read.table("gc_content_output.txt")[,c(1:3,5)]
# colnames(GC_file) <- c("Chr","Start","End","Density")
# GC_file$Chr<-gsub("scaffold_","Chr",GC_file$Chr)

# GC含量条形图可视化
# 使用 RColorBrewer 提供的 "Blues" 调色板，颜色从浅蓝到中蓝
# library(RColorBrewer)
# pdf("circlize_GC.pdf", width = 8, height = 8)
# color = rep("#325771",11)
# n_sectors <- nrow(chr)
# gaps <- rep(0.6, n_sectors)  # 创建默认间隔向量
# gaps[n_sectors] <- 20  # 将最后一个间隔设置为 20 度（可根据需要调整）
# # 使用自定义的 gap.after
# circos.par(start.degree = 80, gap.after = gaps)
# circos.initialize(factors = chr$Chr, xlim = cbind(rep(0, nrow(chr)), chr$lengthMB))
# # 第一个 track 用于显示染色体名称和轴
# circos.track(ylim = c(0, 1),
#     panel.fun = function(x, y) {
#     circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1, 
#         col = color[CELL_META$sector.numeric.index], border = "black")
#     circos.text(CELL_META$xcenter, CELL_META$cell.ylim[2] + mm_y(5), CELL_META$sector.index, 
#         facing = "downward",adj = c(1,0),cex = 1)
#     circos.axis(h = 1, minor.ticks = 1,
#         labels.cex = 0.7)
# }, track.height = 0.1, bg.border = NA)

# # GC 含量绘制
# brewer_colors <- brewer.pal(8,"Purples") # 选取 8 种渐变色
# col_fun <- colorRamp2(
#  breaks = seq(min(GC_file$Density), max(GC_file$Density), length.out = 8),
#  col = brewer_colors
# )
# # 为每一行生成对应的颜色值，用于绘制矩形
# GC_file$Color <- col_fun(GC_file$Density)
# circos.track(
#   factors = chr$Chr,  # 指定扇区 (每条染色体)
#   ylim = c(0, 10),           # y 轴范围
#   track.height = 0.085,      # 轨道高度
#   bg.col = NA,              # 背景透明
#   bg.border = NA,           # 去掉边框
#   panel.fun = function(x, y) {   # 对每个扇区执行
#     # 获取当前绘制的染色体
#     current_chr <- CELL_META$sector.index
#     # 提取该染色体对应的基因密度数据
#     chr_data <- GC_file[GC_file$Chr == current_chr, ]
    
#     # 绘制每个基因密度区间的矩形
#     circos.rect(
#       xleft = chr_data$Start,   # 矩形左边界
#       xright = chr_data$End,    # 矩形右边界
#       ybottom = 0,              # 矩形底边
#       ytop = 10,                # 矩形顶边（这里可调整高度表示密度）
#       col = chr_data$Color,     # 矩形填充颜色，根据 Density 值映射
#       border = NA               # 去掉矩形边框
#     )
#   }
# )
# # 清空 Circos 图的设置
# circos.clear()
# # 关闭 PDF 输出
# dev.off()

# GC含量
GC_file <- read.table("gc_content_output.txt")[,c(1:3,5)]
colnames(GC_file) <- c("Chr","Start","End","density")
GC_file$Chr<-gsub("scaffold_","Chr",GC_file$Chr)
GC_file$Start <- GC_file$Start/1000000
GC_file$End <- GC_file$End/1000000
GC_file$x <- (GC_file$Start + GC_file$End)/2
GC_file$y <- GC_file$density



#####_________________________TE绘制,分成三个部分
chr_locs<-read.table("windows.bed") # 读入坐标
TE_data<-read.table("/path/to/project/genome_adj/6_Repeat_2/major.fasta.out",fill=T)
TE_data<-TE_data[-c(1,2),]
TE_data$type <- TE_data[,11] %>% sapply(.,function(x){ unlist(strsplit(x,split="/"))[1]  })

#####_________________________LINE
chr_locs<-read.table("windows.bed") # 读入坐标
LINE_data<- TE_data[which("LINE"==TE_data$type),c(5,6,7,16)]
LINEdensity<-chr_locs
LINEdensity$Density=0
colnames(LINEdensity) <- c("Chr", "Start", "End","Density")
LINE_data[,2]<-as.numeric(LINE_data[,2])
LINE_data[,3]<-as.numeric(LINE_data[,3])
for(i in 1:dim(LINEdensity)[1])
{
  tem_LINE<-LINE_data[(LINEdensity[i,1]==LINE_data[,1]) & (LINE_data[,2] > LINEdensity[i,2]) & (LINE_data[,3] <= LINEdensity[i,3]),]
  LINEdensity[i,4]<-(sum(tem_LINE[,3]-tem_LINE[,2])+dim(tem_LINE)[1])/(LINEdensity[i,3]-LINEdensity[i,2])
  print(i)
}
LINEdensity$Chr<-gsub("scaffold_","Chr",LINEdensity$Chr)
LINEdensity$Start<-LINEdensity$Start/1000000
LINEdensity$End<-LINEdensity$End/1000000
LINE_colors <- colorRampPalette(c("white", "#0b5351"))(100)
LINE_colfun <- colorRamp2(
  breaks = seq(min(LINEdensity$Density), max(LINEdensity$Density), length.out = 100),
  col = LINE_colors
)
LINEdensity$Color <- LINE_colfun(LINEdensity$Density)

#####_________________________LTR
chr_locs<-read.table("windows.bed") # 读入坐标
LTR_data<- TE_data[which("LTR"==TE_data$type),c(5,6,7,16)]
LTRdensity<-chr_locs
LTRdensity$Density=0
colnames(LTRdensity) <- c("Chr", "Start", "End","Density")
LTR_data[,2]<-as.numeric(LTR_data[,2])
LTR_data[,3]<-as.numeric(LTR_data[,3])
for(i in 1:dim(LTRdensity)[1])
{
  tem_LTR<-LTR_data[(LTRdensity[i,1]==LTR_data[,1]) & (LTR_data[,2] > LTRdensity[i,2]) & (LTR_data[,3] <= LTRdensity[i,3]),]
  LTRdensity[i,4]<-(sum(tem_LTR[,3]-tem_LTR[,2])+dim(tem_LTR)[1])/(LTRdensity[i,3]-LTRdensity[i,2])
  print(i)
}
LTRdensity$Chr<-gsub("scaffold_","Chr",LTRdensity$Chr)
LTRdensity$Start<-LTRdensity$Start/1000000
LTRdensity$End<-LTRdensity$End/1000000
LTR_colors <- colorRampPalette(c("white", "#ff3000"))(100)
LTR_colfun <- colorRamp2(
  breaks = seq(min(LTRdensity$Density), max(LTRdensity$Density), length.out = 100),
  col = LTR_colors
)
LTRdensity$Color <- LTR_colfun(LTRdensity$Density)

####_________________________基因密度计算
chr_locs<-read.table("windows.bed") # 读入坐标
gene_data<-read.table("genes_loc.txt")
genedensity<-chr_locs
genedensity$Density=0
colnames(genedensity) <- c("Chr", "Start", "End","Density")
gene_data[,2]<-as.numeric(gene_data[,2])
gene_data[,3]<-as.numeric(gene_data[,3])
for(i in 1:dim(genedensity)[1])
{
  tem_DNA<-gene_data[(genedensity[i,1]==gene_data[,1]) & (gene_data[,2] > genedensity[i,2]) & (gene_data[,3] <= genedensity[i,3]),]
  genedensity[i,4]<-(sum(tem_DNA[,3]-tem_DNA[,2])+dim(tem_DNA)[1])/(genedensity[i,3]-genedensity[i,2])
  print(i)
}
genedensity$Chr<-gsub("scaffold_","Chr",genedensity$Chr)
genedensity$Start<-genedensity$Start/1000000
genedensity$End<-genedensity$End/1000000
gene_colors <- colorRampPalette(c("#f3d0d0ff", "#d62828"))(100)
gene_colfun <- colorRamp2(
  breaks = seq(min(genedensity$Density), max(genedensity$Density), length.out = 100),
  col = gene_colors
)
genedensity$Color <- gene_colfun(genedensity$Density)

#####_________________________重复区域可视化
chr_locs<-read.table("windows.bed") # 读入坐标
DNA_data<- TE_data[!is.na(TE_data$type),c(5,6,7,16)]
DNAdensity<-chr_locs
DNAdensity$Density=0
colnames(DNAdensity) <- c("Chr", "Start", "End","Density")
DNA_data[,2]<-as.numeric(DNA_data[,2])
DNA_data[,3]<-as.numeric(DNA_data[,3])
for(i in 1:dim(DNAdensity)[1])
{
  tem_DNA<-DNA_data[(DNAdensity[i,1]==DNA_data[,1]) & (DNA_data[,2] > DNAdensity[i,2]) & (DNA_data[,3] <= DNAdensity[i,3]),]
  DNAdensity[i,4]<-(sum(tem_DNA[,3]-tem_DNA[,2])+dim(tem_DNA)[1])/(DNAdensity[i,3]-DNAdensity[i,2])
  print(i)
}
DNAdensity$Chr<-gsub("scaffold_","Chr",DNAdensity$Chr)
DNAdensity$Start<-DNAdensity$Start/1000000
DNAdensity$End<-DNAdensity$End/1000000
DNA_colors <- colorRampPalette(c("white", "#4fb0ecff"))(100)
DNA_colfun <- colorRamp2(
  breaks = seq(min(DNAdensity$Density), max(DNAdensity$Density), length.out = 100),
  col = DNA_colors
)
DNAdensity$Color <- DNA_colfun(DNAdensity$Density)




#####_________________________DNA
# chr_locs<-read.table("windows.bed") # 读入坐标
# DNA_data<- TE_data[which("DNA"==TE_data$type),c(5,6,7,16)]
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
# DNA_colors <- colorRampPalette(c("white", "#d62828"))(100)
# DNA_colfun <- colorRamp2(
#   breaks = seq(min(DNAdensity$Density), max(DNAdensity$Density), length.out = 100),
#   col = DNA_colors
# )
# DNAdensity$Color <- DNA_colfun(DNAdensity$Density)

#write.table(LINEdensity,"LINEdensity.txt",row.names=F,col.names=T,quote=F,sep="\t")
#####_________________________保守性分数计算，使用wig文件进行
files<-dir("wig")
dir.create("bed_cons")
for(i in 1:length(files))
{
  tem_data<-read.table( paste0("wig/",files[i]),sep="\t",fill=T)
  tlocs<-c(grep("fixedStep",tem_data[,1]),(dim(tem_data)[1]+1))
  head(tem_data)
  tem_data[tlocs,1] <- tem_data[tlocs,1] %>% sapply(.,function(x) {  unlist(strsplit(x,split=" "))[3]  } ) %>% gsub("start=",">",.)

  out<-c()
  for(j in 1:(length(tlocs)-1) )
  {
    ma<-matrix("",1,4)
    ma[1,1]<-gsub(".wig","",files[i])
    ma[1,2]<-tem_data[tlocs[j],1] %>% gsub(">","",.)
    ma[1,3]<-as.numeric(ma[1,2])+length((tlocs[j]+1):(tlocs[j+1]-1))-1
    ma[1,4]<-tem_data[(tlocs[j]+1):(tlocs[j+1]-1),1] %>% as.numeric(.) %>% sum(.)
    out<-rbind(out,ma)
  }
  write.table(out,paste0("bed_cons/",gsub(".wig","",files[i]),".bed"),row.names=F,col.names=F,quote=F,sep="\t")
  print(i)
}

# 再计算在各个区域内的均值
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
con_colors <- colorRampPalette(c("white", "#480ca8"))(100)
con_colfun <- colorRamp2(
  breaks = seq(min(consdata$meanCons), max(consdata$meanCons), length.out = 100),
  col = con_colors
)
consdata$Color <- con_colfun(consdata$meanCons)
#write.table(consdata,"consdata.txt",row.names=F,col.names=T,quote=F,sep="\t")

# 画图
pdf("circlize2.pdf", width = 8, height = 8)
color = rep("#4f6d7a",11)
n_sectors <- nrow(chr)
gaps <- rep(0.74, n_sectors)  # 创建默认间隔向量
gaps[n_sectors] <- 20  # 将最后一个间隔设置为 20 度（可根据需要调整）
# 使用自定义的 gap.after
circos.par(start.degree = 80, gap.after = gaps, track.margin = c(0,0))
circos.initialize(factors = chr$Chr, xlim = cbind(rep(0, nrow(chr)), chr$lengthMB))

# 第一个 track 用于显示染色体名称和轴
circos.track(ylim = c(0, 1),
    panel.fun = function(x, y) {
    circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1, 
        col = color[CELL_META$sector.numeric.index], border = "black")
    circos.text(CELL_META$xcenter, CELL_META$cell.ylim[2] + mm_y(5), CELL_META$sector.index, 
        facing = "downward",adj = c(1,0),cex = 1)
    circos.axis(h = 1, minor.ticks = 1,
        labels.cex = 0.7)
}, track.height = 0.1, bg.border = NA)

# 第二个 track 用于重复区域区域可视化
circos.track(
  factors = DNAdensity$Chr,  # 指定扇区 (每条染色体)
  ylim = c(0, 10),           # y 轴范围
  track.height = 0.06,      # 轨道高度
  bg.col = NA,              # 背景透明
  bg.border = NA,           # 去掉边框
  panel.fun = function(x, y) {   # 对每个扇区执行
    # 获取当前绘制的染色体
    current_chr <- CELL_META$sector.index
    # 提取该染色体对应的基因密度数据
    chr_data <- DNAdensity[DNAdensity$Chr == current_chr, ]
    # 绘制每个基因密度区间的矩形
    circos.rect(
      xleft = chr_data$Start,   # 矩形左边界
      xright = chr_data$End,    # 矩形右边界
      ybottom = 0,              # 矩形底边
      ytop = 10,                # 矩形顶边（这里可调整高度表示密度）
      col = chr_data$Color,     # 矩形填充颜色，根据 Density 值映射
      border = NA               # 去掉矩形边框
    )
  }
)

# 第三个 track 用于LINE区域可视化
circos.track(
  factors = LINEdensity$Chr,  # 指定扇区 (每条染色体)
  ylim = c(0, 10),           # y 轴范围
  track.height = 0.06,      # 轨道高度
  bg.col = NA,              # 背景透明
  bg.border = NA,           # 去掉边框
  panel.fun = function(x, y) {   # 对每个扇区执行
    # 获取当前绘制的染色体
    current_chr <- CELL_META$sector.index
    # 提取该染色体对应的基因密度数据
    chr_data <- LINEdensity[LINEdensity$Chr == current_chr, ]
    # 绘制每个基因密度区间的矩形
    circos.rect(
      xleft = chr_data$Start,   # 矩形左边界
      xright = chr_data$End,    # 矩形右边界
      ybottom = 0,              # 矩形底边
      ytop = 10,                # 矩形顶边（这里可调整高度表示密度）
      col = chr_data$Color,     # 矩形填充颜色，根据 Density 值映射
      border = NA               # 去掉矩形边框
    )
  }
)

# 第四个 track 用于LTR区域可视化
circos.track(
  factors = LTRdensity$Chr,  # 指定扇区 (每条染色体)
  ylim = c(0, 10),           # y 轴范围
  track.height = 0.06,      # 轨道高度
  bg.col = NA,              # 背景透明
  bg.border = NA,           # 去掉边框
  panel.fun = function(x, y) {   # 对每个扇区执行
    # 获取当前绘制的染色体
    current_chr <- CELL_META$sector.index
    # 提取该染色体对应的基因密度数据
    chr_data <- LTRdensity[LTRdensity$Chr == current_chr, ]
    # 绘制每个基因密度区间的矩形
    circos.rect(
      xleft = chr_data$Start,   # 矩形左边界
      xright = chr_data$End,    # 矩形右边界
      ybottom = 0,              # 矩形底边
      ytop = 10,                # 矩形顶边（这里可调整高度表示密度）
      col = chr_data$Color,     # 矩形填充颜色，根据 Density 值映射
      border = NA               # 去掉矩形边框
    )
  }
)

# 第五个 track 用于基因密度可视化
circos.track(
  factors = genedensity$Chr,  # 指定扇区 (每条染色体)
  ylim = c(0, 10),           # y 轴范围
  track.height = 0.06,      # 轨道高度
  bg.col = NA,              # 背景透明
  bg.border = NA,           # 去掉边框
  panel.fun = function(x, y) {   # 对每个扇区执行
    # 获取当前绘制的染色体
    current_chr <- CELL_META$sector.index
    # 提取该染色体对应的基因密度数据
    chr_data <- genedensity[genedensity$Chr == current_chr, ]
    # 绘制每个基因密度区间的矩形
    circos.rect(
      xleft = chr_data$Start,   # 矩形左边界
      xright = chr_data$End,    # 矩形右边界
      ybottom = 0,              # 矩形底边
      ytop = 10,                # 矩形顶边（这里可调整高度表示密度）
      col = chr_data$Color,     # 矩形填充颜色，根据 Density 值映射
      border = NA               # 去掉矩形边框
    )
  }
)


# 第六个 track 用于保守区域可视化
circos.track(
  factors = consdata$Chr,  # 指定扇区 (每条染色体)
  ylim = c(0, 10),           # y 轴范围
  track.height = 0.06,      # 轨道高度
  bg.col = NA,              # 背景透明
  bg.border = NA,           # 去掉边框
  panel.fun = function(x, y) {   # 对每个扇区执行
    # 获取当前绘制的染色体
    current_chr <- CELL_META$sector.index
    # 提取该染色体对应的基因密度数据
    chr_data <- consdata[consdata$Chr == current_chr, ]
    # 绘制每个基因密度区间的矩形
    circos.rect(
      xleft = chr_data$Start,   # 矩形左边界
      xright = chr_data$End,    # 矩形右边界
      ybottom = 0,              # 矩形底边
      ytop = 10,                # 矩形顶边（这里可调整高度表示密度）
      col = chr_data$Color,     # 矩形填充颜色，根据 Density 值映射
      border = NA               # 去掉矩形边框
    )
  }
)

# 第七个 track 用于GC曲线可视化
circos.track(
  factors = GC_file$Chr,  # 使用 GC_file 中的染色体信息
  ylim = c(0.4,0.5),  # 根据 y 值的范围设置 y 轴范围
  panel.fun = function(x, y) {
    # 获取当前扇形区的名称
    sector.index <- get.cell.meta.data("sector.index")
    # 筛选当前扇形区的数据
    current_data <- GC_file[GC_file$Chr == sector.index, ]
    # 绘制折线
    if(nrow(current_data) > 0) {
      circos.lines(current_data$x, current_data$y, 
                   col = "#dc5713", lwd = 1, type = 'l')
    }
  },track.height = 0.06
)
# 清空 Circos 图的设置
circos.clear()
# 关闭 PDF 输出
dev.off()

# 图例绘制
gene_colfun <- colorRamp2(
  breaks = seq(min(genedensity$Density), max(genedensity$Density), length.out = 100),
  col = gene_colors
)



library(ComplexHeatmap)
library(circlize)
library(grid)

# 重复序列密度图例
DNA_col_fun = colorRamp2(c(min(DNAdensity$Density), max(DNAdensity$Density)), 
                          c("white", "#4fb0ecff"))
lgd_DNA = Legend(title = "Repeat Density", 
               col_fun = DNA_col_fun,
               direction = "horizontal",
               at = c(min(DNAdensity$Density), max(DNAdensity$Density)),
               labels = c(round(min(DNAdensity$Density),2),
               round(max(DNAdensity$Density),2)))

# LINE序列密度图例
LINE_col_fun = colorRamp2(c(min(LINEdensity$Density), max(LINEdensity$Density)), 
                          c("white", "#0b5351"))
lgd_LINE = Legend(title = "LINE Density", 
               col_fun = LINE_col_fun,
               direction = "horizontal",
               at = c(min(LINEdensity$Density), max(LINEdensity$Density)),
               labels = c(round(min(LINEdensity$Density),2),
               round(max(LINEdensity$Density),2)))

# LTR图例的密度
LTR_col_fun = colorRamp2(c(min(LTRdensity$Density), max(LTRdensity$Density)), 
                          c("white", "#ff3000"))
lgd_LTR = Legend(title = "LTR Density", 
               col_fun = LTR_col_fun,
               direction = "horizontal",
               at = c(min(LTRdensity$Density), max(LTRdensity$Density)),
               labels = c(round(min(LTRdensity$Density),2),
               round(max(LTRdensity$Density),2)))

# 基因密度的图例
gene_col_fun = colorRamp2(c(min(genedensity$Density), max(genedensity$Density)), 
                          c("#f3d0d0ff", "#d62828"))
lgd_gene = Legend(title = "Gene Density", 
               col_fun = gene_col_fun,
               direction = "horizontal",
               at = c(min(genedensity$Density), max(genedensity$Density)),
               labels = c(round(min(genedensity$Density),2),
               round(max(genedensity$Density),2)))

# 保守区域的图例
cons_col_fun = colorRamp2(c(min(consdata$meanCons), max(consdata$meanCons)), 
                          c("white", "#480ca8"))
lgd_cons = Legend(title = "Gene Density", 
               col_fun = cons_col_fun,
               direction = "horizontal",
               at = c(min(consdata$meanCons), max(consdata$meanCons)),
               labels = c(round(min(consdata$meanCons),2),
               round(max(consdata$meanCons),2)),title_position = "rightcenter")

# GC含量
lgd_gc = Legend(
    labels = "GC Content", # 文字标签，建议直接标出范围
    type = "lines",                    # 核心参数：设置为线条类型
    legend_gp = gpar(
        col = "#dc5713",               # 必须与你绘图时的颜色一致
        lwd = 2                        # 线条宽度
    ),
    title_position = "topcenter"       # 标题位置
)


pdf("Legends.pdf", width = 4, height = 12)
pd = packLegend(lgd_DNA,lgd_LINE,lgd_LTR,lgd_gene,lgd_cons,lgd_gc)
grid.newpage()
draw(pd)
dev.off()






# # GC含量密度图可视化
# # 使用 RColorBrewer 提供的 "Blues" 调色板，颜色从浅蓝到中蓝
# library(RColorBrewer)
# pdf("circlize_GC2.pdf", width = 8, height = 8)
# color = rep("#325771",11)
# n_sectors <- nrow(chr)
# gaps <- rep(0.6, n_sectors)  # 创建默认间隔向量
# gaps[n_sectors] <- 20  # 将最后一个间隔设置为 20 度（可根据需要调整）
# # 使用自定义的 gap.after
# circos.par(start.degree = 80, gap.after = gaps)
# circos.initialize(factors = chr$Chr, xlim = cbind(rep(0, nrow(chr)), chr$lengthMB))
# # 第一个 track 用于显示染色体名称和轴
# circos.track(ylim = c(0, 1),
#     panel.fun = function(x, y) {
#     circos.rect(CELL_META$xlim[1], 0, CELL_META$xlim[2], 1, 
#         col = color[CELL_META$sector.numeric.index], border = "black")
#     circos.text(CELL_META$xcenter, CELL_META$cell.ylim[2] + mm_y(5), CELL_META$sector.index, 
#         facing = "downward",adj = c(1,0),cex = 1)
#     circos.axis(h = 1, minor.ticks = 1,
#         labels.cex = 0.7)
# }, track.height = 0.1, bg.border = NA)

# # 第二个 track 用于GC曲线可视化
# circos.track(
#   factors = GC_file$Chr,  # 使用 GC_file 中的染色体信息
#   ylim = c(0.4,0.5),  # 根据 y 值的范围设置 y 轴范围
#   panel.fun = function(x, y) {
#     # 获取当前扇形区的名称
#     sector.index <- get.cell.meta.data("sector.index")
    
#     # 筛选当前扇形区的数据
#     current_data <- GC_file[GC_file$Chr == sector.index, ]
    
#     # 绘制折线
#     if(nrow(current_data) > 0) {
#       circos.lines(current_data$x, current_data$y, 
#                    col = "#dc5713", lwd = 2, type = 'l')
#     }
#   },track.height = 0.1
# )

# # 清空 Circos 图的设置
# circos.clear()
# # 关闭 PDF 输出
# dev.off()




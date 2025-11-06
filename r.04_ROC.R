rm(list = ls())
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/05_ROC/")
library(RColorBrewer)
library(pROC)
library(ggpubr)
library(scales)
library(magrittr)


keycirc1 <- read.table("../02_DEG/05.hubgene_2.txt",header = T,sep = "\t")
key_circ1 <- keycirc1$symbol

circ_ID1 <- read.table('../00_data/06.exp_GSE124389_fpkm.txt',sep = "\t",header = T,row.names = 1)


group <- read.table('../00_data/02.group_GSE124389.txt',sep = "\t",header = T)
group_list <- group$condition

keycirc_group <- circ_ID1 %$% .[match(keycirc1$symbol,rownames(circ_ID1)),]


colnames(keycirc_group) = group_list
keycircRNA <- t(keycirc_group)



#display.brewer.all()
color1 <- brewer.pal(9,"Set1")
color2 <- brewer.pal(8,"Dark2")
color3 <- brewer.pal(8,"Set2")      #此时一共25个颜色供25个基因使用，若基因更多则需要添加调色盘
color_use <- c(color1,color2,color3)    #选择调色盘


pdf(file = "01.train_roc.pdf",width = 10,height = 10)
par(mfrow = c(3,3))             #4乘4模块，根据情况更改此处格局和上一行页面大小
for (i in 1:8){    #16个基因循环写出
  x_color <- c(color2,color3)
  plot.roc(rownames(keycircRNA),keycircRNA[,i],main = colnames(keycircRNA)[i],
           col = x_color[i],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
}
dev.off()

png(file = "01.train_roc.png",width = 10,height = 10,units = 'in',res= 600)
par(mfrow = c(3,3))             #4乘4模块，根据情况更改此处格局和上一行页面大小
for (i in 1:8){    #16个基因循环写出
  x_color <- c(color2,color3)
  plot.roc(rownames(keycircRNA),keycircRNA[,i],main = colnames(keycircRNA)[i],
           col = x_color[i],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
}
dev.off()

if (!dir.exists("gene_train")) {dir.create("gene_train")}
setwd("./gene_train")

j = 1 
x_color <- c(color2,color3)
for (i in key_circ1){    
  
  
  pdf(file = paste0(i,".pdf"),width = 8,height = 8)
  par(mar=c(10,20,3,3))           
  plot.roc(rownames(keycircRNA),keycircRNA[,j],main = i,
           col = x_color[j],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
  
  dev.off()
  
  png(file = paste0(i,".png"),width = 8,height = 8,units = 'in',res= 600)
  par(mar=c(1,1,1,1))        
  plot.roc(rownames(keycircRNA),keycircRNA[,j],main = i,
           col = x_color[j],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
  
  dev.off()
  
  j <- j+1
  
}


#验证集-------------------------------------------------------------------------------------

circ_ID1 <- read.table("../00_data/06.exp_GSE108110.txt",header = T,sep = "\t",row.names = 1)

group <- read.table("../00_data/02.group_GSE108110.txt",header = T,sep = "\t",row.names = 1)
group_list <- group$condition



keycirc_group <- circ_ID1 %$% .[match(keycirc1$symbol,rownames(circ_ID1)),]


colnames(keycirc_group) = group_list
keycircRNA <- t(keycirc_group)

# keycircRNA <- keycircRNA[,-c(4,7)]

#display.brewer.all()
color1 <- brewer.pal(9,"Set1")
color2 <- brewer.pal(8,"Dark2")
color3 <- brewer.pal(8,"Set2")      #此时一共25个颜色供25个基因使用，若基因更多则需要添加调色盘
color_use <- c(color1,color2,color3)    #选择调色盘


pdf(file = "02.verify_roc.pdf",width = 10,height = 10)
par(mfrow = c(3,3))             #4乘4模块，根据情况更改此处格局和上一行页面大小
for (i in 1:8){    #16个基因循环写出
  x_color <- c(color2,color3)
  plot.roc(rownames(keycircRNA),keycircRNA[,i],main = colnames(keycircRNA)[i],
           col = x_color[i],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
}
dev.off()

png(file = "02.verify_roc.png",width = 10,height = 10,units = 'in',res= 600)
par(mfrow = c(3,3))             #4乘4模块，根据情况更改此处格局和上一行页面大小
for (i in 1:8){    #16个基因循环写出
  x_color <- c(color2,color3)
  plot.roc(rownames(keycircRNA),keycircRNA[,i],main = colnames(keycircRNA)[i],
           col = x_color[i],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
}
dev.off()

if (!dir.exists("gene_verify")) {dir.create("gene_verify")}
setwd("./gene_verify")

j = 1 
x_color <- c(color2,color3)
for (i in key_circ1){    
  
  
  pdf(file = paste0(i,".pdf"),width = 8,height = 8)
  par(mar=c(10,20,3,3))           
  plot.roc(rownames(keycircRNA),keycircRNA[,j],main = i,
           col = x_color[j],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
  
  dev.off()
  
  png(file = paste0(i,".png"),width = 8,height = 8,units = 'in',res= 600)
  par(mar=c(1,1,1,1))        
  plot.roc(rownames(keycircRNA),keycircRNA[,j],main = i,
           col = x_color[j],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
  
  dev.off()
  
  j <- j+1
}


#验证集-------------------------------------------------------------------------------------
keycirc1 <- read.table("../01_DEG/05.hubgene_1.txt",header = T,sep = "\t")
# keycirc1 <- read.table("symbol1.txt",header = T,sep = "\t")
key_circ1 <- keycirc1$symbol

circ_ID1 <- read.table("../00_data/06.exp_GSE53795.txt",header = T,sep = "\t",row.names = 1)


group <- read.table("../00_data/02.group_GSE53795.txt",header = T,sep = "\t",row.names = 1)
group_list <- group$condition

keycirc_group <- circ_ID1 %$% .[match(keycirc1$symbol,rownames(circ_ID1)),]


colnames(keycirc_group) = group_list
keycircRNA <- t(keycirc_group)

# keycircRNA <- keycircRNA[,-c(2,4)]

#display.brewer.all()
color1 <- brewer.pal(9,"Set1")
color2 <- brewer.pal(8,"Dark2")
color3 <- brewer.pal(8,"Set2")      #此时一共25个颜色供25个基因使用，若基因更多则需要添加调色盘
color_use <- c(color1,color2,color3)    #选择调色盘


pdf(file = "03.GSE53795_roc.pdf",width = 10,height = 10)
par(mfrow = c(3,3))             #4乘4模块，根据情况更改此处格局和上一行页面大小
for (i in 1:8){    #16个基因循环写出
  x_color <- c(color2,color3)
  plot.roc(rownames(keycircRNA),keycircRNA[,i],main = colnames(keycircRNA)[i],
           col = x_color[i],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
}
dev.off()

png(file = "03.GSE53795_roc.png",width = 10,height = 10,units = 'in',res= 600)
par(mfrow = c(3,3))             #4乘4模块，根据情况更改此处格局和上一行页面大小
for (i in 1:8){    #16个基因循环写出
  x_color <- c(color2,color3)
  plot.roc(rownames(keycircRNA),keycircRNA[,i],main = colnames(keycircRNA)[i],
           col = x_color[i],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
}
dev.off()

if (!dir.exists("gene_GSE53795")) {dir.create("gene_GSE53795")}
setwd("./gene_GSE53795")
j = 1 
x_color <- c(color2,color3)
for (i in key_circ1){    
  
  
  pdf(file = paste0(i,".pdf"),width = 8,height = 8)
  par(mar=c(10,20,3,3))           
  plot.roc(rownames(keycircRNA),keycircRNA[,j],main = i,
           col = x_color[j],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
  
  dev.off()
  
  png(file = paste0(i,".png"),width = 8,height = 8,units = 'in',res= 600)
  par(mar=c(1,1,1,1))        
  plot.roc(rownames(keycircRNA),keycircRNA[,j],main = i,
           col = x_color[j],print.auc = T,percent = F,cex.axis = 1.8,cex.main = 2,
           cex.lab = 2, print.auc.ce = 2)
  
  dev.off()
  
  j <- j+1
}


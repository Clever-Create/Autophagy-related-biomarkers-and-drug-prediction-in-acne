rm(list = ls())
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/02_DEG/")
library(DESeq2)
data1 <- read.table("../00_data/06.exp_GSE124389_count.txt",sep = "\t",check.names = F)
coldata <- read.table("../00_data/02.group_GSE124389.txt",header = T,sep = "\t")
table(coldata$condition)


dds <- DESeqDataSetFromMatrix(countData = data1, colData = coldata, design = ~ condition)
dds = dds[rownames(counts(dds)) > 1,]
dds<-estimateSizeFactors(dds)
##提取标准化后的数据 
#normalized_counts <- counts(dds,normalized=T) 
# dds <- DESeqDataSetFromMatrix(countData = data1, colData = coldata, design = ~ condition)
dds<-DESeq(dds)
## 提取差异结果
res =results(dds, contrast = c("condition","Acne","Control"))
res =res[order(res$padj),]
head(res)
summary(res)
table(res$padj<0.05)
DEG <- subset(res, padj < 0.05 & abs(log2FoldChange) >1 )
DEG<-as.data.frame(res)
DEG<-na.omit(DEG)
dim(DEG)
head(DEG)
## 添加change列
logFC_cutoff<-0.5
DEG$change=as.factor(
  ifelse(DEG$pvalue<0.05&abs(DEG$log2FoldChange)>logFC_cutoff,
         ifelse(DEG$log2FoldChange>logFC_cutoff,'UP','DOWN'),'NOT'))
table(DEG$change)
# DOWN   NOT    UP 
# 2640 14099  2042 
# inter <- read.table("../01_DEG/01.DEG_all.txt",sep = "\t",check.names = F,header = T)
# DEG <- inter
# rownames(DEG) <- DEG$GeneSymbol
# cg = rownames(DEG)[DEG$change !="NOT"]
# sig_diff <- DEG[cg,]
sig_diff <- subset(DEG,
                   DEG$pvalue < 0.05 & abs(DEG$log2FoldChange) >= logFC_cutoff)
sig_diff$GeneSymbol <- rownames(sig_diff)
# sig_diff <- merge(sig_diff,SMG,by = "id")
# sig_diff<- sig_diff[,-1]
# sig_diff <- sig_diff[order(sig_diff$change),]
# train_exp <- train_exp[,group$sample]
## 5044
DEG_write <- cbind(GeneSymbol=rownames(DEG), DEG)
up1 = rownames(DEG)[DEG$change =="UP"]
down1 = rownames(DEG)[DEG$change =="DOWN"]
write.table(DEG_write, file = "01.DEG_all_GSE124389.txt",
            quote = F,
            sep = "\t",
            row.names = F)

write.table(sig_diff, file = "02.DEG_sig_GSE124389.txt",
            quote = F,
            sep = "\t",
            row.names = F)

##热图##---------------------------------------------------------------------
data2 <- read.table("../00_data/06.exp_GSE124389_fpkm.txt",sep = "\t",header = T,check.names = F)
sig_diff <- sig_diff[order(sig_diff$log2FoldChange), ]   #对差异基因的p值进行从小到大的排序
diff <- data2[sig_diff$GeneSymbol,]
library(limma)
diff1 <-normalizeBetweenArrays(t(diff))
diff1 <- t(diff1)
# #高表达的基因中，选择fdr值最小的
# up.genes <- head(sig_diff$GeneSymbol[which(sig_diff$change == "UP")], 10)
# #低表达的基因中，选择fdr值最小的
# down.genes <- head(sig_diff$GeneSymbol[which(sig_diff$change == "DOWN")], 10)
# #将up.genes和down.genes合并，并加入到Label中
# DEG.top.genes <- c(as.character(up.genes), as.character(down.genes))
# diff1<- diff1[DEG.top.genes,]
rownames(sig_diff) <- sig_diff$GeneSymbol
# sig_diff1<- sig_diff[DEG.top.genes,]
train_group2 <- coldata[,2]
annotation_col=data.frame(group=train_group2)
rownames(annotation_col)=colnames(diff1)
annotation_row=data.frame(sig_diff$change)
rownames(annotation_row)=rownames(diff1)
colnames(annotation_row) <- " "
library(pheatmap)
ann_colors = list(
  group = c(Control="#66C2A5",Acne="#FC8D62"),
  ` `=c(UP="#F59D14",DOWN="#1645A8")
)

pheatmap(diff,
         annotation_col=annotation_col,
         annotation_row=annotation_row,
         annotation_colors=ann_colors,
         scale = "row",
         show_rownames = F,
         show_colnames =F,
         border_color = NA,
         color = colorRampPalette(c("navy", "white", "red"))(50),
         cluster_cols =F,
         cluster_rows =F,
         fontsize = 10,
         fontsize_row=10,
         fontsize_col=3)
dev.off()
{
  library(ggnewscale)
  sig_diff <- sig_diff[order(sig_diff$log2FoldChange), ]  #对差异基因的p值进行从小到大的排序
  
  #低表达的基因中，选择fdr值最小的
  down.genes <- head(sig_diff$GeneSymbol[which(sig_diff$change == "DOWN")], 10)
  
  sig_diff <- sig_diff[order(sig_diff$log2FoldChange,decreasing=T), ]  #对差异基因的p值进行从小到大的排序
  #高表达的基因中，选择fdr值最小的
  up.genes <- head(sig_diff$GeneSymbol[which(sig_diff$change == "UP")], 10)
  #将up.genes和down.genes合并，并加入到Label中
  deg.top.genes <- c(as.character(up.genes), as.character(down.genes))
  
  diff=data2[rownames(sig_diff),]
  diff=normalizeBetweenArrays(t(diff))
  diff <- as.data.frame(t(diff))
  
  diff <- diff[deg.top.genes,]
  train_group2 <- coldata[,2]
  annotation_col=data.frame(group=train_group2)
  rownames(annotation_col)=colnames(diff) 
  topgene<- sig_diff[deg.top.genes,]
  annotation_row=data.frame(topgene$change)
  rownames(annotation_row)=rownames(topgene)
  colnames(annotation_row) <- " "
  annotation_col$group <- factor(annotation_col$group,levels = c("Control","Acne"))
  
  
  
  library(reshape2)
  diff$gene <- rownames(diff)
  diff <- melt(diff)
  
  # 取一个样本用作标签
  res <- diff %>% filter(variable  == 'GSM3530927')
  
  res$ang<-NA
  
  res$ang[1]<-30
  for (i in (2:nrow(annotation_row))){
    res$ang[i]<-  res$ang[i-1]-c(360/24)
  }
  
  # 根据角度确定朝向的方向
  res$hjust <- 0
  res$hjust[which(res$ang < -90)] <- 1
  res$ang[which(res$ang < -90)] <- (180+res$ang)[which(res$ang < -90)]
  # # 计算角度
  # res$ang <- seq(from = (360/nrow(res)) / 1.5,
  #                to = (1.5* (360/nrow(res))) - 360,
  #                length.out = nrow(res)) + 80
  
  # # 根据角度确定朝向的方向
  # res$hjust <- 0
  # res$hjust[which(res$ang < -90)] <- 1
  # res$ang[which(res$ang < -90)] <- (180+res$ang)[which(res$ang < -90)]
  # 添加Y轴数值
  diff$var <- rep(1:nrow(annotation_row),nrow(annotation_col))
  range(diff$value)
  median(diff$value)
  # diff$value <- log2(diff$value+1)
  # diff$value <- log2(diff$value+1)
  # diff$value <- log2(diff$value+1)
  # diff$value <- log2(diff$value+1)
  # diff$value[ diff$value>1] <- 1
  range <- median(diff$value)-range(diff$value)[1]
  range <- range/4
  diff$value <- ifelse(diff$value>median(diff$value)+range,median(diff$value)+range,
                       ifelse(diff$value<median(diff$value)-range/4,median(diff$value)-range/4,diff$value))
  p <-  ggplot() +   geom_bar(data = annotation_row,stat = 'identity',
                              aes(x = 1:nrow(annotation_row),y = -1,fill = ` `),
                              width = 1,
                              color = NA) + 
    scale_fill_manual(name = ' ',
                      values = c(UP="#FC8D62",DOWN="#66C2A5"))+ 
    new_scale("fill") +
    geom_bar(data = annotation_col,stat = 'identity',
             aes(x = 0.25,y = 1,fill = group),
             width = 0.5,
             color = NA) +
    scale_fill_manual(name = 'group',
                      values = c(Acne="#F59D14",Control="#1645A8"))+
    new_scale("fill") +
    geom_tile(data = diff[which(diff$variable == coldata$sample[1]),],
              aes_string(x = 1:nrow(annotation_row),y = 0.5,fill = diff[which(diff$variable == coldata$sample[1]),]$value),
              color = 'white') 
  
  
  p
  for (i in 2:nrow(annotation_col)) {
    
    
    p <- p+geom_tile(data = diff[which(diff$variable == coldata$sample[i]),],
                     aes_string(x = 1:nrow(annotation_row),y = i-0.5,fill = diff[which(diff$variable == coldata$sample[i]),]$value),
                     color = 'white') 
  }
  p<- p+
    # scale_fill_gradientn(colors = c(colorRampPalette(colors = c("#3C8DAD","white"))(length(seq(0.191,0.451,by=0.001))),colorRampPalette(colors = c("white","#FF6767"))(length(seq(0.452,4.324,by=0.001))))) +
    scale_fill_gradient2(name=" ",
                         midpoint = median(diff$value),
                         low = '#3C8DAD',
                         mid = "white",
                         high = '#FF6767') +
    coord_polar(theta = 'x') +
    theme_void() +
    xlim(-4,nrow(annotation_row)+1) +
    geom_text(data = res,
              aes(x = as.numeric(rownames(res)),
                  y = 15,
                  label = gene, angle = ang, hjust = hjust),
              size = 2.5)+
    ylim(-4,nrow(annotation_col)+10)
  ggsave("03.heat_GSE124389.pdf", p, width = 8, height = 8)
  ggsave("03.heat_GSE124389.png", p, width = 8, height = 8)
}

##火山图
{
  
  DEG$Symbols <- rownames(DEG)
  up_DEG <- DEG[which(DEG$change == "UP"),]
  up_DEG <- up_DEG[order(-up_DEG$log2FoldChange, up_DEG$padj),]
  down_DEG <- DEG[which(DEG$change == "DOWN"),]
  down_DEG <- down_DEG[order(down_DEG$log2FoldChange, down_DEG$padj),]
  data_repel <- rbind(up_DEG[1:10,], down_DEG[1:10,])
  ## 火山图 
  library(ggplot2)
  library(ggrepel)
  
  DEG$change <- factor(DEG$change, levels =  c("UP", "NOT", "DOWN"))
  max_lfc <- max(DEG$log2FoldChange)
  min_lfc <- min(DEG$log2FoldChange)
  # DEG <- DEG[-c(1:3),]
  max_adj.P.Val <- round(max(-log10(DEG$padj)))
  # bk <- seq(0, (max_adj.P.Val), (max_adj.P.Val %/% 5))
  # bk <- append(bk, -log10(0.05), 1)
  # 
  ggplot(data = DEG,
         aes(x = log2FoldChange,
             y = -log10(pvalue), 
             colour = change)) +
    scale_color_manual(values = c("#FC8D62", "#7b7c7d","#66C2A5")) +
    geom_point(size = 2, alpha = 0.6, na.rm=T) +
    scale_x_continuous(limits = c(min_lfc*1.5, max_lfc*1.5)) +
    # scale_x_continuous(limits = c(-9, 9)) +
    # scale_y_continuous(breaks = bk, labels = c(0,"adj.P.Val = 0.05", bk[3:length(bk)])) +
    # scale_y_continuous(breaks = bk) +
    # ylim(0,50) +
    # xlim(-2,3) +
    geom_label_repel(
      data = data_repel[which(data_repel$change=="UP"),],
      aes(label = (data_repel[which(data_repel$change=="UP"),])$Symbols),
      fontface = "italic",
      size = 3.5,
      color = "#FC8D62",
      segment.color = "grey",
      segment.size =0.5,
      segment.alpha = 0.5,
      show.legend = F,
      direction = "y",
      hjust = 0,
      max.overlaps = 20,
      xlim = c(max_lfc + max_lfc/6, max_lfc + max_lfc/2),
      ylim = c(1, max_adj.P.Val * 1.4)
    ) +
    geom_label_repel(
      data = data_repel[which(data_repel$change=="DOWN"),],
      aes(label = (data_repel[which(data_repel$change=="DOWN"),])$Symbols),
      fontface = "italic",
      size = 3.5,
      color = "#66C2A5",
      segment.color = "grey",
      segment.size = 0.5,
      segment.alpha = 0.5,
      show.legend = F,
      direction = "y",
      hjust = 0,
      max.overlaps =20,
      xlim = c(min_lfc + min_lfc/6, min_lfc + min_lfc/2),
      ylim = c(1, max_adj.P.Val * 1.4)
    ) +
    geom_hline(yintercept = -log10(0.05),lty = 4,col = "darkgray",lwd = 0.6) +
    geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff),lty = 4,col = "darkgray",lwd = 0.6) +
    theme_bw(base_size = 12) +
    theme(legend.justification = c(1,1),
          legend.position = c(1,1),
          legend.background = element_rect(fill = "white", color = "black", size = 0.2),
          panel.grid = element_blank(),
          legend.title = element_blank(),
          legend.text = element_text(face="bold",color="black",size=12),
          plot.title = element_text(hjust = 0.5, face = "bold",color = "black",size = 18),
          axis.text.x = element_text(face = "bold",color = "black",size = 12),
          axis.text.y = element_text(face = "bold",color = "black",size = 12),
          axis.title.x = element_text(face = "bold",color = "black",size = 18),
          axis.title.y = element_text(face = "bold",color = "black",size = 18),
          plot.subtitle = element_text(hjust = 0.5, size = 12, face = "italic", colour = "black")) +
    theme(text = element_text()) +
    labs(x = "log2 (fold change)",y = "-log10 (P.Value)",
         title = "Acne vs Control",
         subtitle = paste(sprintf('P.Value: %.2f;', 0.05),
                          sprintf('log2 (FoldChange): %.2f;', logFC_cutoff),
                          sprintf('Up: %1.0f; Down: %1.0f;', dim(up_DEG)[1], dim(down_DEG)[1]),
                          sprintf('Total: %1.0f', dim(DEG)[1])))
  ggsave('04.volcano_GSE124389.png',width=10,height=8)
  ggsave('04.volcano_GSE124389.pdf',width=10,height=8)
}
library(ggpubr)
library(ggthemes)
DEG$logP <- -log10(DEG$padj)
ggscatter(DEG, x = "log2FoldChange", y = "logP",
          color = "change",
          palette = c("blue", "black", "red"),
          size = 1,
          # label = sig_diff$Label,
          font.label = 8,
          repel = T,
          xlab = "log2FoldChange",
          ylab = "-log10(Adjust P-value)") +
  theme_base() +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed")
ggsave('04.volcano.png', width = 8, height = 6)
ggsave('04.volcano.pdf', width = 8, height = 6)
dev.off()

#-----------------------
library(limma)
library(pheatmap)

#1:20 21:82 83:132 133:196
train_exp<-read.table('../00_data/06.exp_GSE53795.txt',sep = "\t",header = T,row.names = 1)

train_group<-read.table('../00_data/02.group_GSE53795.txt',sep = "\t",header = T)

table(train_group$condition)
# modgene <- read.table('Efferocytosis.txt',sep = "\t",header = T)
# train_exp <- train_exp[modgene$id,]
# train_exp <- na.omit(train_exp)
group2 <- train_group
colnames(train_group)
colnames(group2)<-c('id','label')
gsva_exp<-train_exp[,group2$id]
all(colnames(gsva_exp) == group2$id)
dim(gsva_exp)
#12645 24
group<- group2$label %>% as.factor()
design <- model.matrix(~0 + group)
rownames(design) <- colnames(gsva_exp)
colnames(design) <- levels(group)
compare<- makeContrasts("Acne-Control", levels = design)

fit <- lmFit(train_exp, design)
fit2 <- contrasts.fit(fit ,compare)
fit3 <- eBayes(fit2)
deg <- topTable(fit3, coef = 1, number = Inf)
# deg<-read.table('01.deg_ALL.txt',sep = "\t",header = T)
##标记上下调基因
logFC=0.5
P.Value = 0.05
k1 = (deg$P.Value < P.Value)&(deg$logFC < -logFC)
k2 = (deg$P.Value < P.Value)&(deg$logFC > logFC)
deg$change = ifelse(k1,"down",ifelse(k2,"up","stable"))
table(deg$change)
cg = rownames(deg)[deg$change !="stable"]
up2 = rownames(deg)[deg$change =="up"]
down2 = rownames(deg)[deg$change =="down"]
sig_diff <- deg[cg,]
deg$sample <- rownames(deg)
write.table(deg,file="01.deg_ALL_108110.txt",sep="\t",quote=F)
write.table(sig_diff,file="02.deg_SIG_108110.txt",sep="\t",quote=F)

##热图##
sig_diff <- sig_diff[order(sig_diff$logFC), ]  #对差异基因的p值进行从小到大的排序

# diff1 <- scale(diff)
sig_diff$GeneSymbol <- rownames(sig_diff)

#低表达的基因中，选择fdr值最小的
down.genes <- head(sig_diff$GeneSymbol[which(sig_diff$change == "down")], 20)

sig_diff <- sig_diff[order(sig_diff$logFC,decreasing=T), ]  #对差异基因的p值进行从小到大的排序
#高表达的基因中，选择fdr值最小的
up.genes <- head(sig_diff$GeneSymbol[which(sig_diff$change == "up")], 20)
#将up.genes和down.genes合并，并加入到Label中
deg.top.genes <- c(as.character(up.genes), as.character(down.genes))
diff=train_exp[rownames(sig_diff),]
train_group2 <- train_group[,2]
sig_diff <- sig_diff[order(sig_diff$logFC), ]  
sig_diff1<- sig_diff[deg.top.genes,]
# diff=train_exp[rownames(sig_diff),diff]
annotation_col=data.frame(group=train_group2)
rownames(annotation_col)=colnames(diff) 
annotation_row=data.frame(sig_diff$change)
rownames(annotation_row)=rownames(sig_diff)
colnames(annotation_row) <- " "
ann_colors = list(
  group = c(Control="#FC8D62",Acne="#66C2A5")
)
pdf('03.heatmap.pdf',w=8,h=6)
pheatmap(diff,
         annotation_col=annotation_col,
         annotation_row=annotation_row,
         annotation_colors=ann_colors,
         scale = "row",
         show_rownames = F,
         show_colnames =F,
         border_color = NA,
         color = colorRampPalette(c("navy", "white", "red"))(50),
         cluster_cols =F,
         cluster_rows =F,
         fontsize = 10,
         fontsize_row=10,
         fontsize_col=3)
dev.off()
png('03.heatmap.png',w=8,h=6,units="in", res=600)
pheatmap(diff,
         annotation_col=annotation_col,
         annotation_row=annotation_row,
         annotation_colors=ann_colors,
         scale = "row",
         show_rownames = T,
         show_colnames =F,
         border_color = NA,
         color = colorRampPalette(c("navy", "white", "red"))(50),
         cluster_cols =F,
         cluster_rows =F,
         fontsize = 10,
         fontsize_row=10,
         fontsize_col=3)
dev.off()
{
  library(ggnewscale)
  sig_diff <- sig_diff[order(sig_diff$logFC), ]  #对差异基因的p值进行从小到大的排序
  
  #低表达的基因中，选择fdr值最小的
  down.genes <- head(sig_diff$GeneSymbol[which(sig_diff$change == "down")], 10)
  
  sig_diff <- sig_diff[order(sig_diff$logFC,decreasing=T), ]  #对差异基因的p值进行从小到大的排序
  #高表达的基因中，选择fdr值最小的
  up.genes <- head(sig_diff$GeneSymbol[which(sig_diff$change == "up")], 10)
  #将up.genes和down.genes合并，并加入到Label中
  deg.top.genes <- c(as.character(up.genes), as.character(down.genes))
  
  diff=train_exp[rownames(sig_diff),]
  diff=normalizeBetweenArrays(t(diff))
  diff <- as.data.frame(t(diff))
  
  diff <- diff[deg.top.genes,]
  train_group2 <- train_group[,2]
  annotation_col=data.frame(group=train_group2)
  rownames(annotation_col)=colnames(diff) 
  topgene<- sig_diff[deg.top.genes,]
  annotation_row=data.frame(topgene$change)
  rownames(annotation_row)=rownames(topgene)
  colnames(annotation_row) <- " "
  annotation_col$group <- factor(annotation_col$group,levels = c("Control","Acne"))
  
  
  
  
  diff$gene <- rownames(diff)
  diff <- melt(diff)
  
  # 取一个样本用作标签
  res <- diff %>% filter(variable  == 'GSM1300911')
  
  res$ang<-NA
  
  res$ang[1]<-30
  for (i in (2:nrow(annotation_row))){
    res$ang[i]<-  res$ang[i-1]-c(360/24)
  }
  
  # 根据角度确定朝向的方向
  res$hjust <- 0
  res$hjust[which(res$ang < -90)] <- 1
  res$ang[which(res$ang < -90)] <- (180+res$ang)[which(res$ang < -90)]
  # # 计算角度
  # res$ang <- seq(from = (360/nrow(res)) / 1.5,
  #                to = (1.5* (360/nrow(res))) - 360,
  #                length.out = nrow(res)) + 80
  
  # # 根据角度确定朝向的方向
  # res$hjust <- 0
  # res$hjust[which(res$ang < -90)] <- 1
  # res$ang[which(res$ang < -90)] <- (180+res$ang)[which(res$ang < -90)]
  # 添加Y轴数值
  diff$var <- rep(1:nrow(annotation_row),nrow(annotation_col))
  range(diff$value)
  median(diff$value)
  # diff$value <- log2(diff$value+1)
  # diff$value <- log2(diff$value+1)
  # diff$value <- log2(diff$value+1)
  # diff$value <- log2(diff$value+1)
  # diff$value[ diff$value>1] <- 1
  diff$value <- ifelse(diff$value>median(diff$value)+median(diff$value),median(diff$value)+median(diff$value),
                       ifelse(diff$value<median(diff$value)-median(diff$value),median(diff$value)-median(diff$value),diff$value))
  p <-  ggplot() +   geom_bar(data = annotation_row,stat = 'identity',
                              aes(x = 1:nrow(annotation_row),y = -1.5,fill = ` `),
                              width = 1,
                              color = NA) + 
    scale_fill_manual(name = ' ',
                      values = c(up="#FC8D62",down="#66C2A5"))+ 
    new_scale("fill") +
    geom_bar(data = annotation_col,stat = 'identity',
             aes(x = 0.25,y = 1,fill = group),
             width = 0.5,
             color = NA) +
    scale_fill_manual(name = 'group',
                      values = c(Acne="#F59D14",Control="#1645A8"))+
    new_scale("fill") +
    geom_tile(data = diff[which(diff$variable == train_group$sample[1]),],
              aes_string(x = 1:nrow(annotation_row),y = 0.5,fill = diff[which(diff$variable == train_group$sample[1]),]$value),
              color = 'white') 
  
  
  p
  for (i in 2:nrow(annotation_col)) {
    
    
    p <- p+geom_tile(data = diff[which(diff$variable == train_group$sample[i]),],
                     aes_string(x = 1:nrow(annotation_row),y = i-0.5,fill = diff[which(diff$variable == train_group$sample[i]),]$value),
                     color = 'white') 
  }
  p<- p+
    # scale_fill_gradientn(colors = c(colorRampPalette(colors = c("#3C8DAD","white"))(length(seq(0.191,0.451,by=0.001))),colorRampPalette(colors = c("white","#FF6767"))(length(seq(0.452,4.324,by=0.001))))) +
    scale_fill_gradient2(name=" ",
                         midpoint = median(diff$value),
                         low = '#3C8DAD',
                         mid = "white",
                         high = '#FF6767') +
    coord_polar(theta = 'x') +
    theme_void() +
    xlim(-4,nrow(annotation_row)+1) +
    geom_text(data = res,
              aes(x = as.numeric(rownames(res)),
                  y = 25,
                  label = gene, angle = ang, hjust = hjust),
              size = 2.5)+
    ylim(-6,nrow(annotation_col)+10)
  ggsave("03.heat_GSE53795.pdf", p, width = 8, height = 8)
  ggsave("03.heat_GSE53795.png", p, width = 8, height = 8)
}

##火山图
{
  
  deg$Symbols <- rownames(deg)
  up_deg <- deg[which(deg$change == "up"),]
  up_deg <- up_deg[order(-up_deg$logFC, up_deg$adj.P.Val),]
  down_deg <- deg[which(deg$change == "down"),]
  down_deg <- down_deg[order(down_deg$logFC, down_deg$adj.P.Val),]
  data_repel <- rbind(up_deg[1:10,], down_deg[1:10,])
  ## 火山图 
  library(ggplot2)
  library(ggrepel)
  
  deg$change <- factor(deg$change, levels =  c("up", "stable", "down"))
  max_lfc <- max(deg$logFC)
  min_lfc <- min(deg$logFC)
  # max_adj.P.Val <- round(max(-log10(deg$adj.P.Val)))
  # bk <- seq(0, (max_adj.P.Val), (max_adj.P.Val %/% 5))
  # bk <- append(bk, -log10(0.05), 1)
  
  ggplot(data = deg,
         aes(x = logFC,
             y = -log10(P.Value), 
             colour = change)) +
    scale_color_manual(values = c("#FC8D62", "#7b7c7d","#66C2A5")) +
    geom_point(size = 2, alpha = 0.6, na.rm=T) +
    scale_x_continuous(limits = c(min_lfc*1.5, max_lfc*1.5)) +
    # scale_x_continuous(limits = c(-9, 9)) +
    # scale_y_continuous(breaks = bk, labels = c(0,"adj.P.Val = 0.05", bk[3:length(bk)])) +
    # scale_y_continuous(breaks = bk) +
    # ylim(0,50) +
    # xlim(-2,3) +
    geom_label_repel(
      data = data_repel[which(data_repel$change=="up"),],
      aes(label = (data_repel[which(data_repel$change=="up"),])$Symbols),
      fontface = "italic",
      size = 3.5,
      color = "#FC8D62",
      segment.color = "grey",
      segment.size =0.5,
      segment.alpha = 0.5,
      show.legend = F,
      direction = "y",
      hjust = 0.2,#调整基因名在框中的左右位置
      max.overlaps = 20,
      xlim = c(max_lfc + max_lfc/6, max_lfc + max_lfc/2),
      ylim = c(1, 12)
    ) +
    geom_label_repel(
      data = data_repel[which(data_repel$change=="down"),],
      aes(label = (data_repel[which(data_repel$change=="down"),])$Symbols),
      fontface = "italic",
      size = 3.5,
      color = "#66C2A5",
      segment.color = "grey",
      segment.size = 0.5,
      segment.alpha = 0.5,
      show.legend = F,
      direction = "y",
      hjust = 0.2,#调整基因名在框中的左右位置
      max.overlaps =20,
      xlim = c(min_lfc + min_lfc/6, min_lfc + min_lfc/2),
      ylim = c(1.5, 10)
    ) +
    geom_hline(yintercept = -log10(0.05),lty = 4,col = "darkgray",lwd = 0.6) +
    geom_vline(xintercept = c(-logFC, logFC),lty = 4,col = "darkgray",lwd = 0.6) +
    theme_bw(base_size = 12) +
    theme(legend.justification = c(0,1),
          legend.position = c(0,1),
          legend.background = element_rect(fill = "white", color = "black", size = 0.2),
          panel.grid = element_blank(),
          legend.title = element_blank(),
          legend.text = element_text(face="bold",color="black",size=12),
          plot.title = element_text(hjust = 0.5, face = "bold",color = "black",size = 18),
          axis.text.x = element_text(face = "bold",color = "black",size = 12),
          axis.text.y = element_text(face = "bold",color = "black",size = 12),
          axis.title.x = element_text(face = "bold",color = "black",size = 18),
          axis.title.y = element_text(face = "bold",color = "black",size = 18),
          plot.subtitle = element_text(hjust = 0.5, size = 12, face = "italic", colour = "black")) +
    theme(text = element_text()) +
    labs(x = "log2 (fold change)",y = "-log10 (P.Value)",
         title = "Acne vs Control",
         subtitle = paste(sprintf('P.Value: %.2f;', 0.05),
                          sprintf('log2 (FoldChange): %.2f;', logFC),
                          sprintf('Up: %1.0f; Down: %1.0f;', dim(up_deg)[1], dim(down_deg)[1]),
                          sprintf('Total: %1.0f', dim(deg)[1])))
  ggsave('04.volcano_GSE53795.png',width=10,height=8)
  ggsave('04.volcano_GSE53795.pdf',width=10,height=8)
}
library(ggpubr)
library(ggthemes)
deg$logP <- -log10(deg$adj.P.Val)
ggscatter(deg, x = "logFC", y = "logP",
          color = "change",
          palette = c("blue", "black", "red"),
          size = 1,
          # label = sig_diff$Label,
          font.label = 8,
          repel = T,
          xlab = "log2FoldChange",
          ylab = "-log10(Adjust P-value)") +
  theme_base() +
  xlim(-1,1) +
  ylim(0,2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed") +
  geom_vline(xintercept = c(0), linetype = "dashed")
ggsave('04.volcano.png', width = 8, height = 6)
ggsave('04.volcano.pdf', width = 8, height = 6)
dev.off()
#---------------------
#venn
modgene <- read.table('ARGs2.txt',sep = "\t",header = T)
modgene <- modgene %>% distinct(Symbol, .keep_all = T) 
hubgene <- data.frame(symbol=intersect(modgene$id,rownames(sig_diff)))

hubgene1 <- data.frame(symbol=intersect(up1,up2))
hubgene2 <- data.frame(symbol=intersect(down1,down2))
hubgene <- rbind(hubgene1,hubgene2)
hubgene3 <- data.frame(symbol=intersect(modgene$Symbol,hubgene$symbol))

write.table(hubgene3,'05.hubgene_3.txt',sep='\t',row.names = FALSE,quote=F)
library(ggvenn)
mydata<-list('DEGs'=hubgene$symbol,"ARGs"=modgene$Symbol)
{
  library(ggplot2)
  library(ggtext)
}
txt <- data.frame(
  x = c(0),
  y = c(-1.5),
  label = c("CASP1,ALPL,HSPA6,MX1,<br>BAX,KAT6B,FOXO1,SLC3A1"))  
pdf('06.venn.pdf',w=5,h=5)
png('06.venn.png',w=5,h=5,units="in", res=600)
ggvenn(mydata,
       c('DEGs',"ARGs"),
       # fill_color = c("#ffb2b2","#b2e7cb"),
       show_percentage = F,
       stroke_alpha = 0.5,
       stroke_size = 0.3,
       text_size = 4,
       stroke_color="black",
       stroke_linetype="solid",
       # set_name_color=c("#ffb2b2","#b2e7cb"),
       text_color = 'black'
)+
  xlim(-3,3)+
  ylim(-4,2)+
  geom_curve(aes(x = 0, y = -0.2,xend = 0,yend = -1.5),
             arrow = arrow(length = unit(0.07, "inch"),
                           ends="first"),size = 0.3,
             color = "red", curvature = 0) +
  geom_richtext(
    data = txt,
    aes(x, y, label = label),
    hjust = 0.5, vjust = 1,angle = 0,cex=5 )
dev.off()
{
  library(ggvenn)
  mydata<-list('DIANA-microT'=diana_microt$mature_mirna_id,'miRanda'=miranda$mature_mirna_id,"miRDB"=mirdb$mature_mirna_id)
  {
    library(ggplot2)
    library(ggtext)
  }
  txt <- data.frame(
    x = c(0),
    y = c(-2.5),
    label = c("hsa-miR-27b-3p,hsa-miR-27a-3p,<br>hsa-miR-128-3p,hsa-miR-587,<br>hsa-miR-155-5p,hsa-miR-515-5p,<br>hsa-miR-3133,hsa-miR-519e-5p,<br>hsa-miR-466"))  
  pdf('02.venn.pdf',w=6,h=7)
  png('02.venn.png',w=6,h=7,units="in", res=600)
  ggvenn(mydata,
         c('DIANA-microT','miRanda',"miRDB"),
         # fill_color = c("#ffb2b2","#b2e7cb"),
         show_percentage = F,
         stroke_alpha = 0.5,
         stroke_size = 0.3,
         text_size = 4,
         stroke_color="black",
         stroke_linetype="solid",
         # set_name_color=c("#ffb2b2","#b2e7cb"),
         text_color = 'black'
  )+  
    # scale_fill_gradient(low="navy", high="red")+
    xlim(-3,3)+
    ylim(-4,2)+
    geom_curve(aes(x = 0, y = 0,xend = 0,yend = -2.5),
               arrow = arrow(length = unit(0.07, "inch"),
                             ends="first"),size = 0.3,
               color = "red", curvature = -0.5) +
    geom_richtext(
      data = txt,
      aes(x, y, label = label),
      hjust = 0.5, vjust = 1,angle = 0,cex=5 )
  dev.off()
}
#------
pdf('06.venn_up.pdf',w=5,h=5)
png('06.venn_up.png',w=5,h=5,units="in", res=600)
mydata<-list('DEGs1 up'=up1,"DEGs2 up"=up2)
ggvenn(mydata,
       c('DEGs1 up',"DEGs2 up"),
       # fill_color = c("#ffb2b2","#b2e7cb"),
       show_percentage = F,
       stroke_alpha = 0.5,
       stroke_size = 0.5,
       text_size = 4,
       stroke_color="black",
       stroke_linetype="solid",
       # set_name_color=c("#ffb2b2","#b2e7cb"),
       text_color = 'black'
)
dev.off()

#------
pdf('07.venn_down.pdf',w=5,h=5)
png('07.venn_down.png',w=5,h=5,units="in", res=600)
mydata<-list('DEGs1 down'=down1,"DEGs2 down"=down2)
ggvenn(mydata,
       c('DEGs1 down',"DEGs2 down"),
       # fill_color = c("#ffb2b2","#b2e7cb"),
       show_percentage = F,
       stroke_alpha = 0.5,
       stroke_size = 0.5,
       text_size = 4,
       stroke_color="black",
       stroke_linetype="solid",
       # set_name_color=c("#ffb2b2","#b2e7cb"),
       text_color = 'black'
)
dev.off()

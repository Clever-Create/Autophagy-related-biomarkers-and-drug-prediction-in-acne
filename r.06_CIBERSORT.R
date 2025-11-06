rm(list = ls())
setwd("/data/nas3/refinement10/SJZZK-461-5")
if(!dir.exists("08_cibersort")){dir.create("08_cibersort")}
setwd("08_cibersort")


library('devtools')
# devtools::install_github("Moonerss/CIBERSORT")
library(CIBERSORT)
library(ggplot2)
library(reshape2)
library(ggpubr)
library(dplyr)
library(pheatmap)
library(tidyverse)

### 免疫细胞的相对比例分析   ###origin luchunlin/project/03/14------


exp <- read.table("02.exp_GSE124389_fpkm.txt",
                  header = TRUE,       # 第一行是列名
                  sep = "\t",          # 制表符分隔
                  row.names = 1,       # 第一列作为行名（基因名）
                  check.names = FALSE, # 防止列名被修改
                  stringsAsFactors = FALSE)

# 读取 TXT 文件
group <- read.table("03.group_GSE124389.txt",
                    header = TRUE,      # 第一行为列名
                    sep = "\t",         # 制表符分隔
                    row.names = 1,      # 第一列作为行名
                    check.names = FALSE,# 防止列名被修改
                    stringsAsFactors = FALSE)  # 保持字符列为字符型

# 查看前几行
head(group)

colnames(group) <- "Group"
table(group$Group)
#数据检验----
# boxplot(exp_dat,outline=F,notch=F,las=2)
# dev.off()
exp_dat <- exp
gene <- rownames(exp_dat)
exp_dat <- cbind(gene, exp_dat)
exp_dat <- na.omit(exp_dat)
write.table(exp_dat, file = "CIBERSORT_RNA.txt",row.names = F,quote = F,sep = "\t")
source("/data/nas3/zhaoqian/data/Cibersort.R")
results <- CIBERSORT('/data/nas3/zhaoqian/data/LM22.txt', 'CIBERSORT_RNA.txt', perm=1000, QN = F)
write.csv(results, 'CIBERSORT_result.csv')
##画图-----
results <- read.csv("CIBERSORT_result.csv",row.names = 1)
result1 <- data.frame(results)
result1 <- result1[result1$P.value < 0.05, ]
write.csv(result1, 'CIBERSORT_result_sig.csv')



colnames(result1)
result1 <- dplyr::select(result1, -P.value, -Correlation, -RMSE)
result1 <- t(result1) %>% as.data.frame()
result1 <- rownames_to_column(result1, var = 'cell_type')

cibr_res2 <- result1
group$sample <- rownames(group)
library(RColorBrewer)
mypalette <- colorRampPalette(brewer.pal(7,"Paired"))
pdf('01.cibersort.box.pdf',w=10,h=8)
result1 %>%
  gather(sample, fraction, -cell_type) %>%
  merge(group,by='sample')%>%
  # 绘制堆积条形图----
ggplot(aes(x=sample, y=fraction, fill=cell_type)) +
  geom_bar(position = 'stack',stat = 'identity')+
  scale_y_continuous(expand = c(0,0))+
  theme_bw()+
  labs(x='',
       y='Relative Percent',
       fill='')+
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = 'top') +
  scale_fill_manual(values = mypalette(22))+
  facet_grid(~Group,scales= "free",space= "free")
dev.off()
png('01.cibersort.box.png',w=10,h=8,units = 'in',res = 600)
result1 %>%
  gather(sample, fraction, -cell_type) %>%
  merge(group,by='sample')%>%
  # 绘制堆积条形图-----
ggplot(aes(x=sample, y=fraction, fill=cell_type)) +
  geom_bar(position = 'stack',stat = 'identity')+
  scale_y_continuous(expand = c(0,0))+
  theme_bw()+
  labs(x='',
       y='Relative Percent',
       fill='')+
  theme(axis.text.x = element_blank(),
        axis.ticks.x = element_blank(),
        legend.position = 'top') +
  scale_fill_manual(values = mypalette(22))+
  facet_grid(~Group,scales= "free",space= "free")
dev.off()

library(corrplot)
res.cibersort2 <- result1%>%column_to_rownames(var = 'cell_type')
keep <- rowSums(res.cibersort2>0)>=floor(0.10*ncol(res.cibersort2))
# rowSums(res.cibersort2 > 0)
res.cibersort2 <- res.cibersort2[keep,]
res <- res.cibersort2 
res <- res %>% t() %>% as.data.frame()
testRes = cor.mtest(res, method="spearman",conf.level = 0.95)
r<-cor(res, method="spearman")
write.csv(r,'02.Coef_immune_cell.csv',quote=F)
write.csv(testRes$p,'02.Pvalue_immune_cell.csv',quote=F)

col <- colorRampPalette( c("#0072B5", 'white', "#BC3C29"),alpha = TRUE)
pdf(width=17,height=13,file='03.corrplot_immune_cell.pdf',bg='white')    
par(pin = c(4,4), mar = c(6,6,6,5),family='Times',font=2,cex.axis=4) 
corrplot(r, method = "color",col=col(100), 
         tl.col = "black", tl.cex = 1.5, tl.srt = 45,tl.pos = "lt",
         p.mat = testRes$p, diag = T, type = 'upper',
         sig.level = c(0.001, 0.01, 0.05), pch.cex = 1.5,
         insig = 'label_sig', pch.col = 'grey20', order = 'AOE')
corrplot(r, method = "pie", type = "lower",col=col(100),
         tl.col = "n", tl.cex = 1.5, tl.pos = "n",order = 'AOE',
         add = T)
dev.off()

png(width=17,height=13,file='03.corrplot_immune_cell.png',bg='white',units='in',res=600)     
par(pin = c(4,4), mar = c(6,6,6,5),family='Times',font=2,cex.axis=4) 
corrplot(r, method = "color",col=col(100), 
         tl.col = "black", tl.cex = 1.5, tl.srt = 45,tl.pos = "lt",
         p.mat = testRes$p, diag = T, type = 'upper',
         sig.level = c(0.001, 0.01, 0.05), pch.cex = 1.5,
         insig = 'label_sig', pch.col = 'grey20', order = 'AOE')
corrplot(r, method = "pie", type = "lower",col=col(100),
         tl.col = "n", tl.cex = 1.5, tl.pos = "n",order = 'AOE',
         add = T)
dev.off()


## 差异-------
##去掉在%的样本中结果为0的细胞
res.cibersort2 <- result1%>%column_to_rownames(var = 'cell_type')
keep <- rowSums(res.cibersort2>0)>=floor(0.10*ncol(res.cibersort2))
res.cibersort2 <- res.cibersort2[keep,]

dat.cibersort <- res.cibersort2 %>% 
  # tibble::column_to_rownames(var = "cell_type") %>% 
  t %>% as.data.frame() %>% 
  tibble::rownames_to_column(var = "sample")
dat.cibersort <- merge(group, dat.cibersort, by = "sample")
# dat.cibersort <- dat.cibersort[,-2]
dat.cibersort2 <- tidyr::gather(dat.cibersort, ImmuneCell, Score, -c("sample", "Group"))
library(rstatix)
library(ggplot2)
library(ggpubr)
colnames(dat.cibersort2)
stat_cibersort <- dat.cibersort2 %>% 
  group_by(ImmuneCell) %>%
  wilcox_test(Score ~ Group) %>% 
  adjust_pvalue(method = "BH") %>%  # method BH == fdr
  add_significance("p")
stat_cibersort
write.csv(stat_cibersort,file = '04.stat.cibersort.csv')
DE.cibersort<-stat_cibersort[which(stat_cibersort$p<0.05),]
write.csv(DE.cibersort,file = '05.DE.cibersort.csv')
colnames(dat.cibersort2)
# violin.cibersort<-dat.cibersort2[dat.cibersort2$ImmuneCell%in%stat_cibersort$ImmuneCell[which(stat_cibersort$p<0.05)],]
violin.cibersort <- dat.cibersort2
violin.cibersort$group <- factor(violin.cibersort$Group,levels = c('Control','Acne'))

cibersort_plot <- ggplot(violin.cibersort, aes(x=group,
                                               y=Score,
                                               fill=group)) +
  geom_violin(trim=F,color="black",aes(fill=group)) + #绘制小提琴图, “color=”设置小提琴图的轮廓线的颜色(#不要轮廓可以设为white以下设为背景为白色，其实表示不要轮廓线)
  #"trim"如果为TRUE(默认值),则将小提琴的尾部修剪到数据范围。如果为FALSE,不修剪尾部。
  stat_boxplot(geom="errorbar",
               width=0.1,
               position = position_dodge(0.9)) +
  geom_boxplot(width=0.2,
               position=position_dodge(0.9),
               outlier.shape = NA,fill='white')+ #绘制箱线图，此处width=0.1控制小提琴图中箱线图的宽窄
  scale_fill_manual(values= c("#0072B5","#BC3C29"), name = "Group")+
  labs(title="Immune Cell", x="", y = "Score",size=20) +
  stat_compare_means(data = violin.cibersort,
                     mapping = aes(group = group),
                     label ="p.signif",
                     method = 'wilcox.test',
                     paired = F,label.x = 1.5) +
  theme_bw()+
  theme(plot.title = element_text(hjust =0.5,colour="black",face="bold",size=18),
        axis.text.x=element_text(angle=0,hjust=,colour="black",face="bold",size=10), 
        axis.text.y=element_text(hjust=0.5,colour="black",face="bold",size=12), 
        axis.title.x=element_text(size=16,face="bold"),
        axis.title.y=element_text(size=16,face="bold"),
        legend.text=element_text(face = "bold", hjust = 0.5,colour="black", size=12),
        legend.title = element_text(face = "bold", size = 12),
        legend.position = "top",
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank())+facet_wrap(~ImmuneCell,scales = "free",nrow = 4) 
cibersort_plot
ggsave(filename = '06.cibersort.plot.pdf',cibersort_plot,w=10,h=10)
ggsave(filename = '06.cibersort.plot.png',cibersort_plot,w=10,h=10,dpi = 600)


violin_dat <- dat.cibersort2
colnames(violin_dat)



library(ggplot2)
library(ggpubr)

# 绘制小提琴+箱线图 + 显著性标注
violin_plot <- ggplot(violin_dat, aes(x = ImmuneCell, y = Score, fill = Group)) +
  # 箱线图误差条
  stat_boxplot(
    geom = "errorbar",
    width = 0.1,
    position = position_dodge(0.9)
  ) +
  # 箱线图（不显示异常值）
  geom_boxplot(
    width = 0.7,
    position = position_dodge(0.9),
    outlier.shape = NA
  ) +
  # 设置填充颜色
  scale_fill_manual(
    values = c("#0072B5", "#BC3C29"),
    name = "Group"
  ) +
  labs(title = '', x = "", y = "Score") +
  # 显著性比较（Wilcoxon检验）
  stat_compare_means(
    data = violin_dat,
    mapping = aes(group = Group),
    label = "p.signif",        # 使用星号标注显著性
    method = "wilcox.test",
    paired = FALSE,
    size = 8             # ⭐ 调整星号大小（单位 mm，建议 6~10）
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(hjust = 0.5, colour = "black", face = "bold", size = 18),
    axis.text.x = element_text(angle = 60, hjust = 1, colour = "black", face = "bold", size = 14),
    axis.text.y = element_text(hjust = 0.5, colour = "black", face = "bold", size = 14),
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold"),
    legend.text = element_text(face = "bold", hjust = 0.5, colour = "black", size = 16),
    legend.title = element_text(face = "bold", size = 16),
    legend.position = "top",
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank()
  )

# 显示图
violin_plot

# 保存 PDF 和 PNG
ggsave(filename = '02.cibersort.plot2.pdf', violin_plot, width = 22, height = 10)
ggsave(filename = '02.cibersort.plot2.png', violin_plot, width = 20, height = 10, dpi = 600)






# ##差异免疫细胞和生物标志物之间的相关性----









rownames(expr) <- expr$symbol
expr <- expr[,-1]
# 保持原来的行名，并且返回数据框格式
hub.gene <- "CTSH"
hub.exp <- expr[hub.gene, , drop = FALSE]

# 查看结果
class(hub.exp)  # 检查是否为 data.frame

library(psych)
expr<-hub.exp
expr <- expr[,rownames(res)]

diff_res <- res.cibersort2[DE.cibersort$ImmuneCell, ] %>% t() %>% as.data.frame()
x<-diff_res
y <-expr[order(rownames(expr),decreasing = F),]%>%t()
d <- corr.test(x,y,use="complete",method = 'spearman')
r <- data.frame(t(d$r))
r$Type<-rownames(r)
write.csv(r,'07.r.csv',quote=F)
r<-melt(r,id='Type')
p <- data.frame(t(d$p))
p$Type<-rownames(p)
#write.csv(p,'p.csv',quote=F)
p<-melt(p,id='Type')
cor<-cbind(r,p)[,c(-4,-5)]
colnames(cor)<-c('Type','cell','correlation','p')
cor$cell<-gsub('.',' ',cor$cell,fix=T)

write.csv(cor,file="07.hubgene_cell_cor.csv",quote=F,row.names=F)


# 对相关系数和p值转换为分类变量
cor$correlation1<- cut(abs(cor$correlation),
                       breaks = c(0, 0.3, 0.5, 0.7, 0.9, 1),
                       labels = c("< 0.3","0.3 - 0.5","0.5 - 0.7","0.7 - 0.9","> 0.9"),
                       right=FALSE)
cor$Pvalue <- cut(cor$p,
                  breaks = c(0, 0.001, 0.01, 0.05, 1),
                  labels = c("< 0.001","< 0.01","< 0.05","> 0.05"),
                  right=FALSE)
# 排序

cor = cor[order(cor$correlation),]
cor$cell= factor(cor$cell)
p <- ggplot(cor, aes(x = correlation, y = cell, color = Pvalue )) +
  scale_color_manual(name="pvalue",
                     values = c("#BC3C29", '#F7F398',"#0072B5", "gray"))+
  geom_segment(aes(x = 0, y =cell, xend = correlation, yend = cell),size = 1) +
  geom_point(aes(size = correlation1))+
  theme_bw()+
  labs(size = "Correlation")+
  theme_bw() + xlab("Correlation coefficient")+ylab("")+
  theme(axis.title.x =element_text(size=20,family = "Times", face = "bold",color='black'),
        axis.text.x =element_text(size=16,family = "Times", face = "bold",color='black'),
        axis.title.y =element_text(size=20,family = "Times", face = "bold",color='black'),
        axis.text.y=element_text(size=16,family = "Times", face = "bold",color='black'),
        strip.text = element_text(size = 16,family = "Times", face = "bold",color='black'),
        plot.title=element_text(size=22,family = "Times", face = "bold",color='black'),
        legend.title=element_text(size=16,family = "Times", face = "bold",color='black'),
        legend.text=element_text(size=14,family = "Times", face = "bold",color='black'),
        legend.position = "right"
  )+  facet_grid(.~Type)

p
ggsave("09.lollipop.pdf",width = 10,height = 6)
ggsave("09.lollipop.png",width = 10,height = 6)

library(ggplot2)
library(ggpubr)
library(ggExtra)
dat.cor <- cor[abs(cor$correlation)>0.3,]

# cnt <- 1

# while (cnt<4) {
#   x=as.numeric(dat.cor[cnt,])
#   y=as.numeric(group$riskScore)
#   
#   library(psych)
#   d <- psych::corr.test(y,x,use="complete",method = 'spearman')
#   r <- data.frame(d$r)
#   p <- data.frame(d$p)
#   # write.table(p,file=paste(rownames(dat.hub)[cnt], "p.xls",sep='_'),sep="\t",quote=F)
#   #  write.table(r,file=paste(rownames(dat.hub)[cnt], "r.xls",sep='_'),sep="\t",quote=F)
#   correlation<-data.frame(rownames(p),r$d.r,p$d.p)
#   colnames(correlation) <- c('gene','Correlation','p.value')
# write.csv(dat.cor,file="gene_cell.cor.csv")
# # rownames(res.cibersort2) <- gsub("."," ",rownames(res.cibersort2),fixed = T)
#   dat <- res.cibersort2[c(6,14),]%>%as.data.frame()
# rownames(dat) <- gsub("..",".",rownames(dat),fixed = T)
#   i=1
#   # for (i in 1:) {
#     gene <- dat.cor$Type[i]
#     cut <- dat.cor$cell[i]
#     cut
#     marker <- as.numeric(t(expr)[,gene])
#     hubgene <- as.numeric(dat[1,])
#     df1 <- cbind(hubgene,marker)%>%as.data.frame()
#     p1 <- ggplot(df1,aes(marker,hubgene))+
#       xlab(gene)+ylab(cut)+
#       geom_point()+geom_smooth(method = 'lm',formula = y~x)+
#       theme_bw()+
#       stat_cor(method = 'spearman',aes(x=marker,y=hubgene))
#     p1
#     p2 <- ggMarginal(p1,type = 'density',xparams = list(fill='orange'),
#                      yparams = list(fill='blue'))
# 
#     p2
#     ggsave(p2,filename = paste0('0',i+9,'.',cut,'-',gene,'.pdf'),w=5,h=5)
#     ggsave(p2,filename = paste0('0',i+9,'.',cut,'-',gene,'.png'),w=5,h=5)
#  i= i+1
#     
# 
# 
# 

symbol <- c("CASP1","ALPL","HSPA6","MX1","BAX","SLC3A1")
y <-na.omit(exp_dat[symbol,])%>%t()
y <- y[-1,]

y <- as.data.frame(apply(y, 2, as.numeric))
x <- as.data.frame(dat.cibersort[,c("Memory.B.cells")])
rownames(x) <- rownames(CIBERSORT)
colnames(x) <- colnames(CIBERSORT)["Memory.B.cells"]


library(psych)
# x<-x[,order(colnames(x),decreasing = F)]
d <- corr.test(x,y,use="complete",method = 'spearman')
r <- data.frame(d$r)
p<- data.frame(d$p)
correlation<-rbind(r,p)
rownames(correlation)<-c('r','p')
write.csv(correlation,'04.correlation.csv',quote=F)

identical(rownames(y),rownames(x))
data<-cbind(x,y)%>%data.frame()
#colnames(data)<-gsub('.',' ',colnames(data),fixed=T)

Cell<-colnames(data)
Cell
colnames(data)


colnames(data)  <- c("Memory.B.cells","CASP1","ALPL","HSPA6","MX1","BAX","SLC3A1")
Cell <-  c("Memory.B.cells","CASP1","ALPL","HSPA6","MX1","BAX","SLC3A1")


p_name <- paste('p',c(1:7),sep='')  # 每次的变量名都含有当前的"gene"。
for (i in c(2:7)){
  # data1<-cbind(data[,c(i,6)],Risk=risk$risk)
  p<-ggplot(data,aes_string(x=Cell[i],y="Memory.B.cells"))+geom_point( size=2,alpha=0.7)+geom_smooth(method = 'lm', formula = y ~ x, se = T,color='blue')+ stat_cor(data=data, method = "spearman")+
    scale_color_manual(values = c("black"))+
    # scale_fill_manual(values =c("black")) +
    # scale_color_manual(values = c("#357EBDFF", "grey"), name = "Risk") +
    theme_bw()+
    theme(axis.title.x = element_text(size = 16, face = "bold",  ),
          axis.title.y = element_text(size = 16, face = "bold",  ),
          axis.text.x = element_text(size = 14, face = "bold",  ),
          axis.text.y = element_text(size = 14, face = "bold",  ),
          legend.text = element_blank(),
          legend.title= element_blank(),
          legend.position = "NULL")+
    labs(y=gsub('.',' ',Cell[1],fixed=T),x= paste0(Cell[i], " expression"))+
    theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())
  assign(p_name[i], p)# 将XXXX_function的结果assign给当前的变量名
  
}
library(cowplot)
P1<-plot_grid(p2,p3,p4,p5,p6,p7,ncol =3,align = "v")   ##align y轴对齐
P1   

pdf('06.corplot.pdf',w=10,h=6)
print(P1)
dev.off()

png('06.corplot.png',w=10,h=6,units='in',res=600)
print(P1)
dev.off()



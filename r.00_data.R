rm(list = ls())
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/00_data/")
library(tidyr)
#GSE124389----------------------------------------------------------------------------------
library(org.Hs.eg.db)
library(GEOquery)
library(dplyr)   #去重复需要
library(lance)
gset<-getGEO("GSE124389",
             destdir = '.',
             GSEMatrix = T,
             getGPL = F)
expr<-as.data.frame(exprs(gset[[1]]))
gpl<-getGEO("GPL570",destdir = '.')
a=gset[[1]]
gpl<-Table(gpl)    
colnames(gpl)
probe2symobl<-gpl %>%
  dplyr::select('ID','Gene Symbol')%>%
  filter('Gene Symbol'!='')%>%
  separate('Gene Symbol',c('symbol','drop'),sep = '///')%>%
  dplyr::select(-drop)
probe2symobl=probe2symobl[probe2symobl$symbol!='',]
dat<-expr
dat$ID<-rownames(dat)
dat$ID<-as.character(dat$ID)
probe2symobl$ID<-as.character(probe2symobl$ID)
dat<-dat %>%
  inner_join(probe2symobl,by='ID')%>% 
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol,everything())%>%     ## 重新排列
  mutate(rowMean=rowMeans(.[grep('GSM',names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol,.keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)    ## 反向选择去除rowMean这一列
# %>%
#   tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除        #最原始表达矩阵
dat <- dat[order(dat[,1],decreasing = F),]  #基因名排序
rownames(dat) <- dat$symbol
dat <- dat[,-1]
#准备分组文件
library(dplyr)
library(tidyr)
metadata<-pData(a) 
group <- metadata[,c(2,1)]
group <- group[-c(5:8,13:16,20:22),]
colnames(group) <- c("sample","condition")
group$condition<-ifelse(str_detect(group$condition, "Group4"), "Control", "Acne")
table(group$condition)   #C:10   OC:53
# group <- group[order(group[,2],decreasing = T),]

dat <- dat[,group$sample]
identical(colnames(dat),group$sample)

write.table(group,file="02.group_GSE124389.txt",sep="\t",quote=F,row.names = FALSE)
write.table(dat, file = "06.exp_GSE124389.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

{
  count <- read.table("/data/nas1/wanghequan/project/21_YQDZ0406_4/00_data/GSE124389/06_final_counts/final_counts.txt",sep = "\t",header = T)
  
  # len <- read.table("/data/nas1/yangjiajin/pipeline/RNA/All_hg19gene_len.txt",sep = "\t",header = T)
  count$Gene <- rownames(count)
  data <- merge(len,count,by = "Gene")
  rownames(data) <- data$Gene
  mycounts <- data[,-1]
  
  #计算长度
  kb <- mycounts$Length / 1000
  countdata <- mycounts[,2:7]   #样本表达量列
  rpk <- countdata / kb
  
  fpkm <- t(t(rpk)/colSums(countdata) * 10^6) 
  fpkm <- as.data.frame(fpkm)
  fpkm1 <- log2(fpkm+1)
  fpkm2 <- na.omit(fpkm1)
  write.table(fpkm2,file="HF_expr_GSE196656_fpkm.txt",sep="\t",quote=F)
}
{
  sample <- read.table("sample.txt",sep = "\t",header = T)
  data <- read.table("final_counts.txt",
                     header = T,
                     quote = "\t",
                     row.names = 1,
                     skip = 1,
                     check.names = F)
  
  countdata <- data[,6:ncol(data)]
  goImGsvaDeg$Label[match(imcell[,2], goImGsvaDeg$Gene)] <- imcell[,1]
  colnames(countdata)[match(sample$sample,colnames(countdata))] <- sample$GEO_Accession
  countdata <- countdata[, group$sample]
  write.table(countdata,
              file = "06.exp_GSE124389_count.txt",
              quote = F,
              sep = "\t",
              row.names = T)
  
  # 02 FPKM/TPM计算 ----------------------------------------------------------------
  
  KB <- data$Length / 1000
  RPK <- countdata / KB
  TPM <- t(t(RPK) / colSums(RPK) * 1000000)
  TPM <- merge(data, as.data.frame(TPM), by="row.names", sort=FALSE)
  TPM <- TPM[, 1:ncol(TPM)]
  # openxlsx::write.xlsx(TPM, "mm39.featurecounts.TPM.xlsx", row.names = F)
  
  {
    count2fpkm <- function(countnum, genelen){
      total <- sum(countnum)
      exp( log(countnum) + log(1e9) - log(genelen) - log(total) )
    }
    gene_len <- data$Length / 1000
    fpkm<- apply(countdata, 2, count2fpkm, genelen = gene_len)
    fpkm_df<-data.frame(fpkm)
    colnames(fpkm_df)<-colnames(countdata)
    fpkm <- log2(fpkm+1.1)
    write.table(fpkm, "06.exp_GSE124389_fpkm.txt", sep="\t", quote=F, row.names=T)
  }
  {
    n <- countdata / (data$Length / 1000)
    tpm <- t( t(n) / colSums(n) ) * 1e6 
    tpm<-data.frame(tpm)
    write.table(tpm, "tpm.txt", sep="\t", quote=F, row.names=T)
  }
}
#GSE6475----------------------------------------------------------------------------------
library(org.Hs.eg.db)
library(GEOquery)
library(dplyr)   #去重复需要
library(lance)
gset<-getGEO("GSE6475",
             destdir = '.',
             GSEMatrix = T,
             getGPL = F)
expr<-as.data.frame(Biobase::exprs(gset[[1]]))
gpl<-getGEO("GPL571",destdir = '.')
a=gset[[1]]
gpl<-Table(gpl)    
colnames(gpl)
probe2symobl<-gpl %>%
  dplyr::select('ID','Gene Symbol')%>%
  filter('Gene Symbol'!='')%>%
  separate('Gene Symbol',c('symbol','drop'),sep = '///')%>%
  dplyr::select(-drop)
probe2symobl=probe2symobl[probe2symobl$symbol!='',]
dat<-expr
dat$ID<-rownames(dat)
dat$ID<-as.character(dat$ID)
probe2symobl$ID<-as.character(probe2symobl$ID)
dat<-dat %>%
  inner_join(probe2symobl,by='ID')%>% 
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol,everything())%>%     ## 重新排列
  mutate(rowMean=rowMeans(.[grep('GSM',names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol,.keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)    ## 反向选择去除rowMean这一列
# %>%
#   tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除        #最原始表达矩阵
dat <- dat[order(dat[,1],decreasing = F),]  #基因名排序
rownames(dat) <- dat$symbol
dat <- dat[,-1]
dat <- log2(dat+1)
#准备分组文件
library(dplyr)
library(tidyr)
metadata<-Biobase::pData(a) 
group <- metadata[,c(2,1)]
group <- group[-c(2,4,6,8,10,12),]
colnames(group) <- c("sample","condition")
group$condition<-ifelse(str_detect(group$condition, "Normal"), "Control", "Acne")
table(group$condition)   #C:10   OC:53
# group <- group[order(group[,2],decreasing = T),]

dat <- dat[,group$sample]
identical(colnames(dat),group$sample)

write.table(group,file="02.group_GSE6475.txt",sep="\t",quote=F,row.names = FALSE)
write.table(dat, file = "06.exp_GSE6475.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

#GSE53795----------------------------------------------------------------------------------
library(org.Hs.eg.db)
library(GEOquery)
library(dplyr)   #去重复需要
library(lance)
gset<-getGEO("GSE53795",
             destdir = '.',
             GSEMatrix = T,
             getGPL = F)
expr<-as.data.frame(Biobase::exprs(gset[[1]]))
gpl<-getGEO("GPL570",destdir = '.')
a=gset[[1]]
gpl<-Table(gpl)    
colnames(gpl)
probe2symobl<-gpl %>%
  dplyr::select('ID','Gene Symbol')%>%
  filter('Gene Symbol'!='')%>%
  separate('Gene Symbol',c('symbol','drop'),sep = '///')%>%
  dplyr::select(-drop)
probe2symobl=probe2symobl[probe2symobl$symbol!='',]
dat<-expr
dat$ID<-rownames(dat)
dat$ID<-as.character(dat$ID)
probe2symobl$ID<-as.character(probe2symobl$ID)
dat<-dat %>%
  inner_join(probe2symobl,by='ID')%>% 
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol,everything())%>%     ## 重新排列
  mutate(rowMean=rowMeans(.[grep('GSM',names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol,.keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)    ## 反向选择去除rowMean这一列
# %>%
#   tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除        #最原始表达矩阵
dat <- dat[order(dat[,1],decreasing = F),]  #基因名排序
rownames(dat) <- dat$symbol
dat <- dat[,-1]
#准备分组文件
library(dplyr)
library(tidyr)
metadata<-Biobase::pData(a) 
group <- metadata[,c(2,1)]
colnames(group) <- c("sample","condition")
group$condition<-ifelse(str_detect(group$condition, "non"), "Control", "Acne")
table(group$condition)   #C:10   OC:53
group <- group[order(group[,2],decreasing = F),]

dat <- dat[,group$sample]
identical(colnames(dat),group$sample)

write.table(group,file="02.group_GSE53795.txt",sep="\t",quote=F,row.names = FALSE)
write.table(dat, file = "06.exp_GSE53795.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

#GSE108110----------------------------------------------------------------------------------
library(org.Hs.eg.db)
library(GEOquery)
library(dplyr)   #去重复需要
library(lance)
gset<-getGEO("GSE108110",
             destdir = '.',
             GSEMatrix = T,
             getGPL = F)
expr<-as.data.frame(Biobase::exprs(gset[[1]]))
gpl<-getGEO("GPL570",destdir = '.')
a=gset[[1]]
gpl<-Table(gpl)    
colnames(gpl)
probe2symobl<-gpl %>%
  dplyr::select('ID','Gene Symbol')%>%
  filter('Gene Symbol'!='')%>%
  separate('Gene Symbol',c('symbol','drop'),sep = '///')%>%
  dplyr::select(-drop)
probe2symobl=probe2symobl[probe2symobl$symbol!='',]
dat<-expr
dat$ID<-rownames(dat)
dat$ID<-as.character(dat$ID)
probe2symobl$ID<-as.character(probe2symobl$ID)
dat<-dat %>%
  inner_join(probe2symobl,by='ID')%>% 
  dplyr::select(-ID)%>%     ## 去除多余信息
  dplyr::select(symbol,everything())%>%     ## 重新排列
  mutate(rowMean=rowMeans(.[grep('GSM',names(.))]))%>%    ## 求出平均数
  arrange(desc(rowMean))%>%       ## 把表达量的平均值从大到小排序
  distinct(symbol,.keep_all = T)%>%      ## symbol留下第一个
  dplyr::select(-rowMean)    ## 反向选择去除rowMean这一列
# %>%
#   tibble::column_to_rownames(colnames(.)[1])   ## 把第一列变成行名并删除        #最原始表达矩阵
dat <- dat[order(dat[,1],decreasing = F),]  #基因名排序
rownames(dat) <- dat$symbol
dat <- dat[,-1]
#准备分组文件
library(dplyr)
library(tidyr)
metadata<-Biobase::pData(a) 
group <- metadata[,c(2,8)]
colnames(group) <- c("sample","condition")
group$condition<-ifelse(str_detect(group$condition, "non-lesional"), "Control", "Acne")
table(group$condition)   #C:10   OC:53
group <- group[order(group[,2],decreasing = F),]

dat <- dat[,group$sample]
identical(colnames(dat),group$sample)

write.table(group,file="02.group_GSE108110.txt",sep="\t",quote=F,row.names = FALSE)
write.table(dat, file = "06.exp_GSE108110.txt",sep = "\t",row.names = T,col.names = NA,quote = F)

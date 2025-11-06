rm(list = ls())
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/06_expression/")
library(magrittr)


###
library(ggpubr)

exp<-read.table('../00_data/06.exp_GSE53795.txt',sep = "\t",header = T,row.names = 1)

train_group<-read.table('../00_data/02.group_GSE53795.txt',sep = "\t",header = T)

hub <- read.table("../02_DEG/05.hubgene_2.txt",header = T,sep = "\t")

exp <- exp[hub$symbol,]
exp <- na.omit(exp)
ciber.res <- t(exp)
# ciber.res=normalizeBetweenArrays(ciber.res)
# ciber.res=scale(ciber.res)
violin_dat <-data.frame(cbind(ciber.res,train_group$condition))
colnames(violin_dat)<-c(colnames(ciber.res),'group')

violin_dat$id <- rownames(violin_dat)
violin_dat <- reshape2::melt(violin_dat,id = c("id","group"))
violin_dat$value <-as.numeric(violin_dat$value)
colnames(violin_dat)<-c('id','group','variable','value')
violin_dat$group<- factor(violin_dat$group)
colnames(violin_dat)
ggplot(violin_dat, aes(x=variable,y=value,fill=group)) +
  geom_boxplot() +
  # geom_boxplot(width=0.1,
  #              position = position_dodge(0.9))+
  stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  theme_bw()+
  # scale_fill_npg()+
  scale_fill_manual(values=c("#66C2A5","#FC8D62"))+
  theme(axis.title.x =element_text(size=26, face = "bold"),
        axis.text.x =element_text(size=14, face = "bold",angle=45,hjust = 1),
        axis.title.y =element_text(size=27, face = "bold"),
        axis.text.y=element_text(size=16, face = "bold"))+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank(), legend.title=element_text(size=15) , legend.text=element_text(size=14))+
  xlab("") +
  ylab("Expression") + theme(axis.title.y = element_text(size = 15, vjust = 0.5, hjust = 0.5))+
  ggtitle( "GSE53769") 
ggsave(width=8,height=6,'02.GSE53795_exp_boxplot.pdf')
ggsave(width=8,height=6,'02.GSE53795_exp_boxplot.png')
dev.off()
{
  library(rstatix)
  CIBERSORT <- ciber.res[train_group$sample,]
  identical(rownames(CIBERSORT),train_group$sample)
  CIBERSORT1 <-as.data.frame(t(CIBERSORT)) 
  stat_res <- violin_dat %>% 
    group_by(variable) %>% 
    wilcox_test(value ~ group) %>% 
    adjust_pvalue(method = "BH") %>%  # method BH == fdr
    add_significance("p")
  for (i in 1:nrow(CIBERSORT1)) {
    CIBERSORT1$change[i] <- ifelse(median(CIBERSORT[which(train_group$condition=="Acne"),i])>median(CIBERSORT[which(train_group$condition=="Control"),i]), "up", "down")
  }
  CIBERSORT1$change <-  ifelse(stat_res$p.signif=="ns","stable",CIBERSORT1$change)
  
  CIBERSORT2 <- cbind(rownames(CIBERSORT1),CIBERSORT1$change)
  dat4 <- merge(violin_dat, CIBERSORT2, by.x = "variable", by.y = "V1")
  colnames(dat4)[5] <- "change"
  level <- c("up","stable","down")   #就多出这一步，不用手动打出来，直接赋值
  dat4$change <- factor(dat4$change,level = level)
  p1 <- ggplot(dat4, aes(x = variable, y = value, fill = group, color = change)) +
    stat_boxplot(geom = "errorbar", width = 0.25, position = position_dodge(0.8)) +
    geom_boxplot(outlier.colour = NA, position = position_dodge(0.8)) +
    scale_fill_manual(values=c("#F59D14","#1645A8"))+
    scale_color_manual(values = c(up="#FC8D62", down="#66C2A5",stable="gray60")) +
    theme_bw()+
    # scale_x_discrete(labels = my_labels) +
    # annotate(geom = "text", x = dat4$gene, y = 13, size = 5,  ,
    #          label = paste0("~italic(p)== ", signif(dat4$adj.P.Val,2)), parse = TRUE) +
    stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
    labs(x = "", y = "Expression", fill = "", color = "") +
    ggtitle("GSE53795")+
    theme(axis.title = element_text(size = 20, face = "bold" ),
          # 必须是markdown才能识别html语法
          axis.text.x = element_text(size = 15, face = "bold",  , angle = 45, vjust = 1, hjust = 1,color  = c(ifelse(CIBERSORT1$change=="up","#FC8D62",
                                                                                                                     ifelse(CIBERSORT1$change=="down","#66C2A5","gray60")      ))),
          axis.text.y = element_text(size = 15, face = "bold"),
          legend.text = element_text(size = 15),
          # plot.margin = margin(t=.3,b=0,l=2,r=.5, unit = "cm"),
          text = element_text(),
          panel.background = element_blank(),
          legend.background = element_blank(),
          # panel.grid.major = element_blank(),
          # panel.grid.minor = element_blank(),
          plot.margin=unit(c(3,3,3,3),'lines'),
          title = element_text(size = 15)
    )
  
  p1
  ggsave(width=10,height=8,'02.GSE53795_exp_boxplot.pdf')
  ggsave(width=10,height=8,'02.GSE53795_exp_boxplot.png')
}
###
rm(list = ls())

exp<-read.table("../00_data/06.exp_GSE108110.txt",header = T,sep = "\t",row.names = 1)
train_group<-read.table("../00_data/02.group_GSE108110.txt",header = T,sep = "\t",row.names = 1)
# train_group$condition <- gsub("normal", "Control", train_group$condition)
# train_group$condition <- gsub("tumor", "Tumor", train_group$condition)
hub <- read.table("../02_DEG/05.hubgene_2.txt",header = T,sep = "\t")
exp1 <- exp[hub$symbol,]
exp <- na.omit(exp1)

ciber.res <- t(exp)
violin_dat <-data.frame(cbind(ciber.res,train_group$condition))
colnames(violin_dat)<-c(colnames(ciber.res),'group')

violin_dat$id <- rownames(violin_dat)
violin_dat <- reshape2::melt(violin_dat,id = c("id","group"))
violin_dat$value <-as.numeric(violin_dat$value)
colnames(violin_dat)<-c('id','group','variable','value')
violin_dat$group<- factor(violin_dat$group)
colnames(violin_dat)
ggplot(violin_dat, aes(x=variable,y=value,fill=group)) +
  geom_boxplot() +
  # geom_boxplot(width=0.1,
  #              position = position_dodge(0.9))+
  stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  theme_bw()+
  # scale_fill_npg()+
  scale_fill_manual(values=c("#66C2A5","#FC8D62"))+
  theme(axis.title.x =element_text(size=26, face = "bold"),
        axis.text.x =element_text(size=14, face = "bold",angle=45,hjust = 1),
        axis.title.y =element_text(size=27, face = "bold"),
        axis.text.y=element_text(size=16, face = "bold"))+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank(), legend.title=element_text(size=15) , legend.text=element_text(size=14))+
  xlab("") +
  ylab("Expression") + theme(axis.title.y = element_text(size = 15, vjust = 0.5, hjust = 0.5))+
  ggtitle( "GSE30718") 
ggsave(width=8,height=6,'01.GSE108110_exp_boxplot_2.pdf')
ggsave(width=8,height=6,'01.GSE30718_exp_boxplot.png')
dev.off()
{
  library(rstatix)
  CIBERSORT <- ciber.res[rownames(train_group),]
  identical(rownames(CIBERSORT),rownames(train_group))
  CIBERSORT1 <-as.data.frame(t(CIBERSORT)) 
  stat_res <- violin_dat %>% 
    group_by(variable) %>% 
    wilcox_test(value ~ group) %>% 
    adjust_pvalue(method = "BH") %>%  # method BH == fdr
    add_significance("p")
  for (i in 1:nrow(CIBERSORT1)) {
    CIBERSORT1$change[i] <- ifelse(median(CIBERSORT[which(train_group$condition=="Acne"),i])>median(CIBERSORT[which(train_group$condition=="Control"),i]), "up", "down")
  }
  CIBERSORT1$change <-  ifelse(stat_res$p.signif=="ns","stable",CIBERSORT1$change)
  
  CIBERSORT2 <- cbind(rownames(CIBERSORT1),CIBERSORT1$change)
  dat4 <- merge(violin_dat, CIBERSORT2, by.x = "variable", by.y = "V1")
  colnames(dat4)[5] <- "change"
  level <- c("up","stable","down")   #就多出这一步，不用手动打出来，直接赋值
  dat4$change <- factor(dat4$change,level = level)
  p1 <- ggplot(dat4, aes(x = variable, y = value, fill = group, color = change)) +
    stat_boxplot(geom = "errorbar", width = 0.25, position = position_dodge(0.8)) +
    geom_boxplot(outlier.colour = NA, position = position_dodge(0.8)) +
    scale_fill_manual(values=c("#F59D14","#1645A8"))+
    scale_color_manual(values = c(up="#FC8D62", down="#66C2A5",stable="gray")) +
    theme_bw()+
    # scale_x_discrete(labels = my_labels) +
    # annotate(geom = "text", x = dat4$gene, y = 13, size = 5,  ,
    #          label = paste0("~italic(p)== ", signif(dat4$adj.P.Val,2)), parse = TRUE) +
    stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
    labs(x = "", y = "Expression", fill = "", color = "") +
    ggtitle("GSE108110")+
    theme(axis.title = element_text(size = 20, face = "bold" ),
          # 必须是markdown才能识别html语法
          axis.text.x = element_text(size = 15, face = "bold",  , angle = 45, vjust = 1, hjust = 1,color  = c(ifelse(CIBERSORT1$change=="up","#FC8D62",
                                                                                                                     ifelse(CIBERSORT1$change=="down","#66C2A5","gray")      ))),
          axis.text.y = element_text(size = 15, face = "bold"),
          legend.text = element_text(size = 15),
          # plot.margin = margin(t=.3,b=0,l=2,r=.5, unit = "cm"),
          text = element_text(),
          panel.background = element_blank(),
          legend.background = element_blank(),
          # panel.grid.major = element_blank(),
          # panel.grid.minor = element_blank(),
          plot.margin=unit(c(3,3,3,3),'lines'),
          title = element_text(size = 15)
    )
  
  p1
  ggsave(width=10,height=8,'03.GSE108110_exp_boxplot.pdf')
  ggsave(width=10,height=8,'03.GSE108110_exp_boxplot.png')
}

##
rm(list = ls())

exp<-read.table("../00_data/06.exp_GSE124389_fpkm.txt",header = T,sep = "\t",row.names = 1)
train_group<-read.table("../00_data/02.group_GSE124389.txt",header = T,sep = "\t",row.names = 1)
# train_group$condition <- gsub("normal", "Control", train_group$condition)
# train_group$condition <- gsub("tumor", "Tumor", train_group$condition)
hub <- read.table("../02_DEG/05.hubgene_2.txt",header = T,sep = "\t")

exp1 <- exp[hub$symbol,]
exp <- na.omit(exp1)

ciber.res <- t(exp)
# ciber.res=normalizeBetweenArrays(ciber.res)
# ciber.res=scale(ciber.res)
violin_dat <-data.frame(cbind(ciber.res,train_group$condition))
colnames(violin_dat)<-c(colnames(ciber.res),'group')

violin_dat$id <- rownames(violin_dat)
violin_dat <- reshape2::melt(violin_dat,id = c("id","group"))
violin_dat$value <-as.numeric(violin_dat$value)
colnames(violin_dat)<-c('id','group','variable','value')
violin_dat$group<- factor(violin_dat$group)
colnames(violin_dat)
ggplot(violin_dat, aes(x=variable,y=value,fill=group)) +
  geom_boxplot() +
  # geom_boxplot(width=0.1,
  #              position = position_dodge(0.9))+
  stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
  theme_bw()+
  # scale_fill_npg()+
  scale_fill_manual(values=c("#66C2A5","#FC8D62"))+
  theme(axis.title.x =element_text(size=26, face = "bold"),
        axis.text.x =element_text(size=14, face = "bold",angle=45,hjust = 1),
        axis.title.y =element_text(size=27, face = "bold"),
        axis.text.y=element_text(size=16, face = "bold"))+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank(), legend.title=element_text(size=15) , legend.text=element_text(size=14))+
  xlab("") +
  ylab("Expression") + theme(axis.title.y = element_text(size = 15, vjust = 0.5, hjust = 0.5))+
  ggtitle( "GSE53769")
ggsave(width=8,height=6,'03.GSE124389_exp_boxplot_2.pdf')
ggsave(width=8,height=6,'03.GSE53769_exp_boxplot.png')
dev.off()
{
  library(rstatix)
  CIBERSORT <- ciber.res[rownames(train_group),]
  identical(rownames(CIBERSORT),rownames(train_group))
  CIBERSORT1 <-as.data.frame(t(CIBERSORT)) 
  stat_res <- violin_dat %>% 
    group_by(variable) %>% 
    wilcox_test(value ~ group) %>% 
    adjust_pvalue(method = "BH") %>%  # method BH == fdr
    add_significance("p")
  for (i in 1:nrow(CIBERSORT1)) {
    CIBERSORT1$change[i] <- ifelse(median(CIBERSORT[which(train_group$condition=="Acne"),i])>median(CIBERSORT[which(train_group$condition=="Control"),i]), "up", "down")
  }
  # CIBERSORT1$change <-  ifelse(stat_res$p.signif=="ns","stable",CIBERSORT1$change)
  
  CIBERSORT2 <- cbind(rownames(CIBERSORT1),CIBERSORT1$change)
  sig_diff<-read.table('../02_DEG/02.DEG_sig_GSE124389.txt',sep = "\t",header = T)
  violin_dat1 <- merge(violin_dat, sig_diff, by.x = "variable", by.y = "GeneSymbol")
  library(rstatix)
  violin_dat1 <- violin_dat1 %>% 
    add_significance("pvalue")
  dat4 <- merge(violin_dat1, CIBERSORT2, by.x = "variable", by.y = "V1")
  dat4 <- dat4[,-11]
  colnames(dat4)[13] <- "change"
  level <- c("up","stable","down")   #就多出这一步，不用手动打出来，直接赋值
  dat4$change <- factor(dat4$change,level = level)
  p1 <- ggplot(dat4, aes(x = variable, y = value, fill = group, color = change)) +
    stat_boxplot(geom = "errorbar", width = 0.25, position = position_dodge(0.8)) +
    geom_boxplot(outlier.colour = NA, position = position_dodge(0.8)) +
    scale_fill_manual(values=c("#F59D14","#1645A8"))+
    scale_color_manual(values = c(up="#FC8D62", down="#66C2A5",stable="gray")) +
    theme_bw()+
    # scale_x_discrete(labels = my_labels) +
    # annotate(geom = "text", x = dat4$gene, y = 13, size = 5,  ,
    #          label = paste0("~italic(p)== ", signif(dat4$adj.P.Val,2)), parse = TRUE) +
    annotate(geom = "text", x = dat4$variable, y = 21, size = 5, 
             label =as.character( dat4$pvalue.signif)) +
    # stat_compare_means(aes(group = group),method = 'wilcox.test',label = "p.signif",cex=4)+
    labs(x = "", y = "Expression", fill = "", color = "") +
    ggtitle("GSE124389")+
    theme(axis.title = element_text(size = 20, face = "bold" ),
          # 必须是markdown才能识别html语法
          axis.text.x = element_text(size = 15, face = "bold",  , angle = 45, vjust = 1, hjust = 1,color  = c(ifelse(CIBERSORT1$change=="up","#FC8D62",
                                                                                                                     ifelse(CIBERSORT1$change=="down","#66C2A5","black")      ))),
          axis.text.y = element_text(size = 15, face = "bold"),
          legend.text = element_text(size = 15),
          # plot.margin = margin(t=.3,b=0,l=2,r=.5, unit = "cm"),
          text = element_text(),
          panel.background = element_blank(),
          legend.background = element_blank(),
          # panel.grid.major = element_blank(),
          # panel.grid.minor = element_blank(),
          plot.margin=unit(c(3,3,3,3),'lines'),
          title = element_text(size = 15)
    )
  
  p1
  ggsave(width=10,height=8,'01.GSE124389_exp_boxplot.pdf')
  ggsave(width=10,height=8,'01.GSE124389_exp_boxplot.png')
}
rm(list = ls())
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/03_enrichment/")



library(clusterProfiler)
library(org.Hs.eg.db)
library(ggplot2)
library(enrichplot)

inter <- read.table("../02_DEG/05.hubgene_2.txt",sep = "\t",check.names = F,header = T)
gene_transform <- bitr(inter$symbol,
                       fromType = "SYMBOL",
                       toType = c("ENTREZID"),
                       OrgDb = "org.Hs.eg.db")
ego <- enrichGO(gene = gene_transform$ENTREZID,
                OrgDb = org.Hs.eg.db,
                keyType = "ENTREZID",
                ont = "ALL",
                pAdjustMethod = "BH",
                pvalueCutoff = 0.05,
                qvalueCutoff = 1,
                readable = TRUE)

GO<- ego@result
write.table(ego,file = "01.GO.xls",sep = "\t",quote = F,row.names = F)

# 展示富集最显著的 GO term（直方图）
# pdf(file="02.GO_barplot.pdf",width = 10,height = 12)
# go_bar<-barplot(ego, drop = TRUE,showCategory=10, orderBy = "GeneRatio",split="ONTOLOGY",font.size = 17,label_format = 60) +
#   facet_grid(ONTOLOGY ~ ., scales = "free")+ theme(legend.text = element_text(size = 16),legend.title = element_text(size = 17))
# go_bar
# dev.off()
# png(file="02.GO_barplot.png",width = 10,height = 12,units = 'in',res= 700)
# go_bar<-barplot(ego, showCategory=10, split="ONTOLOGY",font.size = 17,label_format = 60) +
#   facet_grid(ONTOLOGY ~ ., scales = "free")+ theme(legend.text = element_text(size = 16),legend.title = element_text(size = 17))
# go_bar
# dev.off()
# 展示富集最显著的 GO term
go_bar<-dotplot(ego, showCategory=10, split="ONTOLOGY",label_format = 60) +
  facet_grid(ONTOLOGY ~ ., scales = "free",space = 'free')
go_bar
ggsave('02.GO_dotplot.png',go_bar,width =10,height = 5)
ggsave('02.GO_dotplot.pdf',go_bar,width =9,height = 5)
# GO 弦图
library(GOplot)
sig_diff <- read.table('../02_DEG/02.DEG_sig_GSE124389.txt',sep = "\t",header = T)
hub_gene_diff <- sig_diff[(sig_diff$GeneSymbol %in% inter$symbol),]
deg2 <- data.frame(ID = hub_gene_diff$GeneSymbol,
                   logFC = hub_gene_diff$log2FoldChange)
ego_result <- data.frame(Category=ego@result$ONTOLOGY,
                         ID=ego@result$ID,
                         Term=ego@result$Description,
                         Genes=gsub("\\/",",",ego@result$geneID),
                         adj_pval=ego@result$p.adjust)
circ <- circle_dat(ego_result, deg2)
interest_term <- head(ego_result$Term, 10)
interest_gene<- head(circ[,c("genes", "logFC")], 100) %>% unique()
chord <- chord_dat(data = circ,
                   genes = interest_gene,
                   process = interest_term)

# trace(GOChord, edit = TRUE)
# legend.box = "vertical",
# legend.direction = "horizontal"
# legend.key.size / height / width
chord <- GOChord(chord,
                 space = 0.02,
                 gene.order = 'logFC',
                 gene.space = 0.3,
                 gene.size = 5,
                 limit = c(0,1),
                 title = "",
                 lfc.col = c('red','white','yellow')) +
  theme(legend.text = element_text(size = 8),
        legend.title = element_text(size = 10, face = "bold"),
        legend.key.size = unit(16, "pt"))
chord <- chord + theme(legend.key = element_blank(), 
                       # plot.margin=unit(c(3,20,3,20),'lines')
)

chord
ggsave(filename = "05.GO_chrord.pdf", width = 16, height = 12, chord)
# ggsave(filename = "05.GO_chrord.png", width = 15, height = 15, go_chord)
png("05.GO_chrord.png", width = 16, height = 12, units = "in", res = 600 )
print(chord)
dev.off()
## KEGG富集分析（气泡图）
kk <- enrichKEGG(gene = gene_transform$ENTREZID,
                 keyType = "kegg",
                 organism = "hsa",
                 pAdjustMethod = "none",
                 pvalueCutoff = 0.05,
                 qvalueCutoff = 1
)
kk <- setReadable(kk, OrgDb = org.Hs.eg.db, keyType="ENTREZID")
kkk<- kk@result
write.table(kk@result,file = "03.KEGG.xls",sep = "\t",quote = F,row.names = F)
kk_dot <- dotplot(kk, showCategory=10,label_format = 50)
kk_dot
ggsave('04.KEGG_dotplot.png',kk_dot,width =8,height = 5)
ggsave('04.KEGG_dotplot.pdf',kk_dot,width =8,height = 5)
# 
# # 展示富集最显著的 KEGG term（直方图）
# pdf(file="05.KEGG_barplot.pdf",width = 10,height = 6)
# kk_bar<-barplot(kk, showCategory=10, orderBy = "GeneRatio",font.size = 20,label_format = 50) +
#   theme(legend.text = element_text(size = 18),legend.title = element_text(size = 18))
# kk_bar
# dev.off()
# 
# png(file="05.KEGG_barplot.png",width = 10,height = 6,units = 'in',res= 600)
# kk_bar<-barplot(kk, showCategory=10,font.size = 20,label_format = 50) +
#   theme(legend.text = element_text(size = 18),legend.title = element_text(size = 18))
# kk_bar
# dev.off()
# KEGG 弦图
kegg_result <- data.frame(Category="KEGG",
                          ID=kk@result$ID,
                          Term=kk@result$Description,
                          Genes=gsub("\\/",",",kk@result$geneID),
                          adj_pval=kk@result$p.adjust)
circ_kk <- circle_dat(kegg_result, deg2)
interest_term_kk <- head(kegg_result$Term, 10)
interest_gene_kk <- head(circ_kk[,c("genes", "logFC")], 100) %>% unique()
chord_kk <- chord_dat(data = circ_kk,
                      genes = interest_gene_kk,
                      process = interest_term_kk)

# trace(GOChord, edit = TRUE)
# legend.box = "vertical",
# legend.direction = "horizontal"
# legend.key.size / height / width
kk_chord <- GOChord(chord_kk,
                    space = 0.02,
                    gene.order = 'logFC',
                    gene.space = 0.3,
                    gene.size = 5,
                    limit = c(0,1),
                    title = "",
                    # lfc.min=-3.83,
                    # lfc.max=-1.61, 
                    lfc.col = c('red','white','yellow')) +
  theme(legend.text = element_text(size = 10),
        legend.title = element_text(size = 10, face = "bold"),
        legend.key.size = unit(20, "pt"))
kk_chord <- kk_chord + theme(legend.key = element_blank(), 
                             # plot.margin=unit(c(3,3,3,40),'lines')
)
kk_chord
ggsave(filename = "06.KEGG_chrord.pdf", width = 16, height = 12, kk_chord)
# ggsave(filename = "05.GO_chrord.png", width = 15, height = 15, go_chord)
png("06.KEGG_chrord.png", width = 16, height = 12, units = "in", res = 600 )
print(kk_chord)
dev.off()

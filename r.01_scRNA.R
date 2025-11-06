rm(list = ls())
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/01_scRNA")
library(Seurat)
library(harmony)
library(tidyverse)
library(patchwork)
library(ggplot2)
library(cowplot)
library(dplyr)
library(data.table)
library(SeuratDisk)
library(Seurat)
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/01_scRNA/00_data")
train_count <- read.table("GSE150672_Skin_Expression_counts.csv.gz",sep = ",",check.names = F,header = T,row.names = 1)
table(colnames(train_count))

sample<- colnames(train_count)
sample <- gsub("\\_[A-Z]*$", "", sample)
table(sample)

acne <- c("Skin307","Skin308","Array403L","Array404L")
control <- c("Normal","NW","NS810")
train_count <- train_count[,which(sample%in%c(acne,control))]
train_count <- as.matrix(train_count)
scRNA<- CreateSeuratObject(counts = train_count, 
                   project = "GSE150672" , min.cells = 3, min.features = 200)  ##读取数据，并对数据进行过滤
options(max.print = 10000)

table(scRNA$orig.ident)
head(scRNA@meta.data)
length(colnames(scRNA)) #10363 细胞数量
length(rownames(scRNA)) #27724 基因数量

GSE<-tstrsplit(rownames(scRNA@meta.data), "_", fixed = TRUE)[[1]]
Group<-ifelse(str_detect(GSE,"N") ==T,"Control","Acne")
scRNA$GSE<-GSE ##meta.data加入
scRNA$Group<-Group ##meta.data加入
scRNA$Patients_ID<-scRNA$orig.ident
head(scRNA@meta.data)
## 质控------
scRNA[['percent.mt']]<-PercentageFeatureSet(scRNA,pattern = "^MT-")  #使用从MT-作为线粒体基因集，MT为人的
head(scRNA@meta.data)
summary(scRNA@meta.data)
# 计算基因含量，MT为线粒体
VlnPlot(scRNA,features = c('nFeature_RNA','nCount_RNA','percent.mt'),ncol = 3)
pdf(file = '01.QC_before.pdf',w=8,h=6)
VlnPlot(scRNA,features = c('nFeature_RNA','nCount_RNA','percent.mt'),ncol = 3)
dev.off()
png(file = '01.QC_before.png',w=8,h=6,units="in", res=600)
VlnPlot(scRNA,features = c('nFeature_RNA','nCount_RNA','percent.mt'),ncol = 3)
dev.off()
## 可视化。线粒体基因含量占比5%以下的细胞保留。
## 可视化RNA-基因含量（RNA-feature）
plot1<-FeatureScatter(scRNA,feature1 = 'nCount_RNA',feature2 = 'percent.mt')
plot2<-FeatureScatter(scRNA,feature1 = 'nCount_RNA',feature2 = 'nFeature_RNA')
plot1+plot2

#去除线粒体基因表达比例过高的细胞，和一些极值细胞
scRNA <- subset(scRNA,
                subset = nFeature_RNA > 200 & nFeature_RNA < 3500&
                  percent.mt < 15 & nCount_RNA < 22000)

VlnPlot(scRNA,features = c('nFeature_RNA','nCount_RNA','percent.mt'),ncol = 3)

setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/01_scRNA")
if (! dir.exists("./01_QC")){dir.create("./01_QC")}
setwd("./01_QC")
pdf(file = '01.QC.pdf',w=8,h=6)
VlnPlot(scRNA,features = c('nFeature_RNA','nCount_RNA','percent.mt'),ncol = 3)
dev.off()
png(file = '01.QC.png',w=800,h=600)
VlnPlot(scRNA,features = c('nFeature_RNA','nCount_RNA','percent.mt'),ncol = 3)
dev.off()

plot1<-FeatureScatter(scRNA,feature1 = 'nCount_RNA',feature2 = 'percent.mt')
plot2<-FeatureScatter(scRNA,feature1 = 'nCount_RNA',feature2 = 'nFeature_RNA')
a <- plot1+plot2
ggsave("02.nCount.pdf",a,w=9,h=8)
ggsave("02.nCount.png",a,w=9,h=8)

#标准化
scRNA.norm<-NormalizeData(scRNA,normalization.method = "LogNormalize",scale.factor = 10000)

## PCA UMAP降维聚类-------
## 缩放数据
## 筛选1500个高变基因
all.genes<-rownames(scRNA.norm)
scRNA.norm<-FindVariableFeatures(scRNA.norm,selection.method = "vst", nfeatures = 2000)
# Identify the 10 most highly variable genes
top10 <- head(VariableFeatures(scRNA.norm), 10)
# plot variable features with and without labels
plot3 <- VariableFeaturePlot(scRNA.norm)
plot4 <- LabelPoints(plot = plot3, 
                     points = top10, 
                     repel = TRUE)
p3 <- plot3+plot4
p3 
plot4
library(Ipaper)
write_fig(plot4,
          file = "03.feature_selection.pdf",
          width = 8,
          height = 6,
          devices = NULL,
          res = 600,
          show = F)
write_fig(plot4,
          file = "03.feature_selection.png",
          width = 8,
          height = 6,
          devices = NULL,
          res = 600,
          show = F)

#缩放数据:改变每个基因的表达，使细胞间的平均表达为0；缩放每个基因的表达，使细胞间的差异为1，
#这样高表达基因就不会影响后续分析；这步是pca等降维技术之前的标准预处理步骤
scRNA.nor.sca<-ScaleData(scRNA.norm)

setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/01_scRNA")
if (! dir.exists("./02_PCA")){dir.create("./02_PCA")}
setwd("./02_PCA")
## PCA降维
scRNA.norm.pca<-RunPCA(scRNA.nor.sca,features = VariableFeatures(object = scRNA.nor.sca))
print(scRNA.norm.pca[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(scRNA.norm.pca, dims = 1:2, reduction = "pca")
DimPlot(scRNA.norm.pca, reduction = "pca",group.by = "Group")    #使用DimPlot可视化函数查看样品中的细胞在pca中的分布情况：
ElbowPlot(scRNA.norm.pca,reduction="pca",ndims = 50) 
DimHeatmap(scRNA.norm.pca, dims = 1:5, cells = 500, balanced = TRUE) #使用DimHeatmap可视化函数查看样品中前500个细胞在前6个PCA中的热图
{


  all.list <- SplitObject(scRNA, split.by = 'Group')

  for (i in 1:length(all.list)){
    all.list[[i]] <- NormalizeData(all.list[[i]], verbose = FALSE)
    all.list[[i]] <- FindVariableFeatures(all.list[[i]], selection.method = "vst",nfeatures = 2000, verbose = FALSE)}

  reference.list <- all.list
  all.anchors <- FindIntegrationAnchors(object.list = reference.list, dims =1:20)
  all.integrated <- IntegrateData(anchorset = all.anchors, dims = 1:20)
  DefaultAssay(all.integrated) <- "integrated"
  all.integrated <- ScaleData(all.integrated, verbose = FALSE)

  npcs <- 20+5
  all.integrated <- RunPCA(all.integrated, npcs = npcs, verbose = FALSE)

  system.time(save(all.integrated, file = "all.integrated.Rdata"))
}

print(all.integrated[["pca"]], dims = 1:5, nfeatures = 5)
VizDimLoadings(all.integrated, dims = 1:2, reduction = "pca")
DimPlot(all.integrated, reduction = "pca",group.by = "Group")    #使用DimPlot可视化函数查看样品中的细胞在pca中的分布情况：
ElbowPlot(all.integrated,reduction="pca",ndims = 50) 
DimHeatmap(all.integrated, dims = 1:5, cells = 500, balanced = TRUE) #使用DimHeatmap可视化函数查看样品中前500个细胞在前6个PCA中的热图
pdf(file="05.PCA.pdf",width=5,height=4)
png(file="05.PCA.png",width=5,height=4,units='in',res=600)
DimPlot(all.integrated, reduction = "pca",group.by = "Group")
dev.off()
## UMAP可视化
## 首先找到最佳聚类数
# 定义数据集的维度
#NOTE: This process can take a long time for big datasets, comment out for expediency. 
#More approximate techniques such as those implemented in ElbowPlot() can be used to reduce computation time
all.integrated <- JackStraw(all.integrated, num.replicate = 100, dims = 50)
all.integrated <- ScoreJackStraw(all.integrated, dims = 1:20)
plot5 <- JackStrawPlot(all.integrated, dims = 1:20)
plot5
library(Ipaper)
write_fig(plot5,
          file = "01.pca_cluster.pdf",
          width = 13,
          height = 8,
          devices = NULL,
          res = 600,
          show = F)
write_fig(plot5,
          file = "01.pca_cluster.png",
          width = 13,
          height = 8,
          devices = NULL,
          res = 300,
          show = F)
plot6 <- ElbowPlot(scRNA.norm.pca, ndims = 50)
plot6
write_fig(plot6,
          file = "02.pca_sd.pdf",
          width = 8,
          height = 6,
          devices = NULL,
          res = 600,
          show = F)
write_fig(plot6,
          file = "02.pca_sd.png",
          width = 8,
          height = 6,
          devices = NULL,
          res = 300,
          show = F)

#计算最邻近距离
scRNA.norm.pca.c<-FindNeighbors(all.integrated,dims = 1:20)
#聚类，包含设置下游聚类的“间隔尺度”的分辨率参数resolution ，增加值会导致更多的聚类。
scRNA.norm.pca.c<-FindClusters(scRNA.norm.pca.c,resolution = 0.5)
#非线性降维技术，例如tsne和umap.相比tsne，umap能更好地反映原始数据结构，有着更好的连续性。
UMAP<-RunUMAP(scRNA.norm.pca.c,dims = 1:20)
DimPlot(UMAP,reduction = 'umap')

pdf('03.UMAP.pdf',w=8,h=7)
DimPlot(UMAP,reduction = 'umap',group.by = "seurat_clusters",label = T)
dev.off()
png('03.UMAP.png',w=700,h=600)
DimPlot(UMAP,reduction = 'umap',group.by = "seurat_clusters",label = T)
png('UMAP.png',w=16,h=16,units="in", res=600)
DimPlot(UMAP,reduction = 'umap',group.by = "seurat_clusters",label = T)
dev.off()
{
  pdf('pre_maker.pdf',w=16,h=20)
  FeaturePlot(UMAP,features = c("MS4A1","CD79A","DCN","COL6A2","SOX9","KRT5","KRT1","CD207","LYVE1","CPA3","IL1RL1","MLANA","CD68","CTSS","IGHG1","SCN7A","CD3D","TRBC2","SELE","CD93","TAGLN"))
  dev.off()
  pdf('maker.pdf',w=16,h=16)
  png('maker.png',w=16,h=16,units="in", res=600)
  FeaturePlot(UMAP,features = c("DCN","COL6A2","SOX9","KRT5","KRT1","LYVE1","CPA3","IL1RL1","MLANA","CD68","CTSS","SCN7A","CD3D","TRBC2","SELE","CD93","TAGLN"))
dev.off()
newid <- c("Fibroblasts","T cells","Epithelial cells","Venular endothelial cells","Keratinocytes","Keratinocytes","Keratinocytes","Epithelial cells","Myeloid cells","Vascular smooth muscle cells","Mast cells","Langerhans cells","Epithelial cells","Epithelial cells","Fibroblasts","Melanocytes","Fibroblasts","Epithelial cells","Venular endothelial cells","Venular endothelial cells")
newid <-c("Fibroblasts","Epithelial cells","T cells","Keratinocytes","Venular endothelial cells","Keratinocytes","Keratinocytes","Hair follicles","Myeloid cells","Vascular smooth muscle cells","Mast cells","Fibroblasts","Myeloid cells","Melanocytes","Keratinocytes","Venular endothelial cells","Lymphatic endothelial cells","Schwann cells")
names(newid) <- levels(UMAP)
UMAP <- RenameIdents(UMAP,newid)
pdf('celltype.pdf',w=10,h=7)
png('celltype.png',w=10,h=7,units="in", res=600)
DimPlot(UMAP,reduction = 'umap',label = T)
dev.off()
pdf('hubgene.pdf',w=10,h=8)
png('hubgene.png',w=10,h=8,units="in", res=600)
FeaturePlot(UMAP,features = c("ALPL","HSPA6","MX1"))
dev.off()
}
pdf(file="07.UMAP_Group.pdf",width=12,height=6)
DimPlot(UMAP ,reduction = "umap",label.size = 6,label = T,pt.size=0.8, split.by= "Group")
dev.off()

png(file="07.UMAP_Group.png",width=12,height=6,units='in',res=600)
DimPlot(UMAP ,reduction = "umap",label.size = 6,label =T, pt.size=0.8,split.by  = "Group")
dev.off()
## 寻找差异基因------
# cluster1.markers<-FindMarkers(UMAP,ident.1 = 1,min.pct = 0.25)
# head(cluster1.markers,n=5)

#找到每个cluster相比于其余cluster的markgene，只报道阳性的markgene
all.markers<-FindAllMarkers(UMAP,only.pos = TRUE,min.pct = 0.25,logfc.threshold = 0.25,test.use = 'wilcox',return.thresh = 0.01)
# saveRDS(all.markers, file = "all.markers.rds")
all.markers<-readRDS("all.markers.rds")
write.table(all.markers,"marker_gene.txt",row.names = T,sep = "\t",quote=F)

all.markers%>%group_by(cluster)%>%top_n(n=2,wt=avg_log2FC)
top10<-all.markers%>%group_by(cluster)%>%top_n(n=10,wt=avg_log2FC)
pdf('04.topheat.pdf',w=5,h=4)
png('04.topheat.png',w=8,h=7,units = "in",res =600)
DoHeatmap(UMAP,features = top10$gene,label = F)+NoLegend()+
  labs(title="", x="Cells separated by clusters", y = "10 most-sig.DEGs in each cluster",size=40)+
  theme(axis.text.y = element_blank())
dev.off()

# png('04.topheat.png',w=5,h=4,units = "in",res =600)
# DoHeatmap(UMAP,features = top10$gene,label = F)+NoLegend()+
#   labs(title="", x="Cells separated by clusters", y = "10 most-sig.DEGs in each cluster",size=40)+
#   theme(axis.text.y = element_blank())
# dev.off()

# save.image("result.RData")
save.image(file = "wgcna.RData")
load("result.RData")

## 细胞类型注释------
###SingleR------
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/01_scRNA")
if (! dir.exists("./03_SingleR")){
  dir.create("./03_SingleR")
}
setwd("./03_SingleR")
library(SingleR)
scRNA_nor_singleR <- GetAssayData(UMAP, slot = "data")
hpca.se <- HumanPrimaryCellAtlasData()
hpca.se
clusters=UMAP@meta.data$seurat_clusters
#clusters=TSNE@meta.data$seurat_clusters
pred.hesc <- SingleR(test = scRNA_nor_singleR,
                     ref = hpca.se,
                     labels = hpca.se$label.main,
                     method = "cluster", 
                     clusters = clusters, 
                     quantile = 0.5,
                     assay.type.test = "logcounts", 
                     assay.type.ref = "logcounts")
table(pred.hesc$labels)
celltype = data.frame(ClusterID=rownames(pred.hesc), 
                      celltype=newid, 
                      stringsAsFactors = F) 
UMAP@meta.data$singleR=celltype[match(clusters,celltype$ClusterID),'celltype']
p6 <- DimPlot(UMAP, reduction = "umap", group.by = "singleR", label = T)
p6
phe=UMAP@meta.data
table(phe$singleR)
cell_type_stat <- as.data.frame(sort(table(phe$singleR)))
write.table(cell_type_stat,
            file = "cell_type_stat.txt",
            quote = F)

write_fig(p6,
          file = "01.cell_type_singleR.pdf",
          width = 9,
          height = 7,
          devices = NULL,
          res = 600,
          show = F)
write_fig(p6,
          file = "01.cell_type_singleR.png",
          width = 9,
          height = 7,
          devices = NULL,
          res = 600,
          show = F)
pdf('08.singleR_Group.pdf',w=12,h=7)
p1<-DimPlot(UMAP, reduction = "umap", group.by = "singleR",split.by='Group', pt.size=1.5,label = F,label.size =5)
p1
dev.off()

png('08.singleR_Group.png',w=12,h=7,units='in',res=600)
p1<-DimPlot(UMAP, reduction = "umap", group.by = "singleR", split.by='Group',label = F,pt.size=1.5,label.size =5)
p1
dev.off()
#标记基因气泡图 ------------------------------------------------------------------
marker_gene <- c("DCN","COL6A2","SOX9","KRT5","KRT1","CD207","LYVE1","CPA3","IL1RL1","MLANA","CD68","CTSS","IGHG1","SCN7A","CD3D","TRBC2","SELE","CD93","TAGLN")
marker_gene <-c("DCN","COL6A2","SOX9","KRT5","KRT1","LYVE1","CPA3","IL1RL1","MLANA","CD68","CTSS","SCN7A","CD3D","TRBC2","SELE","CD93","TAGLN")
marker_gene <-c("ALPL","HSPA6","MX1")
marker_heat <- DotPlot(UMAP, features = unique(marker_gene),group.by = 'singleR',cluster.idents = T) + RotatedAxis()
ggsave(filename = '08.hub_bubble.png',marker_heat,width = 10,height = 5)
ggsave(filename = '08.hub_bubble.pdf',marker_heat,width = 10,height = 5)
### 筛选细胞####
{
  ##osteoporosis
  scRNA_osteoporosis<-subset(UMAP,Group=='Acne')
  phe=scRNA_osteoporosis@meta.data
  table(phe$singleR)
  cell_type_osteoporosis <- as.data.frame(sort(table(phe$singleR)))
  colnames(cell_type_osteoporosis)<-c('Celltype','Acne')
  cell_type_osteoporosis<-cell_type_osteoporosis[order(cell_type_osteoporosis$Celltype,decreasing = T),]
  
  ##osteoarthritis 
  scRNA_osteoarthritis <-subset(UMAP,Group=='Control')
  phe=scRNA_osteoarthritis @meta.data
  table(phe$singleR)
  cell_type_osteoarthritis <- as.data.frame(sort(table(phe$singleR)))
  colnames(cell_type_osteoarthritis  )<-c('Celltype','Control')
  cell_type_osteoarthritis<-cell_type_osteoarthritis[order(cell_type_osteoarthritis$Celltype,decreasing = T),]
  cell_type<-merge(cell_type_osteoporosis,cell_type_osteoarthritis,by='Celltype')
  
  
  i<-1
  Acne <-2907   
  Control <- 4038 
  cell_type$unAcne <- NA
  cell_type$unControl <- NA
  while(i<13){
    cell_type$unAcne[i]<- Acne-(cell_type$Acne[i])
    cell_type$unControl[i]<- Control-(cell_type$Control[i])
    i<-i+1
  }
  
  colnames(cell_type)
  write.xlsx(cell_type,'02.cell_type.xlsx')
}


rownames(cell_type)<-cell_type$Celltype
cell_type<-cell_type[,-1]

out <- data.frame()
for (i in 1:nrow(cell_type)){
  t <- chisq.test(matrix(as.vector(t(cell_type[i, 1:4])), ncol=2))
  d <- cell_type[i, ]
  d$p.value <- t$p.value
  d$OR <- t$estimate[[1]]
  d$OR.lower95 <- t$conf.int[1]
  d$OR.upper95 <- t$conf.int[2]
  out <- rbind(out, d)
  
}
write.csv(out,'03_chisq_test.csv',quote=F)

key_cell<-out[out$p.value<0.05,]

write.csv(key_cell,'04_key_cell.csv',quote=F)
{
  library(rstatix)
  result <- list()
  for (i in c(1:12)) {

    stat_res <- chisq_test(matrix(as.vector(t(cell_type[i, 1:2])), nrow =1)) %>%
      adjust_pvalue(method = "BH") %>%
      add_significance("p")
    result[[i]] <- stat_res
  }
  result <- do.call(rbind,lapply(result,data.frame))
  result$celltype <- cell_type$Celltype
  
}
{
  library(rstatix)
  result <- list()
  for (i in c(1:12)) {
    
    stat_res <- chisq_test(matrix(as.vector(t(cell_type[i, 1:4])), ncol=2)) %>%
      adjust_pvalue(method = "BH") %>%
      add_significance("p")
    result[[i]] <- stat_res
  }
  result <- do.call(rbind,lapply(result,data.frame))
  result$celltype <- cell_type$Celltype
}
# {
#   cell_stat <- table(UMAP$orig.ident,UMAP$singleR) %>% as.data.frame()
#   colnames(cell_stat) <- c("sample","cell","freq")
#   cell_stat$group <- ifelse(cell_stat$sample %in% UMAP$orig.ident[grepl("N",UMAP$orig.ident)],"Control","Acne")
#   cell_stat$all <-table(UMAP$orig.ident)
#   cell_stat$Freq <- cell_stat$freq/cell_stat$all
#   stat_res <- cell_stat %>%
#     group_by(cell) %>%
#     wilcox_test(Freq ~ group) %>%
#     adjust_pvalue(method = "BH") %>%
#     add_significance("p")
#   stat_res
#   diff_cell <- stat_res$cell[stat_res$p<0.05]
#   saveRDS(diff_cell,"diff_cell.rds")
# }
library(reshape2)
library(plyr)

cell_type2<-cell_type[,-c(3,4)]
colnames(cell_type2)
cell_type2$Celltype<-rownames(cell_type2)
#colnames(cell_type2)<-c("Celltype", "GSM4423510", "GSM4423511")
mydata <- melt(cell_type2,id.vars="Celltype",variable.name="Group",value.name="Quantity")
ggplot(mydata,aes(x=variable,y=value,fill=Celltype))+
  geom_bar(position = "fill",stat="identity",alpha=0.7)+
  theme_bw()+
  #geom_text(aes(label =Quantity), size = 3, hjust = 0, vjust = 3, position =     "fill") +
  # scale_fill_manual(values=brewer.pal(8, "Set3"))+ 
  theme(axis.title.x =element_text(size=22,color='black', face = "bold" ),
        axis.text.x =element_text(size=18,color='black',  face = "bold" ),
        axis.title.y =element_text(size=22,color='black', face = "bold" ),
        axis.text.y=element_text(size=18,  color='black', face = "bold" ),
        legend.title=element_text(size=20, color='black', face = "bold" ),
        legend.text=element_text(size=18, color='black', face = "bold" ),
        title=element_text(size=20, color='black', face = "bold" ),
        strip.text = element_text(size = 14,color='black', family = "Times", face = "bold"))+
  theme(panel.grid.major=element_blank(),panel.grid.minor=element_blank())+
  labs(x="Celltype",y="Proportion",fill="")

ggsave('11.Proportion.pdf',w=9,h=8)
ggsave('11.Proportion.png',w=9,h=8)
save.image(file = "wgcna.RData")
load("result.RData")
# 细胞通讯--------
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/01_scRNA")
if (! dir.exists("./04_CellChat")){
  dir.create("./04_CellChat")
}
setwd("./04_CellChat")
#安装依赖包：
#install.packages('devtools')
#devtools::install_github("jokergoo/ComplexHeatmap")
#devtools::install_github("sqjin/NMF")
#devtools::install_github("jokergoo/circlize")
#install.packages('reshape2')
#pip install umap-learn

#python中安装umap-learn
#pip install umap-learn
#安装cellchat
#BiocManager::install('tidyverse')
# devtools::install_github("sqjin/CellChat")
# update.packages('igraph')
library(CellChat) 
library(Seurat)
library(ggplot2)
#读入seurat处理后的rds文件
scRNA<-UMAP
#data.input = as.data.frame(GetAssayData(subset(scRNA), slot='counts'))# raw count
data.input<-scRNA@assays$RNA@data # normalized data matrix
meta = scRNA@meta.data # a dataframe with rownames containing cell mata data
save(data.input,meta,file='01.inputdata.rda')
# table(meta$group) 
# cell.use = rownames(meta)[meta$group == "tumor"] 
# data.input = data.input[, cell.use]
# meta = meta[cell.use, ]
table(meta$singleR)
unique(meta$singleR)
# cell<-c("Endothelial_cells",
#         "Epithelial_cells" ,
#         "Hepatocytes",
#         "Monocyte",
#         "NK_cell",
#         "Smooth_muscle_cells",
#         "T_cells")
# meta =meta[meta$singleR%in%cell,]
# data.input<-data.input[,colnames(data.input)%in%rownames(meta)]

##CellChat的输入需要的matrix和meta我们已经准备好，下面开始创建
cellchat <- createCellChat(object = data.input, meta = meta, group.by = "singleR",)
cellchat <- addMeta(cellchat, meta = meta)##增加其他meta信息9
cellchat <- setIdent(cellchat, ident.use = "singleR") # 将 "labels" 设为默认细胞标记类型，这个可以根据自己的数据自定义
levels(cellchat@idents)
unique(cellchat@idents)
cellchat@idents<-droplevels(cellchat@idents,exclude=setdiff(levels(cellchat@idents),unique(cellchat@idents)))

groupSize <- as.numeric(table(cellchat@idents)) # 每组细胞的数量

##基于配受体分析的数据库
CellChatDB <- CellChatDB.human # 包括人和老鼠的，这里我们用小鼠
showDatabaseCategory(CellChatDB)###作者提供了可视化的代码，可以看到该数据库中“Secreted Signaling”占比过半
library(tidyverse)
dplyr::glimpse(CellChatDB$interaction)  ###看一下CellChatDB的基本结构
CellChatDB_interaction <- CellChatDB$interaction
CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling") # 我们这里使用“Secreted Signaling”部分做后续的细胞通讯分析
cellchat@DB <- CellChatDB.use
##表达数据做进一步预处理,节省算力
cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)###首先识别过表达基因（配体——受体）
cellchat <- identifyOverExpressedInteractions(cellchat)###然后识别过表达配受体之间过表达的相互作用   （绕绕绕绕绕....）
# project gene expression data onto PPI network (optional)
cellchat <- projectData(cellchat, PPI.human)

##计算胞间通讯概率，预测通讯网络
cellchat <- computeCommunProb(cellchat)#
#cellchat <- filterCommunication(cellchat, min.cells = 10)##过滤掉小于10个细胞的胞间通讯网络
##胞间通讯网络的输出代码
df.net <- subsetCommunication(cellchat)  
#df.net<-na.omit(df.net)
write.table(df.net,'01.df.net.xls',sep = '\t',row.names = F,quote = F)
##信号通路的水平进一步推测胞间通讯，计算聚合网络
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
##可视化细胞互作的结果
groupSize <- as.numeric(table(cellchat@idents))

## 相互作用数目
# pdf('03.number_of_interactions.pdf',w=6,h=5,family='serif')
netVisual_heatmap(cellchat)
# dev.off()
# png('03.number_of_interactions.png',w=500,h=400,family='serif')
# netVisual_heatmap(cellchat)
# dev.off()
#> Do heatmap based on a merged object
# netVisual_heatmap(cellchat, measure = "weight")
#> Do heatmap based on a merged object


#### circle ####
pdf('01.net_circle_number.pdf',w=7,h=9,family='serif')
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
dev.off()

png('01.net_circle_number.png',w=7,h=9,units='in',res=600,family='serif')
netVisual_circle(cellchat@net$count, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Number of interactions")
dev.off()
# 
pdf('02.net_circle_weight.pdf',w=7,h=9,family='serif')
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weight/strength")
dev.off()

png('02.net_circle_weight.png',w=7,h=9,units='in',res=600,family='serif')
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = T, label.edge= F, title.name = "Interaction weight/strength")
dev.off()
levels(cellchat@idents)
# show all the significant interactions (L-R pairs)



mat <- cellchat@net$count
pdf('03.single_circle.pdf',w=18,h=10)
par(mfrow=c(4,3),xpd=T)
par(mar=c(1,1,1,1))
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0,nrow = nrow(mat),ncol = ncol(mat),dimnames = dimnames(mat))
  mat2[i,] <- mat[i,]
  netVisual_circle(mat2,vertex.weight = groupSize,weight.scale = T,arrow.width = 0.2,
                   arrow.size = 0.1,edge.weight.max = max(mat),title.name = rownames(mat)[i])
}
dev.off()
png('03.single_circle.png',w=1200,h=500)
par(mfrow=c(4,3),xpd=T)
par(mar=c(1,1,1,1))
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0,nrow = nrow(mat),ncol = ncol(mat),dimnames = dimnames(mat))
  mat2[i,] <- mat[i,]
  netVisual_circle(mat2,vertex.weight = groupSize,weight.scale = T,arrow.width = 0.2,
                   arrow.size = 0.1,edge.weight.max = max(mat),title.name = rownames(mat)[i])
}
dev.off()

#需要指定受体细胞和配体细胞
# cellchat@data.signaling
# pdf('04.single_circle.pdf',w=8,h=8)
# netVisual_bubble(cellchat, remove.isolate = FALSE)
# dev.off()
# png('04.single_circle.png',w=700,h=700)
# netVisual_bubble(cellchat, remove.isolate = FALSE)
# dev.off()
# 14.差异分析 -----------------------------------------------------------------
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/01_scRNA")
if (! dir.exists("./05_DEG")){
  dir.create("./05_DEG")
}
setwd("./05_DEG")
UMAP_key_cell <- UMAP[,UMAP$singleR %in% rownames(key_cell)]
ident.1 <- colnames(UMAP_key_cell)[which(UMAP_key_cell$Group=="Acne")]                
ident.2 <- colnames(UMAP_key_cell)[which(UMAP_key_cell$Group=="Control")] 
DEG <- FindMarkers(UMAP_key_cell,
                   ident.1 = ident.1,
                   ident.2 = ident.2,
                   min.pct = 0.1, 
                   logfc.threshold = 0)
colnames(DEG) <- c("P.Value","logFC","pct.1","pct.2","adj.P.Val")
saveRDS(DEG,"DEG.rds")
{
  method <- "adj.P.Val"#P.Value
  logFC_cutoff <- 0.1
  if (logFC_cutoff==0){
    DEG$change <- as.factor(ifelse(DEG[,method] < 0.05,ifelse(DEG$logFC > logFC_cutoff ,'up','down'),'stable'))
  }else{
    DEG$change <- as.factor(ifelse(DEG[,method] < 0.05 & abs(DEG$logFC) > logFC_cutoff,ifelse(DEG$logFC > logFC_cutoff ,'up','down'),'stable'))
  }
  DEG$Symbols <- rownames(DEG)
  table(DEG$change)
  # Down  Not   Up 
  # 178  125  259
}
# write.csv(DEG,"13.DEG_res.csv")
if (logFC_cutoff==0){
  sig_diff <- subset(DEG, DEG[,method] < 0.05)
}else{
  sig_diff <- subset(DEG, DEG[,method] < 0.05 & abs(DEG$logFC) > logFC_cutoff)
}
{
  
}
write.table(DEG,file="01.deg_ALL.txt",sep="\t",quote=F)
write.table(sig_diff,file="02.deg_SIG_1.txt",sep="\t",quote=F)
dim(sig_diff)
# [1] 437   8
up_DEG <- DEG[which(DEG$change == "up"),]
up_DEG <- up_DEG[order(-up_DEG$logFC, up_DEG[,method]),]
down_DEG <- DEG[which(DEG$change == "down"),]
down_DEG <- down_DEG[order(down_DEG$logFC, down_DEG[,method]),]
sig_diff_write <- rbind(up_DEG, down_DEG)
sig_diff_write <- cbind(GeneSymbol=rownames(sig_diff), sig_diff)
length(rownames(sig_diff_write))
# 437
write.csv(sig_diff_write,"14.DEG_sig_res.csv")
if (table(sig_diff_write$change)["down"]>=10){
  if (table(sig_diff_write$change)["up"]>=10){
    data_repel <- rbind(up_DEG[1:10,], down_DEG[1:10,])
  }else{
    data_repel <- rbind(up_DEG, down_DEG[1:10,])
  }
}else{
  if (table(sig_diff_write$change)["Up"]>=10){
    data_repel <- rbind(up_DEG[1:10,], down_DEG)
  }else{
    data_repel <- rbind(up_DEG, down_DEG)
  }
}
library(ggplot2)
library(ggthemes)
library(ggrepel)
DEG$change <- factor(DEG$change, levels =  c("up", "stable", "down"))
disease <- "Acne"
control <- "Control"
max_lfc <- max(DEG$logFC)
min_lfc <- min(DEG$logFC)
max_padj <- round(max(-log10(DEG[,method])))
min_padj <- round(min(-log10(DEG[,method])))
deg_vol_plot <- ggplot(data = DEG,
                       aes(x = logFC,
                           y = -log10(P.Value), 
                           colour = change)) +
  scale_color_manual(values = c("#FC8D62", "#7b7c7d","#66C2A5")) +
  geom_point(size = 1.5, alpha = 0.5, na.rm=T) +
  scale_x_continuous(limits = c(min_lfc*1.7, max_lfc*1.6)) +
  # scale_y_continuous(limits = c(min_padj,350)) +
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
    # hjust = 0,
    max.overlaps = 30,
    xlim = c(max_lfc + max_lfc/4, max_lfc + max_lfc*1.4),
    ylim = c(2, max_padj)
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
    # hjust = 0,
    max.overlaps = 30,
    xlim = c(min_lfc + min_lfc/2, min_lfc + min_lfc*1),
    ylim = c(2, max_padj * 0.99)
  ) +
  geom_hline(yintercept = -log10(0.05),lty = 4,col = "darkgray",lwd = 0.6) +
  geom_vline(xintercept = c(-logFC_cutoff, logFC_cutoff),lty = 4,col = "darkgray",lwd = 0.6) +
  theme_bw(base_size = 12) +
  theme(legend.justification = c(1,1),
        legend.position = c(1,1),
        legend.background = element_rect(fill = "white", color = "black", size = 0.2),
        panel.grid = element_blank(),
        legend.title = element_blank(),
        legend.text = element_text(face="bold",color="black",size=15),
        plot.title = element_text(hjust = 0.5, face = "bold",color = "black",size = 18),
        axis.text = element_text(face = "bold",color = "black",size = 16.5),
        # axis.text.y = element_text(face = "bold",color = "black",size = 12),
        axis.title.x = element_text(face = "bold",color = "black",size = 18),
        axis.title.y = element_text(face = "bold",color = "black",size = 18),
        plot.subtitle = element_text(hjust = 0.5, size = 18, face = "italic", colour = "black")) +
  theme(text = element_text()) +
  labs(x = "log2 (Fold Change)",y = paste0("-log10 (",method,")"),
       title = paste0(disease," vs. ",control),
       subtitle = paste(
         sprintf('Up: %1.0f; Down: %1.0f;', dim(up_DEG)[1], dim(down_DEG)[1]),
         sprintf('Total: %1.0f', dim(sig_diff)[1])))
deg_vol_plot
ggsave(filename = "15.Deg_volcano.png", height = 8, width = 8.5, deg_vol_plot)
ggsave(filename = "15.Deg_volcano.pdf", height = 8, width = 8.5, deg_vol_plot)
save.image(file = "wgcna.RData")
load("result.RData")
#拟时序分析------------------------------------------
setwd("/data/nas1/wanghequan/project/21_YQDZ0406_4/01_scRNA")
if (! dir.exists("./06_monocle")){
  dir.create("./06_monocle")
}
setwd("./06_monocle")
#加载包
library(Seurat)
library(monocle3)
library(tidyverse)
library(patchwork)


#导入我们的用seurat包分析得到的S4对象
pbmc <- UMAP_key_cell

#容易弄混的地方来了
#首先我们要得到seurat对象的表达矩阵
data <- GetAssayData(pbmc, assay = 'RNA', slot = 'counts')

#其次获得meta信息
cell_metadata <- pbmc@meta.data

#然后要获得gene_annotation 
gene_annotation <- data.frame(gene_short_name = rownames(data))
rownames(gene_annotation) <- rownames(data)

#创建CDS对象
cds <- new_cell_data_set(data,
                         cell_metadata = cell_metadata,
                         gene_metadata = gene_annotation)
#为啥要这样呢，这怎么解释呢，你用monocle的包，所以要听它的，还是要走一遍某些流程

#然后就是降维聚类分群
#NormalizeData+ScaleData+RunPCA
cds <- preprocess_cds(cds, num_dim = 50)     #preprocess_cds函数相当于seurat中NormalizeData+ScaleData+RunPCA
plot_pc_variance_explained(cds)    #像seurat一样展示pc数

#umap降维
cds <- reduce_dimension(cds,preprocess_method = "PCA") #preprocess_method默认是PCA

# #tSNE降维
# cds <- reduce_dimension(cds, reduction_method="tSNE")

#聚类
cds <- cluster_cells(cds) 

cds.embed <- cds@int_colData$reducedDims$UMAP
int.embed <- Embeddings(pbmc, reduction = "umap")
int.embed <- int.embed[rownames(cds.embed),]
cds@int_colData$reducedDims$UMAP <- int.embed   #因此我们以后只要是画umap的点图就跟seurat的图片形状是一样的

#画图看一下
plot_cells(cds, reduction_method="UMAP", color_cells_by="seurat_clusters") 


cds <- learn_graph(cds)     #是的，就这么简单，用 learn_graph即可

#画图  我们可以根据meta信息来画出相关的图片
head(colData(cds))
plot_cells(cds,
           color_cells_by = "singleR",
           label_groups_by_cluster=FALSE,
           label_leaves=FALSE,
           label_branch_points=TRUE,
           group_label_size=4,
           cell_size=1.5)                                    #这个图就可以看出细胞直接的分化轨迹了
#黑色的线显示的是graph的结构。
#数字带白色圆圈表示不同的结局，也就是叶子。
#数字带黑色圆圈代表分叉点，从这个点开始，细胞可以有多个结局。
#这些数字可以通过label_leaves和label_branch_points参数设置。
save.image(file = "wgcna.RData")
load("result.RData")
#第一种：
cds = order_cells(cds)  #在前阵子有bug 无法展示，现在好像又可以了
plot_cells(cds,
           color_cells_by = "pseudotime",
           label_cell_groups=FALSE,
           label_leaves=TRUE,
           label_branch_points=TRUE,
           graph_label_size=1.5,
           group_label_size=4,cell_size=1.5)
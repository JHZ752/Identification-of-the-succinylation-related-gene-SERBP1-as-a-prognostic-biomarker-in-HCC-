
setwd("/data/t001/snoopy/Succinylation/空间转录组")
getwd()

## 加载包
library(RColorBrewer) 
library(viridis)
library(wesanderson)

library(Seurat)
library(ggplot2)
source("hcc2t_spatial_plot.R")

col_vector=c('#1F77B4','#F87F13','#359C62','#D32929','#69308E','#8C564C','#F33CA9',
  '#F5E801','#08F7F0','#AFC7E6',"#FFFF99")

n <- 30
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
pie(rep(1,n), col=sample(col_vector, n))
color = grDevices::colors()[grep('gr(a|e)y', grDevices::colors(), invert = T)]
pie(rep(6,n), col=sample(color, n))
col_vector
col_vector =c(wes_palette("Darjeeling1"), wes_palette("GrandBudapest1"), wes_palette("Cavalcanti1"), wes_palette("GrandBudapest2"), wes_palette("FantasticFox1"))
pal <- wes_palette("Zissou1", 12, type = "continuous")
pal2 <- wes_palette("Zissou1", 5, type = "continuous")
pal[3:12]
dev.off()

# doi.org/10.1158/2159-8290.CD-21-0316
#读取数据-------------
stRNA <- Load10X_Spatial(data.dir ="./HCC-2T//", 
                         filename = "filtered_feature_bc_matrix.h5",
                         slice ="HCC2T")
library(Seurat)
library(patchwork)
library(dplyr)


pbc_1 <- SpatialFeaturePlot(stRNA, images = "HCC2T", 
                            features = NULL, alpha = 0) + 
  theme(legend.position = "none") + 
  labs(x = "HCC2T", title = "HCC2T") +   # 设置标题
  theme(plot.title.position = "plot",   # 将标题放置在图形正上方
        plot.title = element_text(hjust = 0.5, size = 20)) +  # 控制标题的大小和位置
  labs(x = "HCC2T")
# 如果你希望标题更大，可以调整标题的大小
pbc_1
ggsave(pbc_1,filename='Figure_HCC2T_HE.pdf',height = 8,width = 8)
dev.off()

plot1 <- VlnPlot(stRNA, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- plot_hcc2t_spatial_feature(stRNA, features = "nCount_Spatial") + theme(legend.position = "right")
plot3 <- wrap_plots(plot1, plot2)
plot3
ggsave(plot3,filename='Figure_HCC2T_ncounts.pdf',height = 6,width = 8)
dev.off()


stRNA[["percent.mt"]] <- PercentageFeatureSet(stRNA, pattern = "^MT[-]")
plot1 <- VlnPlot(stRNA, features = "percent.mt", pt.size = 0.1) + NoLegend()
plot2 <- plot_hcc2t_spatial_feature(stRNA, features = "percent.mt") + theme(legend.position = "right")
plot3 <-wrap_plots(plot1, plot2)
plot3
ggsave(plot3,filename='Figure_HCC2T_mts.pdf',height = 6,width = 8)
dev.off()

# 去除核糖体、线粒体基因
mt_genes <- row.names(stRNA)[grepl("^MT-", row.names(stRNA))]
rps_genes <- row.names(stRNA)[grepl("^RPS", row.names(stRNA))]
mrp_genes <- row.names(stRNA)[grepl("^MRP", row.names(stRNA))]
rpl_genes <- row.names(stRNA)[grepl("^RPL", row.names(stRNA))]
rb_genes <- c(rps_genes, mrp_genes, rpl_genes)

stRNA <- stRNA[!rownames(stRNA) %in% c(rb_genes, mt_genes), ]

#Genes expressed in less that 10 spots are filtered
stRNA <- stRNA[rowSums(GetAssayData(stRNA, assay = "Spatial") > 0) > 10, ]


## SCT是必须地
stRNA <- SCTransform(stRNA, assay = "Spatial", verbose = T)

## 降维聚类-----
stRNA <- RunPCA(stRNA, assay = "SCT", verbose = T)
ElbowPlot(stRNA, ndims=30, reduction="pca") 
dev.off()

stRNA <- FindNeighbors(stRNA, reduction = "pca", dims = 1:30)
stRNA <- FindClusters(stRNA, verbose = T)
stRNA <- RunUMAP(stRNA, reduction = "pca", dims = 1:30)
stRNA <- RunTSNE(stRNA, reduction = "pca", dims = 1:30)


## 可视化------
library(tidydr)
p1 <- DimPlot(stRNA, reduction = "tsne", label = TRUE,group.by = 'seurat_clusters',pt.size = 1,cols = col_vector[1:20])+theme_classic()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
p1
library(ggview)
p1+canvas(width = 6,height = 6)
ggsave(p1,filename='Figure_HCC2T_tsne.pdf',height = 6,width = 6)
dev.off()

library(tidydr)
p2 <- DimPlot(stRNA, reduction = "umap", label = TRUE,group.by = 'seurat_clusters',pt.size = 1,cols = col_vector[1:20])+theme_classic()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
p2
library(ggview)
p2+canvas(width = 6,height = 6)
ggsave(p2,filename='Figure_HCC2T_UMAP.pdf',height = 6,width = 6)
dev.off()


p2 <- SpatialDimPlot(stRNA,label = T)
p2
ggsave(p2,filename='Figure_HCC2T_spatial.pdf',height = 6,width = 6)
dev.off()

## 保存
saveRDS(stRNA,file ='stRNA_HCC2T.RDS')


### 代谢评估
#读取数据
stRNA=readRDS('./stRNA_HCC2T.RDS')

stRNA@assays$RNA=stRNA@assays$SCT

#### scMetabolism评估代谢
#devtools::install_github("YosefLab/VISION")
#devtools::install_github("wu-yc/scMetabolism")

library(scMetabolism)
library(ggplot2)
library(rsvd)

stRNA<-sc.metabolism.Seurat(obj = stRNA, method = "AUCell", 
                            imputation = F, 
                            ncores = 2, 
                            metabolism.type = "KEGG")


input.pathway <- rownames(stRNA@assays[["METABOLISM"]][["score"]])[1:10]
DotPlot.metabolism(obj =stRNA,
                   pathway = input.pathway, 
                   phenotype = "seurat_clusters", norm = "y")

pathways<-stRNA@assays$METABOLISM$score
stRNA$pathway=as.numeric(stRNA@assays$METABOLISM$score['Pyrimidine metabolism',])

p1<-plot_hcc2t_spatial_feature(stRNA,features = 'pathway')
p1
ggsave(p1,filename='Figure_HCC2T_PM.pdf',height = 6,width = 6)
dev.off()
saveRDS(stRNA,file ='stRNA_HCC2T.RDS')





############### deconvolution：去卷积-----
#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
#RCTD---------------https://mp.weixin.qq.com/s/jmNw8yxqV3IsMeLAIJpubg
setwd("/data/t001/snoopy/Succinylation/空间转录组")
getwd()
remove(list = ls())
gc()
source("hcc2t_spatial_plot.R")

getwd()

dir.create('HCC2TTCRDresults') #创建一个TCRDresults的文件夹

library(Matrix)
library(Seurat)
library(spacexr)
library(qs)
library(patchwork)
library(spacexr)
library(ggplot2)
library(ggpubr)
library(gridExtra)
library(reshape2)
library(readr)
library(config)
library(png)

###先定义两个函数，asMatrix和as_matrix，用来快速转化数据
Rcpp::sourceCpp(code='
                
                #include <Rcpp.h>
                
                using namespace Rcpp;
                
                // [[Rcpp::export]]
                
                IntegerMatrix asMatrix(NumericVector rp,
                                       
                                       NumericVector cp,
                                       
                                       NumericVector z,
                                       
                                       int nrows,
                                       
                                       int ncols){
                  
                  int k = z.size() ;
                  
                  IntegerMatrix  mat(nrows, ncols);
                  
                  for (int i = 0; i < k; i++){
                    
                    mat(rp[i],cp[i]) = z[i];
                    
                  }
                  
                  return mat;
                  
                }
                
                ' )

as_matrix <- function(mat){
  row_pos <- mat@i
  col_pos <- findInterval(seq(mat@x)-1,mat@p[-1])
  tmp <- asMatrix(rp = row_pos, cp = col_pos, z = mat@x,
                  nrows =  mat@Dim[1], ncols = mat@Dim[2])
  row.names(tmp) <- mat@Dimnames[[1]]
  colnames(tmp) <- mat@Dimnames[[2]]
  return(tmp)
}

##加载评分后的上皮细胞分组返回总群的总群单细胞文件
library(qs)
sce=qread("sce.allhlmc.qs")
table(sce$celltype)
table(sce$tissue)

# 单细胞水平定好细胞！
###提取单细胞counts
sc_counts <- as_matrix(sce[['RNA']]@counts)
sc_nUMI = colSums(sc_counts)
head(sc_nUMI)


##!!!!!!注意选择自己的列！！！！
cellType=data.frame(barcode=colnames(sce), celltype=sce$celltype)

names(cellType) = c('barcode', 'cell_type')

cell_types = cellType$cell_type; names(cell_types) <- cellType$barcode    # create cell_types named list

cell_types =as.factor(cell_types) # convert to factor data type
levels(cell_types)[levels(cell_types) == "T/NK cell"] <- "T_NK cell"
reference <- spacexr::Reference(sc_counts, cell_types, sc_nUMI)
###构建单细胞reference
reference = Reference(sc_counts, cell_types, sc_nUMI)

rm(sc_counts) #删除环境中的数据，清内存
gc()

# 准备空间数据spatial --------------------------
stRNA <- readRDS("./stRNA_HCC2T.RDS")

# 从 Spatial assay 的 counts layer 读取原始 UMI，保留稀疏矩阵
spatial_assay <- stRNA[["Spatial"]]
if (!"counts" %in% SeuratObject::Layers(spatial_assay)) {
  stop("Spatial assay 中找不到 counts layer")
}
sp_counts <- SeuratObject::LayerData(spatial_assay, layer = "counts")

# 读取 10x 原始阵列坐标，并按 counts 的 spot barcode 排序
positions <- read.csv(
  "./HCC-2T/spatial/tissue_positions_list.csv",
  header = FALSE,
  col.names = c("barcode", "in_tissue", "array_row", "array_col",
                "pxl_row_in_fullres", "pxl_col_in_fullres")
)
barcodes <- colnames(sp_counts)
if (is.null(barcodes) || anyDuplicated(barcodes) || anyDuplicated(positions$barcode)) {
  stop("Spatial counts 或 10x 坐标文件的 spot barcode 缺失或重复")
}
coord_index <- match(barcodes, positions$barcode)
if (anyNA(coord_index)) {
  stop("有 ", sum(is.na(coord_index)), " 个 counts spot 在 10x 坐标文件中找不到")
}
coords <- positions[coord_index, c("array_row", "array_col"), drop = FALSE]
rownames(coords) <- barcodes
colnames(coords) <- c("xcoord", "ycoord")
if (anyNA(coords)) {
  stop("匹配到的 10x spot 坐标中含有缺失值")
}

sp_nUMI <- Matrix::colSums(sp_counts)
puck <- spacexr::SpatialRNA(coords, sp_counts, sp_nUMI)

rm(sp_counts)
gc()

### attention: each celltype should contain more than 25 cells
## if error, go back to delete 

#构建RCTD对象:空转数据和单细胞参考
myRCTD <- create.RCTD(puck, reference, max_cores = 10)

#运行RCTD,运行时间较长半个小时左右
#10X Visium等低分辨率使用full模式(高分辨率可使用doublet)
myRCTD <- run.RCTD(myRCTD, doublet_mode = 'doublet') 


stRNA <- AddMetaData(stRNA, metadata = myRCTD@results$results_df)
stRNA <- use_hcc2t_visium_image(stRNA)
p1 <- SpatialDimPlot(stRNA, group.by = "first_type", images = "HCC2T")
p2 <- SpatialDimPlot(stRNA, group.by = "second_type", images = "HCC2T")
p1 | p2

## 保存结果
save(myRCTD,file ='RCTD_HCC2T.Rdata')



### 应用去卷积的结果
load('RCTD_HCC2T.Rdata')

anno=myRCTD@results$results_df 
#doublet_certain spot为双细胞，first_type第一种细胞
anno=anno[,'first_type',drop=F]
anno2=as.matrix(myRCTD@results$weights) #weights权重：细胞比例
anno2=as.data.frame(anno2)
anno2$celltype=anno$first_type
#anno2包括细胞类型和比例

#导出，csv文件上传到服务器中，后续在python中进行stlearn分析！！！！！！！！！！
write.csv(anno2,file ='RCTD_decon_mat_HCC2T.csv')



#把结果添加到空转数据中
results_df <- myRCTD@results$results_df

#标准化细胞占比权重
weight=myRCTD@results$weights
weight<-normalize_weights(weight)
weight=as.data.frame(weight)

stRNA <- use_hcc2t_visium_image(readRDS('./stRNA_HCC2T.RDS'))
library(Seurat)
stRNA=stRNA[,rownames(results_df)] #先进行筛选保障行数一致
stRNA$celltype1=results_df$first_type
table(stRNA$celltype1)
stRNA$celltype2=results_df$second_type
table(stRNA$celltype2)
#主要看第一个类型first_type
Idents(stRNA)=stRNA$celltype1
table(stRNA$celltype1)
## 结果可视化

celltype_colors <- c(
  "SUhighmc"    = "#1f78b4",  # ↓降低红色攻击性（关键）
  "SUlowmc"     = "#a6cee3",  # 更干净的蓝
  "Monocyte"    = "#fb9a99",  # 柔黄（不刺眼）
  "T_NK cell"      = "#ff7f00",  # 保持（很好）
  "Endothelial cell" = "#33a02c",  # 蓝绿（区分Plasma）
  "Fibroblast"  = "#b2df8a",  # 保持灰
  "B cell"      = "#e31a1c",   # 深绿但偏冷
  "Macrophage"      = "#fdbf6f",   # 深绿但偏冷
  "DC"      = "#6a3d9a",   # 深绿但偏冷
  "Plasma"      = "#cab2d6"   # 深绿但偏冷
)
# 绘制 SpatialDimPlot 并指定颜色
library(ggplot2)
SpatialDimPlot(stRNA, cols = celltype_colors, pt.size.factor = 1.5) + 
  theme(legend.position = "right", 
        legend.key = element_blank(),
        legend.title = element_blank()) + 
  scale_fill_manual(values = celltype_colors) +  
  guides(fill = guide_legend(override.aes = list(size = 4)))   # 调整标题字体大小和加粗
ggsave('2T_RCTD_celltype.pdf',height = 6,width = 8)
dev.off()

table(stRNA$celltype1)
stRNA<-AddMetaData(stRNA,metadata =weight)
su_high_plot <- plot_hcc2t_spatial_feature(stRNA, features = "SUhighmc")
ggplot2::ggsave("SUhighmc_celltype.pdf", plot = su_high_plot, height = 6, width = 6)
dev.off()

save(stRNA,file ='stRNA_HCC2T_RCTD.Rdata')



getwd()
#读取不同亚群的评分比较
load('stRNA_HCC2T_RCTD.Rdata')
library(Seurat)
library(GSVA)
library(tidyverse)
library(pheatmap)
library(clusterProfiler)

#准备文件
genemark<- read.gmt("Succinylation.gmt")

genemark.list <- genemark %>% split(.$term) %>% lapply( "[[", 2)

#准备表达文件
exp<- as.matrix(stRNA@assays$SCT@counts)

#开始GSVA分析
matrix = gsva(exp, 
              genemark.list, 
              kcdf="Poisson",
              method="ssgsea", 
              abs.ranking=T ,parallel.sz=3)

## 添加到seurat对象
stRNA$Succinylation=matrix[1,]
## 作图
source("/data/t001/snoopy/Succinylation/空间转录组/hcc2t_spatial_plot.R")
p1 <- plot_hcc2t_spatial_feature(stRNA, features = "Succinylation")
p1
library(ggview)
p1+canvas(width = 6,height = 6)
ggplot2::ggsave("Figure_HCC2T_Succinylation.pdf", plot = p1, width = 6, height = 6)


rt=stRNA@meta.data
table(rt$celltype1)
rt=rt[,c("celltype1","Succinylation")]
rt<-subset(rt, celltype1 %in% c("SUhighmc","SUlowmc"))
colnames(rt)=c("celltype","Succinylation")
x=colnames(rt)[1]
y=colnames(rt)[2]
#设置比较组（手动指定顺序，让SUlowmc在左边）
group=c("SUlowmc","SUhighmc")
rt$celltype=factor(rt$celltype, levels=group)
comp=combn(group,2)
my_comparisons=list()
for(i in 1:ncol(comp)){my_comparisons[[i]]<-comp[,i]}
#绘制
p1<-ggviolin(rt, x="celltype", y="Succinylation", fill = "celltype",
             xlab=x, ylab=y,
             legend.title=x,
             palette =c("#a6cee3" ,"#1f78b4" ,"#7F3C8D","#F2B701" ,"#E73F74", "#80BA5A", "#E68310" ,"#008695" ,"#8BE0A4","#E15759","#CAB3D6"),#设置颜色
             add = "boxplot", add.params = list(fill="white"))+
  stat_compare_means(comparisons = my_comparisons,symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1), symbols = c("***", "**", "*", "ns")),label = "p.signif")
p1
library(ggview)
p1+canvas(width = 6,height = 7)
ggsave(p1,file='Figure_HCC2T_Succinylation_Epi.pdf',width = 6,height = 7)
dev.off()








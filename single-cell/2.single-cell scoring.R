rm(list = ls())       # 清空变量
gc()  # 触发垃圾回收，释放内存
getwd()

# 2.设置工作路径 ----
setwd("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/1.单细胞多种评分")
getwd()

{
  # Use the server's Seurat 5 for this scoring script.
  local({
    for (pkg in intersect(c("SeuratObject", "Seurat"), loadedNamespaces())) {
      loaded_path <- getNamespaceInfo(asNamespace(pkg), "path")
      if (normalizePath(loaded_path) != normalizePath(file.path(.Library, pkg))) {
        stop("请保存工作并重启 R，再运行此代码块。当前会话已从其他库加载 ",
             pkg, call. = FALSE)
      }
    }
  })
  library(SeuratObject, lib.loc = .Library)
  library(Seurat, lib.loc = .Library)
  library(tidyverse)
  library(Matrix)
  library(stringr)
  library(dplyr)
  library(patchwork)
  library(ggplot2)
  library(SingleR)
  library(CCA)
  library(clustree)
  library(cowplot)
  library(monocle)
  library(tidyverse)
  library(SCpubr)
  library(UCell)
  library(GSVA)
  library(data.table)
  library(irGSEA)
  library(GSEABase)
  library(harmony)
  library(plyr)
  library(readxl)
  library(AUCell)
  library(clusterProfiler)
  library(randomcoloR)
  library(ggpubr)
  library(DoubletFinder) #双细胞检测使用
  library(stringr)  
  library(tidydr)
  library(Nebulosa)
  library(qs)
  mycolors <-c('#E64A35','#4DBBD4' ,'#01A187'  ,'#6BD66B','#3C5588'  ,'#F29F80'  ,
               '#8491B6','#91D0C1','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
               '#739B57','#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
  )
}


gc()
sce.all=qread("/data/t001/snoopy/Succinylation/0.单细胞降维聚类/3-cell/sce.celltype.qs")
table(sce.all$celltype)
table(sce.all$tissue)

# #使用SCP包进行总群绘图
# #使用前请先激活SCP环境
library(SCP)

p1<-CellDimPlot(
  srt = sce.all,
  group.by = c("celltype"),
  reduction = "UMAP",  theme_use = "theme_blank"
)
p1
library(ggview)
p1+canvas(width = 6,height = 6)
ggsave(p1,filename="celltype_UMAP.pdf",width = 6,height = 6)
dev.off()

sce.all$tissue <- factor(sce.all$tissue, levels = c("N", "T"))
p1 <- SCP::CellDimPlot(
  srt = sce.all,
  group.by = "tissue",
  reduction = "UMAP",
  theme_use = "theme_blank",
  # legend.position = "none"
)
p1+canvas(width = 6,height = 6)
ggsave(p1,filename="celltype_tissue_UMAP.pdf",width = 6,height = 6)
dev.off()

# #基因表达
# FeatureDimPlot(
#   srt = sce.all, features = c("ALB"),
#   reduction = "TSNE",
#   theme_use = "theme_blank"
# )


### scoring ，5种方法---------------------------
### 读取基因列表
geneset=read.table('./SRGs.txt',header = T,check.names = F,sep = '\t')
geneset=list(geneset$SRGs)
names(geneset)='SRGs'

gc()


## 1. AUCell评分
cells_rankings <- AUCell_buildRankings(sce.all@assays$RNA@data,  nCores=10, plotStats=TRUE) 

cells_AUC <- AUCell_calcAUC(geneset, cells_rankings,nCores =10, aucMaxRank=nrow(cells_rankings)*0.1)

aucs <- as.numeric(getAUC(cells_AUC)['SRGs', ])
gc()

## 2. Ucells和singscore评分
sce.all <- irGSEA.score(object = sce.all, assay = "RNA",
                        slot = "data", seeds = 123, ncores = 10,
                        msigdb = F,
                        custom = T, geneset = geneset,
                        method = c('UCell','singscore'),
                        kcdf = 'Gaussian')

uc <- as.data.frame(t(SeuratObject::LayerData(
  sce.all, assay = "UCell", layer = "scale.data"
)))
uc<-as.data.frame(t(uc))
singscore <- as.data.frame(t(SeuratObject::LayerData(
  sce.all, assay = "singscore", layer = "scale.data"
)))
singscore<-as.data.frame(t(singscore))
## 3. 新版 GSVA 软件包运行 ssGSEA
# 取标准化的 RNA 表达，保留稀疏格式
exp <- sce.all@assays$RNA@data
invisible(gc())

serial <- BiocParallel::SerialParam()

if ("ondisk" %in% names(formals(GSVA::ssgseaParam))) {
  # 支持磁盘模式的新版
  param <- GSVA::ssgseaParam(
    exp, geneset, normalize = TRUE, ondisk = "yes"
  )
  scores <- GSVA::gsva(param, BPPARAM = serial)
} else {
  # 已更新接口但没有磁盘模式的版本
  batch_size <- 300L
  cells <- seq_len(ncol(exp))
  batches <- split(cells, ceiling(cells / batch_size))
  
  score_parts <- lapply(batches, function(i) {
    block <- as.matrix(exp[, i, drop = FALSE])
    param <- GSVA::ssgseaParam(block, geneset, normalize = FALSE)
    GSVA::gsva(param, verbose = FALSE, BPPARAM = serial)
  })
  
  scores <- do.call(cbind, score_parts)
  scores <- scores[, colnames(exp), drop = FALSE]
  
  # 合并后统一归一化，让所有细胞使用同一个尺度
  score_range <- diff(range(scores))
  if (!is.finite(score_range) || score_range <= 0) {
    stop("得分含无效值或没有变异，请检查表达矩阵和基因集。")
  }
  scores <- scores / score_range
}

# 转置后，每行一个细胞，每列一个基因集
ssgsea <- as.data.frame(t(as.matrix(scores)))
dim(ssgsea)

# 5. addmodulescore自带函数
sce.all=AddModuleScore(sce.all,features = geneset,name = 'Add')

# 组合
score=data.frame(AUCell=aucs,UCell=uc$V1,singscore=singscore$V1,ssgsea=ssgsea$SRGs,Add=sce.all$Add1)

# 对评分进行标准化
score<- scale(score)

# 0-1标准化

normalize=function(x){
  return((x-min(x))/(max(x)-min(x)))}

score=apply(score, 2, normalize)
score=as.data.frame(score)
score$Scoring=rowSums(score)
colnames(sce.all@meta.data)

sce.all$Add1=NULL

# 将score添加入metadata，需要充分理解 
sce.all@meta.data=cbind(sce.all@meta.data,score)

save(score, file = 'GSE149614score_NT.Rdata')
qsave(sce.all, "GSE149614.celltype_NT_scoring.qs")



###开始绘图
load('GSE149614score_NT.Rdata')
sce.all=qread("GSE149614.celltype_NT_scoring.qs")
library(RColorBrewer) 
library(viridis)
library(wesanderson)
library(ggview)

n <- 10
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
pie(rep(1,n), col=sample(col_vector, n))
color = grDevices::colors()[grep('gr(a|e)y', grDevices::colors(), invert = T)]
pie(rep(6,n), col=sample(color, n))
col_vector
col_vector =c(wes_palette("Darjeeling1"), wes_palette("GrandBudapest1"), wes_palette("Cavalcanti1"), wes_palette("GrandBudapest2"), wes_palette("FantasticFox1"))
pal <- wes_palette("Zissou1", 12, type = "continuous")
pal
pal2 <- wes_palette("Zissou1", 5, type = "continuous")
pal[3:12]
dev.off()



Idents(sce.all) <- sce.all$celltype
p1 <- DotPlot(
  sce.all,
  features = colnames(score)
) +
  RotatedAxis() +
  scale_colour_gradientn(
    colours = rev(brewer.pal(n = 11, name = "RdBu"))
  ) +
  labs(
    title = "SRGs score",
    x = "",
    y = ""
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      face = "italic",
      hjust = 1
    ),
    axis.text.y = element_text(face = "bold"),
    legend.position = "right",
    
    # 给绘图面板四周添加黑色边框
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 1
    )
  )
p1
# 预览画布大小
p1 + canvas(width = 10, height = 5)
# 保存图片
ggsave(
  filename = "GSE149614score_NT_dotplot.pdf",
  plot = p1,
  width = 10, height = 5
)


p2<-VlnPlot(sce.all,features = colnames(score),split.by = 'tissue')
p2
library(ggview)
p2+canvas(width = 15,height = 12)
ggsave(p2,filename="6score_NT_VlnPlot.pdf",width = 15,height = 12)
dev.off()

library(viridis)
FeaturePlot(sce.all,features = 'Scoring',split.by = 'tissue',
            cols = magma(10),label = T,reduction = 'tsne')


#定制版TSNE图
dat<- data.frame(sce.all@meta.data, 
                 sce.all@reductions$tsne@cell.embeddings) #TSNE的坐标
#colnames(dat)[ncol(dat)]= "celltype"                 
class_avg <- dat %>%
  group_by(celltype) %>%
  summarise(
    tSNE_1 = median(tSNE_1),
    tSNE_2 = median(tSNE_2)
  )##计算每个细胞类型的中心位置，以便画图展示
library(ggpubr)
library(RColorBrewer)

p3<-ggplot(dat, aes(tSNE_1, tSNE_2))  +
  geom_point(aes(colour  = Scoring)) + 
  scale_colour_gradientn(colours = rev(brewer.pal(n = 10, name = "RdBu")))+
  ggrepel::geom_label_repel(aes(label = celltype),
                            data = class_avg,
                            label.size = 0,
                            segment.color = NA)+
  theme(legend.position = "none") + theme_bw()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())  
p3
ggsave(p3,filename="score_NT_TSNE2.pdf",width = 8,height = 8)
dev.off()




## 作显著性分析
rt=sce.all@meta.data

library(ggsci)
library(ggplot2)
library(ggpubr)
p4<-ggviolin(
  rt,
  x = "celltype",
  y = "Scoring",
  color = "black",
  palette = c("#2e74a0","#bf3d3d"), #小提琴内部颜色
  fill = "tissue",
  xlab = "",
  ylab = "Scoring"
) +
  stat_compare_means(
    aes(group =tissue),
    label = "p.signif", 
    method = "wilcox.test",
    hide.ns = F,
    size = 4.5
  ) +
  theme(axis.text.x = element_text(
    angle = 45,
    hjust = 1,
    vjust = 1
  )) 
p4
ggsave(p4,filename="score_violin_NT.pdf",width = 12,height = 8)
dev.off()


# 计算 Scoring 的中位数
median_value <- median(sce.all$Scoring, na.rm = TRUE)

# 根据中位数将样本分组
sce.all$Group <- ifelse(sce.all$Scoring > median_value, "High", "Low")

#FigureA TSNE图
pdf(file = "TSEN_NT_Scoring.pdf",width =6,height = 5.5)
p2<-DimPlot(sce.all, reduction = "tsne", group.by = "Group",raster=FALSE,label = F, cols =  c("#bf3d3d","#2e74a0"),
            label.size = 3.5,pt.size = 1)+theme_classic()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
p2
dev.off()


rm(list = ls())       # 清空变量
gc()  # 触发垃圾回收，释放内存

{
  # Use the server's Seurat 5 for this scoring script.
  local({
    for (pkg in intersect(c("SeuratObject", "Seurat"), loadedNamespaces())) {
      loaded_path <- getNamespaceInfo(asNamespace(pkg), "path")
      if (normalizePath(loaded_path) != normalizePath(file.path(.Library, pkg))) {
        stop("请保存工作并重启 R，再运行此代码块。当前会话已从其他库加载 ",
             pkg, call. = FALSE)
      }
    }
  })
  library(SeuratObject, lib.loc = .Library)
  library(Seurat, lib.loc = .Library)
  library(tidyverse)
  library(Matrix)
  library(stringr)
  library(dplyr)
  library(patchwork)
  library(ggplot2)
  library(SingleR)
  library(CCA)
  library(clustree)
  library(cowplot)
  library(monocle)
  library(tidyverse)
  library(SCpubr)
  library(UCell)
  library(GSVA)
  library(data.table)
  library(irGSEA)
  library(GSEABase)
  library(harmony)
  library(plyr)
  library(readxl)
  library(AUCell)
  library(clusterProfiler)
  library(randomcoloR)
  library(ggpubr)
  library(DoubletFinder) #双细胞检测使用
  library(stringr)  
  library(tidydr)
  library(qs)
  library(Nebulosa)
  mycolors <-c('#E64A35','#4DBBD4' ,'#01A187'  ,'#6BD66B','#3C5588'  ,'#F29F80'  ,
               '#8491B6','#91D0C1','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
               '#739B57','#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
  )
}


gc()
sce.all=qread("GSE149614.celltype_NT_scoring.qs")

#UMAP图
table(sce.all$celltype)
Idents(sce.all)<-sce.all$celltype
mycolors=c("#1f78b4","#fdbf6f","#fb9a99","#cab2d6","#a6cee3","#b2df8a","#e31a1c","#33a02c","#ff7f00","#6a3d9a")
names(mycolors) <- c('Epithelial','T/NK cell','Macrophage','Monocyte',"Endothelial cell","Fibroblast",'B cell',"DC","Plasma")        
p1<-DimPlot(sce.all, reduction = "umap",group.by = "celltype",cols = mycolors,pt.size = 0.5,
            label = F,label.box = F,label.size = 3,repel = F) + 
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid=element_blank(), # 去网格线
        legend.position = 'right',
        legend.text = element_text(size = 16, color = 'black'),  #右侧标签大小
        legend.title = element_text(size = 16, color = 'black'),
        #panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid")#边框
  )
p1
library(ggview)
p1+canvas(width = 6,height = 5)
ggsave(p1,filename="UMAP_nolabel.pdf",width = 6,height = 5)
dev.off()

#maker图
#提取数据并自行绘图
# 查看Seurat对象元数据的列名
table(sce.all$celltype)
# 首先设置细胞身份标识为'celltype'列
Idents(sce.all) <- 'celltype'
# 设置已有的marker基因集
featureSets <- list(
  'B cell' = c("CD79A", "CD19","MS4A1"),
  DC = c("XCR1","LGALS2","CLEC9A"),
  'Endothelial cell' = c('PECAM1', 'CLDN5', 'CDH5'),
  Fibroblast = c("COL1A2","DCN","ACTA2"),
  Epithelial = c('ALB',"AMBP","ARG1"),
  Macrophage = c('CD68',"CD163" ,'C1QA'),
  Monocyte = c('LYZ', 'S100A9',"S100A8"),
  Plasma = c("JCHAIN", "IGHG1","MZB1"),
  'T/NK cell' = c("CD3D","CD3E","GNLY")
)

# 将所有marker基因合并为一个向量（用于后续排序）
all_genes <- unlist(featureSets)

# 使用DotPlot绘制点图
p <- DotPlot(
  sce.all,
  features = featureSets  # 使用我们定义的基因集
) + 
  RotatedAxis() +  # 旋转x轴标签
  theme(axis.text.x = element_text(size = 8))  # 调整x轴文字大小
p
dev.off()  # 关闭图形设备

# 提取气泡图的数据用于自定义绘图
result_data <- p$data  # 从ggplot对象中提取数据

# 查看数据列名
colnames(result_data)

# 重新整理数据框结构
result_data <- data.frame(
  Function = result_data$feature.groups,  # 基因所属的功能/细胞类型
  Gene = result_data$features.plot,       # 基因名称
  Group = result_data$id,                # 样本/细胞组别
  AvgExpr = result_data$avg.exp.scaled,  # 标准化后的平均表达量
  PctExpr = result_data$pct.exp          # 表达该基因的细胞百分比
)

# 查看平均表达量的范围
range(result_data$AvgExpr)

# 设置Function和Gene的因子水平（保证绘图顺序）
result_data$Function <- factor(result_data$Function, levels = names(featureSets))
result_data$Gene <- factor(result_data$Gene, levels = rev(all_genes))  # 使用rev反转顺序

# 查看Group的分布
table(result_data$Group)

# 获取唯一的Group名称并打印（用于设置因子水平）
dput(unique(result_data$Group))

# 调整细胞类型的顺序（使用上面获取的唯一Group名称）
result_data$Group <- factor(result_data$Group, 
                            levels = dput(names(featureSets)))

# 使用ggplot2自定义绘制点图
p1<-ggplot(result_data, aes(
  y = Group,         # y轴为细胞类型/组别
  x = Gene,          # x轴为基因
  color = AvgExpr,   # 颜色表示平均表达量
  size = PctExpr     # 点大小表示表达百分比
)) +
  geom_point() +  # 绘制点图
  # 设置颜色渐变（使用RdBu调色板，反转颜色顺序）
  scale_color_gradientn(
    colours = rev(RColorBrewer::brewer.pal(n = 10, name = "RdBu")),
    guide = guide_colorbar(ticks.colour = "black", frame.colour = "black"),
    name = "Relative\nExpression"  # 图例标题
  ) +
  # 设置点大小范围和图例
  scale_size_continuous(
    name = "Percentage\nExpressed",  # 图例标题
    range = c(0, 6)                 # 点大小范围
  ) +
  # 添加分面（按功能/细胞类型横向分面）
  facet_grid(
    . ~ Function,          # 横向分面
    scales = "free_x",     # x轴比例自由
    space = "free_x"       # x轴空间自由
  ) +  
  # 使用简约主题
  theme_minimal() +
  # 清空坐标轴标签
  xlab("") + 
  ylab("") +
  # 自定义主题元素
  theme(
    axis.text.x = element_text(
      angle = 90,         # x轴文字旋转90度
      hjust = 1,          # 水平对齐方式
      vjust = 0.5         # 垂直对齐方式
    ),  
    panel.border = element_rect(fill = NA),  # 面板边框
    panel.grid.major = element_blank(),  # 移除主要网格线
    panel.grid.minor = element_blank(),  # 移除次要网格线
    # strip.background = element_rect(fill = "white"),  # 分面标题背景（被注释掉）
    strip.background = element_rect(fill = "#1E5FA3"),  # 分面标题背景设为浅绿色
    strip.text = element_text(face = "bold",color = "white"),  # 分面标题文字加粗
    panel.background = element_rect(fill = "white"),  # 面板背景设为白色
    plot.background = element_rect(fill = "white")   # 绘图区域背景设为白色
  )
p1
library(ggview)
p1+canvas(width = 10,height = 3.5)
ggsave(p1,filename="maker_dotlpot2.pdf",width = 10,height = 3.5)
# 关闭图形设备
dev.off()


##比例图
#患者样本、组织类型、细胞比例及数量图
table(sce.all$patients)
table(sce.all$celltype)
# Order cell type label按照细胞数量进行排序,要从小到大排列
sce.all$celltype <- factor(sce.all$celltype, 
                           levels = c("B cell","Plasma","DC","Fibroblast","Monocyte","Endothelial cell","Macrophage","Epithelial","T/NK cell"))

seu_sel <- sce.all
seu_sel$Sample <- seu_sel$patients

spc_freq_df1 <- as.data.frame(prop.table(table(seu_sel$Sample, seu_sel$celltype), margin = 2))
colnames(spc_freq_df1) <- c("Sample", "major_celltype", "Freq")

spc_freq_df2 <- as.data.frame(prop.table(table(seu_sel$tissue, seu_sel$celltype), margin = 2))
colnames(spc_freq_df2) <- c("Tissue", "major_celltype", "Freq")
mycolors <-c('#E64A35','#4DBBD4' ,'#01A187'  ,'#6BD66B','#3C5588'  ,'#F29F80'  ,
             '#8491B6','#91D0C1','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
             '#739B57','#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
)
p1 <- ggplot(spc_freq_df1) +   
  geom_bar(aes(x = major_celltype, y= Freq*100, fill = Sample),stat = "identity",width = 0.7,size = 0.5)+  
  theme_classic() +  
  labs(x='',y = 'Percentage(%)')+  
  coord_flip()+  
  scale_fill_manual(values = mycolors)+  
  theme(axis.text = element_text(size=20,color = "black"),        
        axis.text.x = element_text(angle = 45,hjust = 1),        
        # axis.text.y= element_blank(),        
        # axis.ticks.y = element_blank(),        
        axis.title = element_text(size=22),        
        legend.text = element_text(size = 12))+
  guides(fill=guide_legend(title ="Patients"))
p1
p2 <- ggplot(spc_freq_df2) +   
  geom_bar(aes(x = major_celltype, y= Freq*100, fill = Tissue),
           stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+   
  theme_classic() +  labs(x='',y = 'Percentage(%)')+ 
  coord_flip()+  scale_fill_manual(values = c("brown","#377eb8"))+  
  theme(axis.text = element_text(size=20,color = "black"),       
        axis.text.x = element_text(angle = 45,hjust = 1),        
        axis.text.y= element_blank(),        
        axis.ticks.y = element_blank(),        
        axis.title = element_text(size=22),        
        legend.text = element_text(size = 12))+guides(fill=guide_legend(title ="Tissue"))        
options(repr.plot.width=10)
p2
spc_freq_df3 <- as.data.frame(table(seu_sel$celltype))
spc_freq_df3$Freq <- spc_freq_df3$Freq / 10000  
p3 <- ggplot(spc_freq_df3) + 
  geom_col(aes(x = Var1, y = Freq), fill = "#6baed6") + 
  theme_classic() +  
  labs(x = '', y = 'Number of cells(x10^3)') + 
  coord_flip() +  
  scale_y_continuous(breaks = seq(0, 1.3, 0.4)) +  
  theme(axis.text = element_text(size = 20, color = "black"),       
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),  # Adjusted alignment
        axis.text.y = element_blank(),        
        axis.ticks.y = element_blank(),       
        axis.title = element_text(size = 22),       
        legend.text = element_text(size = 12)) +
  guides(fill = guide_legend(title = "Tissue"))
p3
options(repr.plot.width=15)                                                     
p4<-p1+p2 + p3 + plot_layout(guides = "collect")
p4
library(ggview)
p4+canvas(width = 12,height = 4.5)
ggsave(p4,file='celltype_cellnumber.pdf',width = 13,height = 7)
dev.off()





#评分Normal和Tumor分裂图
library(ggplot2)
library(patchwork)
library(tidydr)

# 按细胞名对齐 UMAP 坐标和评分
umap <- Seurat::Embeddings(sce.all, "umap")[, 1:2, drop = FALSE]
meta <- sce.all[[]][rownames(umap), , drop = FALSE]

tissue_names <- c(N = "Normal", T = "Tumor",
                  Normal = "Normal", Tumor = "Tumor")

plot_df <- data.frame(
  UMAP_1 = umap[, 1],
  UMAP_2 = umap[, 2],
  Scoring = meta$Scoring,
  Tissue = factor(tissue_names[as.character(meta$tissue)],
                  levels = c("Normal", "Tumor"))
)

plot_df <- subset(plot_df, !is.na(Tissue) & is.finite(Scoring))

# 按旧图的方式，把两组细胞的评分一起分成 10 个等宽区间
plot_df$Score_bin <- as.integer(cut(plot_df$Scoring, breaks = 10,
                                    include.lowest = TRUE))

# 两个面板保持相同的坐标范围和色标
x_limits <- range(plot_df$UMAP_1)
y_limits <- range(plot_df$UMAP_2)

draw_panel <- function(group) {
  ggplot(subset(plot_df, Tissue == group),
         aes(UMAP_1, UMAP_2, color = Score_bin)) +
    geom_point(size = 0.25) +
    scale_color_viridis_c(
      option = "magma", limits = c(1, 10),
      breaks = c(2.5, 5, 7.5, 10), name = "Scoring"
    ) +
    coord_fixed(xlim = x_limits, ylim = y_limits) +
    ggtitle(group)
}

p_normal <- draw_panel("Normal") +
  theme_dr(
    xlength = 0.22, ylength = 0.22,
    arrow = grid::arrow(length = grid::unit(0.15, "inches"), type = "closed")
  ) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(), axis.ticks = element_blank())

p_tumor <- draw_panel("Tumor") +
  theme_void() +
  theme(legend.position = "none")

p2 <- (p_normal + p_tumor + plot_layout(guides = "collect")) &
  theme(plot.title = element_text(hjust = 0.5, size = 16))

p2
ggsave("celltype_scoring_fixed.pdf", plot = p2, width = 9, height = 4.5)



#高低评分图
# 计算 Scoring 的中位数
median_value <- median(sce.all$Scoring, na.rm = TRUE)
# 根据中位数将样本分组
sce.all$Group <- ifelse(sce.all$Scoring > median_value, "High", "Low")
#FigureA TSNE图
pdf(file = "UMAP_NT_Scoring.pdf",width =6,height = 5.5)
p2<-DimPlot(sce.all, reduction = "umap", group.by = "Group",raster=FALSE,label = F, cols =  c("#bf3d3d","#2e74a0"),
            label.size = 3.5,pt.size = 1)+theme_classic()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
p2
dev.off()

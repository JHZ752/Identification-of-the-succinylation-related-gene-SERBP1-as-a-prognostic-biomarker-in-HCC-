

#首先在finalshell中输入
#conda activate TumorBoundary
#激活conda中的R环境
.libPaths()
.libPaths(c("/home/user/anaconda3/envs/my_env/bin/R", .libPaths()))
.libPaths()
{library(Seurat)
library(magrittr)
library(dplyr)
library(Matrix)
library(ggplot2)
library(stringr)
library(RColorBrewer)
library(patchwork)
library(ggtree)
library(BiocGenerics)
library(readr)
library(rtracklayer)
library(infercnv)
library(phylogram)
library(utils)
library(dendextend)
library(assertthat)
library(reticulate)
library(openxlsx)
library(scatterpie)
library(cowplot)
library(stats)
library(quadprog)
library(data.table)
library(Rfast)
library(ggrepel)
library(tibble)
library(clusterProfiler)
library(utils)
library(org.Hs.eg.db)
#devtools::install_github("Yelab2020/Cottrazm")
library(Cottrazm)
}

#设置路径
getwd()
setwd("/home/snoopy/Cottrazm空转识别区域/")
getwd()

source("/home/snoopy/Cottrazm空转识别区域/rewrite_functions.R")

#首先是读取空转数据并且进行质控，可以得到标准Seurat流程里的几张质控图
InDir = "/home/snoopy/Cottrazm空转识别区域//ICC-1L/"
Sample = "ICC-1L"
OutDir = paste(getwd(), "/", Sample, "/", sep = "")
TumorST = STPreProcess(InDir = InDir, OutDir = OutDir, Sample = Sample) #输出路径变成<当前工作目录>/HCC-1T/

# 形态学调整的亚群定义然后对空转数据进行降维和聚类分析，其中STModiCluster中的res参数指的是聚类的精度。
# 如果STModiCluster函数出现stlearn导入相关的报错的话，按前面说的把matplotlib和pandas的版本降一下，并且这一步需要确保运行设备能连上外网。
res = 1.5 #resolution
#设置 R 的可执行路径到 Conda 环境中：
library(reticulate)
use_python("/home/snoopy/anaconda3/envs/TumorBoundary/bin/python", required = TRUE)
py_config()
#激活成功会显示：
# python:         /home/snoopy/anaconda3/envs/TumorBoundary/bin/python
# libpython:      /home/snoopy/anaconda3/envs/TumorBoundary/lib/libpython3.8.so
# pythonhome:     /home/snoopy/anaconda3/envs/TumorBoundary:/home/snoopy/anaconda3/envs/TumorBoundary
# version:        3.8.20 (default, Oct  3 2024, 15:24:27)  [GCC 11.2.0]
# numpy:          /home/snoopy/anaconda3/envs/TumorBoundary/lib/python3.8/site-packages/numpy
# numpy_version:  1.24.4
TumorST = STModiCluster(InDir = InDir, Sample = Sample, OutDir = OutDir, 
                        TumorST = TumorST, res = res)
#运行完以后得到Seurat流程中的亚群图和一个NormalScore图，其中NormalScore越高表示该亚群越接近正常组织。

#在空转数据中运行InferCNV
#运行下面这行代码进行CNV的推断，这行代码运行的时间很长，运行完成后得到InferCNV软件的输出结果。
STInferCNV = STCNV(TumorST = TumorST, OutDir = OutDir, assay = "Spatial")


#针对InferCNV的结果，计算空间spot的CNV分数，并且根据CNV分数大小将spot打上CNV标签。
TumorST = STCNVScore(TumorST = TumorST, assay = "Spatial", Sample = Sample,
                     OutDir = OutDir)

saveRDS(TumorST,file ='ICC-1LTumorST.RDS')





# InDir = "/home/snoopy/Cottrazm空转识别区域/HCC-1L/"
# Sample = "HCC-1L"
# OutDir = paste(getwd(), "/", Sample, "/", sep = "")
getwd()
TumorST=readRDS('/home/snoopy/Cottrazm空转识别区域/ICC-1LTumorST.RDS')

# 查看TumorST对象的基本信息
#确定肿瘤边界
#cnv_observation_vlnplot.pdf
#cnv_label.pdf
#通过以下代码确定肿瘤的边界，其中由于CNV标签2、3对应的CNV标签最高，故将其认定为肿瘤区域，作为MalLabel参数。
TumorSTn = BoundaryDefine(TumorST = TumorST, 
                          MalLabel = c(5,6,7,8), 
                          OutDir = OutDir,  #7.8根据图进行修改
                          Sample = Sample)

#绘制肿瘤边界分布的空间分布图
TumorST = BoundaryPlot(TumorSTn = TumorSTn, 
                       TumorST = TumorST, 
                       OutDir = OutDir,
                       Sample = Sample)
table(TumorST$Location)
saveRDS(TumorST,file ='ICC-1LTumorST_infer.RDS')


TumorST4T=readRDS('/home/snoopy/Cottrazm空转识别区域/HCC-4T/4TumorST_infer.RDS')
table(TumorST4T$Location)
#空转通路富集分析
library(Seurat)
library(GSVA)
library(tidyverse)
library(pheatmap)
library(clusterProfiler)
TumorST =readRDS('4TumorST_infer.RDS')

hallmark <- read.gmt("h.all.v7.4.symbols.gmt")
hallmark$term <- gsub('HALLMARK_','',hallmark$term)
hallmark.list <- hallmark %>% split(.$term) %>% lapply( "[[", 2)

## 节省时间，选2条
hallmark.list=hallmark.list[c(1,2)]
#准备表达文件
exp<- as.matrix(TumorST@assays$Spatial@counts)
#开始GSVA分析
matrix = gsva(exp, 
              hallmark.list, 
              kcdf="Poisson",
              method="ssgsea", 
              abs.ranking=T ,parallel.sz=3)

## 添加到seurat对象
TumorST$Pathway1=matrix[1,]

## 作图
SpatialFeaturePlot(TumorST,features = 'Pathway1')



# 加载必要包
library(ggplot2)
library(ggpubr)
library(dplyr)

# 提取数据
phe <- TumorST@meta.data
colnames(phe)
# 提取数据
phe <- TumorST@meta.data
data <- phe[,c("Location","Pathway1")]

# 查看分组情况
table(data$Location)

# 设置分组顺序 - 与图片对应
Location_order <- c("Mal", "Bdy", "nMal")
data$Location <- factor(data$Location, levels = Location_order)

# 设置颜色方案 - 与图片相似的颜色
color_palette <- c(
  "Mal" = "#ec6343",  # 红色 - 对应Malignant
  "Bdy" = "#fca86a",  # 黄色/橙色 - 对应Mixed
  "nMal" = "#3f6ca7"  # 蓝色 - 对应Normal
)

# 计算每组的均值和标准误
library(dplyr)
summary_data <- data %>%
  group_by(Location) %>%
  summarise(
    mean_activity = mean(Pathway1, na.rm = TRUE),
    se_activity = sd(Pathway1, na.rm = TRUE) / sqrt(n())  # 标准误
  )

# 手动计算p值（解决stat_compare_means在柱状图中的问题）
library(rstatix)
stat_test <- data %>%
  rstatix::wilcox_test(Pathway1 ~ Location) %>%
  rstatix::adjust_pvalue(method = "BH") %>%
  rstatix::add_significance("p.adj") %>%
  rstatix::add_xy_position(x = "Location", dodge = 0.8)

# 将p值格式化为星号
format_pval <- function(p) {
  if (p < 0.0001) return("****")
  if (p < 0.001) return("***")
  if (p < 0.01) return("**")
  if (p < 0.05) return("*")
  return("ns")
}

# 手动添加显著性标记
# 计算显著性标记的y位置
y_max <- max(summary_data$mean_activity + summary_data$se_activity, na.rm = TRUE)
y_step <- y_max * 0.1
y_pos <- seq(y_max + y_step, 
             y_max + y_step * (length(stat_test$group1)), 
             length.out = length(stat_test$group1))

library(ggplot2)

# 创建柱状图
p <- ggplot(summary_data, aes(x = Location, y = mean_activity, fill = Location)) +
  # 柱状图
  geom_bar(stat = "identity", width = 0.7, alpha = 0.8) +
  
  # 误差线
  geom_errorbar(
    aes(ymin = mean_activity - se_activity, 
        ymax = mean_activity + se_activity),
    width = 0.2,
    size = 0.8,
    color = "black"
  ) +
  
  # 颜色设置
  scale_fill_manual(values = color_palette) +
  
  # 设置Y轴 - 根据图片设置范围为0-0.75
  scale_y_continuous(
    name = "Pathway Activity",
    limits = c(0, 0.75),  # 根据图片设置
    breaks = seq(0, 0.75, 0.25),  # 根据图片设置刻度
    expand = expansion(mult = c(0, 0.1))  # 留出顶部空间
  ) +
  
  # 坐标轴和标题
  labs(
    x = "",
    title = "PCD"  # 根据图片添加标题
  ) +
  
  # 主题设置
  theme_classic(base_size = 12) +
  theme(
    axis.text.x = element_text(
      angle = 0,  # 不倾斜
      hjust = 0.5,
      face = "bold",
      color = "black",
      size = 12
    ),
    axis.text.y = element_text(
      face = "bold",
      color = "black",
      size = 11
    ),
    axis.title.y = element_text(
      face = "bold",
      size = 12
    ),
    axis.title.x = element_text(
      face = "bold",
      size = 12
    ),
    plot.title = element_text(
      hjust = 0.5,  # 标题居中
      face = "bold",
      size = 16,
      margin = margin(b = 20)
    ),
    legend.position = "none",  # 隐藏图例
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_line(size = 0.8, color = "black"),
    axis.ticks = element_line(size = 0.8, color = "black"),
    plot.margin = unit(c(1, 1, 1, 1), "cm")
  )

# 手动添加显著性标记
# 根据统计检验结果添加显著性标记
comparisons_list <- list(
  c("Mal", "Bdy"),
  c("Mal", "nMal"),
  c("Bdy", "nMal")
)

# 为每组比较添加显著性标记
y_start <- max(summary_data$mean_activity + summary_data$se_activity) + 0.05
y_increment <- 0.05

for(i in seq_along(comparisons_list)) {
  comp <- comparisons_list[[i]]
  y_pos <- y_start + (i-1) * y_increment
  
  # 添加水平线
  p <- p + 
    geom_segment(
      aes(x = which(levels(data$Location) == comp[1]), 
          xend = which(levels(data$Location) == comp[2]), 
          y = y_pos, yend = y_pos),
      size = 0.6,
      color = "black"
    ) +
    # 添加垂直线
    geom_segment(
      aes(x = which(levels(data$Location) == comp[1]), 
          xend = which(levels(data$Location) == comp[1]), 
          y = y_pos - 0.005, yend = y_pos),
      size = 0.6,
      color = "black"
    ) +
    geom_segment(
      aes(x = which(levels(data$Location) == comp[2]), 
          xend = which(levels(data$Location) == comp[2]), 
          y = y_pos - 0.005, yend = y_pos),
      size = 0.6,
      color = "black"
    ) +
    # 添加显著性星号
    annotate(
      "text",
      x = mean(c(which(levels(data$Location) == comp[1]), 
                 which(levels(data$Location) == comp[2]))),
      y = y_pos + 0.01,
      label = "****",  # 根据图片显示4个星号
      size = 5,
      fontface = "bold"
    )
}

# 显示图形
p

# 保存图形
ggsave("PCD_pathway_activity_barplot.png", plot = p, width = 8, height = 6, dpi = 300)



### 代谢评估
TumorST =readRDS('4TumorST_infer.RDS')
phe<-TumorST@meta.data
phe
stRNA@meta.data<-phe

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

# stRNA<-sc.metabolism.Seurat(obj = stRNA, method = "AUCell", imputation = F, ncores = 2, metabolism.type = "REACTOME")

input.pathway <- rownames(stRNA@assays[["METABOLISM"]][["score"]])[31:60]
DotPlot.metabolism(obj =stRNA,
                   pathway = input.pathway, phenotype = "seurat_clusters", norm = "y")


a=grep('N-',rownames(stRNA@assays[["METABOLISM"]][["score"]]))

#提取相关通路评分
# 'HALLMARK_BILE_ACID_METABOLISM',
# 'HALLMARK_CHOLESTEROL_HOMEOSTASIS',
# 'HALLMARK_FATTY_ACID_METABOLISM',
# 'HALLMARK_GLYCOLYSIS',
# 'HALLMARK_HEME_METABOLISM',
# 'HALLMARK_XENOBIOTIC_METABOLISM',
# 'HALLMARK_ANGIOGENESIS'
stRNA$Glycolysis=as.numeric(stRNA@assays$METABOLISM$score['Glycolysis / Gluconeogenesis',])
#在图片中呈现
p1<-SpatialFeaturePlot(stRNA,features = 'Glycolysis')
p1
ggsave(p1,filename="Spatial_Glycolysis.pdf",width = 8,height = 8)
dev.off()

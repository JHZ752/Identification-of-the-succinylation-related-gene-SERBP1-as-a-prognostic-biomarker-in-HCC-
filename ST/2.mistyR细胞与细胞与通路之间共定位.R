setwd("/data/t001/snoopy/Succinylation/空间转录组")
getwd()
#remove(list = ls())  ##清空当前环境,清空环境没用，只能关掉重启
#空间转录组细胞类型依赖关系预测
#https://mp.weixin.qq.com/s/ivCHKI67JiQFEb7s_yyi9A
#要把前面的函数清空，否则会冲突
## mistyR分析：空间细胞互作分析
# BiocManager::install('mistyR')
#' Run MISTy for spatial interactions between slides
library(mistyR)
load('RCTD_HCC2T.Rdata')
stRNA=readRDS('./stRNA_HCC2T.RDS')

library(Seurat)
library(Seurat)

img <- Read10X_Image("./HCC-2T/spatial", filter.matrix = TRUE)
img <- img[colnames(stRNA)]
DefaultAssay(img) <- DefaultAssay(stRNA)

stRNA[["HCC2T"]] <- NULL
stRNA[["HCC2T"]] <- img
stRNA <- stRNA[, rownames(results_df)]
results_df <- results_df[colnames(stRNA), , drop = FALSE]
results <- myRCTD@results
results_df <- results$results_df

weight=myRCTD@results$weights
weight=as.data.frame(weight)

stRNA=stRNA[,rownames(results_df)]
stRNA$celltype1=results_df$first_type
stRNA$celltype2=results_df$second_type
Idents(stRNA)=stRNA$celltype1

SpatialDimPlot(stRNA)

library(tidyverse)
library(Seurat)
library(mistyR)
library(RColorBrewer)
source("./misty_utilities.R")

future::plan(future::multisession)

#定义共定位的分析函数
run_colocalization <- function(slide, 
                               assay, 
                               useful_features, 
                               out_label, 
                               misty_out_alias = "./results/") {
  # Define assay of each view ---------------
  view_assays <- list("main" = assay,
                      "juxta" = assay,
                      "para" = assay)
  # Define features of each view ------------
  view_features <- list("main" = useful_features, 
                        "juxta" = useful_features,
                        "para" = useful_features)
  # Define spatial context of each view -----
  view_types <- list("main" = "intra", 
                     "juxta" = "juxta",
                     "para" = "para")
  # Define additional parameters (l in case of paraview,
  # n of neighbors in case of juxta) --------
  view_params <- list("main" = NULL, 
                      "juxta" = 5,
                      "para" = 15)
  #这个函数主要用来定义如何界定共定位的距离，在这里我设定了main就是点内，每个点周围的5层spot为点间（juxta），第三种情况就是更远的范围，设置为外围的15层spot（para）  
  misty_out <- paste0(misty_out_alias, 
                      out_label, "_", assay)
  
  run_misty_seurat(visium.slide = slide,
                   view.assays = view_assays,
                   view.features = view_features,
                   view.types = view_types,
                   view.params = view_params,
                   spot.ids = NULL,
                   out.alias = misty_out)
  
  return(misty_out)
}

# 开始运行 ------------------------------------------------------------------------
# read spatial data and RCTD result
# Getting sample annotations (proportion)--------------------------------------------------
prop=as.matrix(myRCTD@results$weights) #需要空间细胞比例weights
dim(prop)
dim(stRNA)

library(SPOTlight)
#粗略的看一下
plotCorrelationMatrix(prop)
plotInteractions(prop, "heatmap")
plotInteractions(prop, "network")
#把prop比例添加到stRNA中命名为RCTD_props，储存在assays中
stRNA[["RCTD_props"]] <- CreateAssayObject(t(prop))
#取名
assay_label <- "RCTD_props"
slide=stRNA #这里的stRNA包含了单细胞空间联合分析的结果
#进行命名
slide_file ='stRNA_HCC2T.RDS' #进行修改命名
slide_id='stRNA_HCC'

# set label
assay <- assay_label
DefaultAssay(slide) <- assay  #将矩阵默认为RCTD_props
#即后续分析不是基于细胞表达量，而是基于细胞比例
useful_features <- rownames(slide)

# 创建一个misy文件夹！
dir.create('misty')
#跑run_colocalization一定要把前面的函数清空，否则会报错
mout <- run_colocalization(slide = slide,
                           useful_features = useful_features,
                           out_label = slide_id,
                           assay = assay,
                           misty_out_alias = "./misty/")

misty_res_slide <- collect_results(mout)
save(misty_res_slide,file ='misty_cell.Rdata')


load('misty_cell.Rdata')

pdf(file = "HCC2TTCRDresults/fig1.pdf",height = 6,width = 8)
mistyR::plot_improvement_stats(misty_res_slide)
dev.off()

pdf(file = "HCC2TTCRDresults/fig2.pdf",height = 6,width = 8)
mistyR::plot_view_contributions(misty_res_slide)
dev.off()


df <- misty_res_slide$importances.aggregated %>%
  filter(view == "intra") %>%
  mutate(Importance = ifelse(is.na(Importance) | Importance < 0, 0, Importance))
p1 <- ggplot(df, aes(Target, Predictor, fill = Importance)) +
  geom_tile(color = "grey65", linewidth = 0.8) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradientn(
    colours = c("white", "#d9f0d3", "#78c679", "#238443"),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    oob = scales::squish,
    na.value = "white",
    name = "Median\nimportance"
  ) +
  coord_fixed() +
  theme_bw() +
  labs(
    x = "Target",
    y = "Predictor",
    title = "Colocation"
  ) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.8),
    axis.text.x = element_text(angle = 90, size = 12, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 18, color = "black"),
    axis.title.y = element_text(size = 18, color = "black"),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5, color = "black")
  )

p1
ggsave(p1,filename='HCC2TTCRDresults/intra.pdf',height = 6,width = 8)
dev.off()

pdf(file = "HCC2TTCRDresults/fig4.pdf",height = 6,width = 8)
mistyR::plot_interaction_communities(misty_res_slide, "intra", cutoff = 0.5)
dev.off()

mistyR::plot_interaction_heatmap(misty_res_slide, "juxta_5", cutoff = 0)

#提取数据重新画图
library(dplyr)
library(ggplot2)
table(misty_res_slide$importances.aggregated$view)

df <- misty_res_slide$importances.aggregated %>%
  filter(view == "juxta_5") %>%
  mutate(Importance = ifelse(is.na(Importance) | Importance < 0, 0, Importance))
p1 <- ggplot(df, aes(Target, Predictor, fill = Importance)) +
  geom_tile(color = "grey65", linewidth = 0.8) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradientn(
    colours = brewer.pal(9, "BuGn"),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    oob = scales::squish,
    na.value = "white",
    name = "Median\nimportance"
  ) +
  coord_fixed() +
  theme_bw() +
  labs(
    x = "Target",
    y = "Predictor",
    title = "immediate neighborhood"
  ) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.8),
    axis.text.x = element_text(angle = 90, size = 12, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 18, color = "black"),
    axis.title.y = element_text(size = 18, color = "black"),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5, color = "black")
  )
p1
ggsave(p1,filename='HCC2TTCRDresults/juxta_5.pdf',height = 6,width = 8)
dev.off()

pdf(file = "HCC2TTCRDresults/fig6.pdf",height = 6,width = 8)
mistyR::plot_interaction_communities(misty_res_slide, "juxta_5", cutoff = 0.5)
dev.off()


library(RColorBrewer)
df <- misty_res_slide$importances.aggregated %>%
  filter(view == "para_15") %>%
  mutate(Importance = ifelse(is.na(Importance) | Importance < 0, 0, Importance))
p1 <- ggplot(df, aes(Target, Predictor, fill = Importance)) +
  geom_tile(color = "grey65", linewidth = 0.8) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradientn(
    colours = brewer.pal(9, "GnBu"),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    oob = scales::squish,
    na.value = "white",
    name = "Median\nimportance"
  ) +
  coord_fixed() +
  theme_bw() +
  labs(
    x = "Target",
    y = "Predictor",
    title = "extended neighborhood (15 spots)"
  ) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.8),
    axis.text.x = element_text(angle = 90, size = 12, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 18, color = "black"),
    axis.title.y = element_text(size = 18, color = "black"),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5, color = "black")
  )
p1
ggsave(p1,filename='HCC2TTCRDresults/para_15.pdf',height = 6,width = 8)
dev.off()

pdf(file = "HCC2TTCRDresults/fig8.pdf",height = 6,width = 8)
mistyR::plot_interaction_communities(misty_res_slide, "para_15", cutoff = 0.5)
dev.off()






#========================
# 细胞-通路共定位
#========================
library(Seurat)
library(progeny)
library(mistyR)
library(dplyr)
library(tidyverse)
source("./misty_utilities.R")
# 重新读入空间对象
stRNA <- readRDS("./stRNA_HCC2T.RDS")
load("RCTD_HCC2T.Rdata")
# 取 RCTD 结果
results <- myRCTD@results
results_df <- results$results_df
# 保证 spot 顺序一致
stRNA <- stRNA[, rownames(results_df)]
# 取细胞比例矩阵
prop <- as.matrix(myRCTD@results$weights)
# 确保 prop 的行名与 stRNA 的 spot 一致
prop <- prop[rownames(results_df), , drop = FALSE]
# 转成 celltype x spot
prop_t <- t(prop)
# 添加到 assay
stRNA[["RCTD_props"]] <- CreateAssayObject(data = prop_t)
#------------------------
# 计算 PROGENy 通路活性
#------------------------
expr_mat <- as.matrix(GetAssayData(stRNA, assay = "Spatial", slot = "data"))
progeny_scores <- progeny(
  expr_mat,
  scale = FALSE,
  organism = "Human",
  top = 500,
  perm = 1,
  z_scores = FALSE
)
# progeny 输出通常是 spot x pathway，所以转置成 pathway x spot
progeny_mat <- t(progeny_scores)
# 确保列顺序和 stRNA spot 一致
progeny_mat <- progeny_mat[, colnames(stRNA), drop = FALSE]
stRNA[["progeny"]] <- CreateAssayObject(data = progeny_mat)
#------------------------
# 检查两个 assay 结构
#------------------------
dim(GetAssayData(stRNA, assay = "progeny", slot = "data"))
dim(GetAssayData(stRNA, assay = "RCTD_props", slot = "data"))
head(rownames(GetAssayData(stRNA, assay = "progeny", slot = "data")))
head(rownames(GetAssayData(stRNA, assay = "RCTD_props", slot = "data")))
#------------------------
# 跑 cell type - pathway colocalization
#------------------------
assay_label <- "progeny"      # pathway
assay_label2 <- "RCTD_props"  # cell type
slide_id <- "sample1"

useful_features <- rownames(GetAssayData(stRNA, assay = assay_label, slot = "data"))
useful_features_ct <- rownames(GetAssayData(stRNA, assay = assay_label2, slot = "data"))

mout_ct <- run_colocalization_ct(
  slide = stRNA,
  assay = assay_label,
  assay2 = assay_label2,
  useful_features = useful_features,
  useful_features_ct = useful_features_ct,
  out_label = slide_id,
  misty_out_alias = "./result/2_"
)
misty_res_ct <- collect_results(mout_ct)
#------------------------
# 画图
#------------------------
mistyR::plot_improvement_stats(misty_res_ct)
mistyR::plot_view_contributions(misty_res_ct)

mistyR::plot_interaction_heatmap(misty_res_ct, "intra", cutoff = 0)
mistyR::plot_interaction_communities(misty_res_ct, "intra", cutoff = 0.5)

mistyR::plot_interaction_heatmap(misty_res_ct, "juxta_5", cutoff = 0)
mistyR::plot_interaction_communities(misty_res_ct, "juxta_5", cutoff = 0.5)

#不带ct的是通路和通路之间的相关性
mistyR::plot_interaction_heatmap(misty_res_ct, "para_15", cutoff = 0)
mistyR::plot_interaction_communities(misty_res_ct, "para_15", cutoff = 0.5)

#intra_ct是细胞和通路之间的相关性
mistyR::plot_interaction_heatmap(misty_res_ct, "intra_ct", cutoff = 0)
mistyR::plot_interaction_heatmap(misty_res_ct, "juxta_ct_5", cutoff = 0)
mistyR::plot_interaction_heatmap(misty_res_ct, "para_ct_15", cutoff = 0)




library(dplyr)
library(ggplot2)

table(misty_res_ct[["importances.aggregated"]][["view"]])

df_ct <- misty_res_ct$importances.aggregated %>%
  filter(view == "intra_ct") %>%
  mutate(Importance = ifelse(is.na(Importance), 0, Importance))

ggplot(df_ct, aes(x = Predictor, y = Target, fill = Importance)) +
  geom_tile(color = "grey70", linewidth = 0.6) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradientn(
    colours = c("white", "#d9f0d3", "#78c679", "#238443"),
    name = "Median\nimportance"
  ) +
  coord_fixed() +
  theme_bw() +
  labs(title = "Cell-pathway colocation", x = "Cell type", y = "Pathway") +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.title = element_text(color = "black"),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

dev.off()



#展示特定几个细胞的空间定位
library(Seurat)
library(dplyr)
library(pheatmap)

# 载入RCTD反卷积后注释的空转结果
load("stRNA_HCC2T_RCTD.Rdata")

SpatialPlot(stRNA)
table(stRNA$celltype1)

cells1 <- WhichCells(stRNA, idents = "High_Epi")
cells2 <- WhichCells(stRNA, idents = "Fibroblast")

SpatialDimPlot(
  stRNA,
  cells.highlight = list(cells1, cells2),
  cols.highlight = c( "#abd5e7", "#78c679","white"),
  cols = "grey85"
)
ggsave('HCC2TTCRDresults/High_Epi_Fibroblast.pdf',height = 6,width = 8)
dev.off()

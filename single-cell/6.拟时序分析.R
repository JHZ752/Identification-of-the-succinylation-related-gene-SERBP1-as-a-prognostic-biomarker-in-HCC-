# 2.设置工作路径 ----
gc()
setwd("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/3.上皮分组拟时序分析/")
getwd()
.libPaths(c(.libPaths(), "/data/t001/R/migrated-R-4.3-20261126"))
options(stringsAsFactors = F)
{ library(Seurat)
  library(monocle)
  library(tidyverse)
  library(ggplot2)
  library(RColorBrewer)
  library(ggpubr)
  library(patchwork)
  library(monocle)
  library(viridis)
  library(scatterpie)
  library(reshape2)
  library(UCell)
  library(qs)
  library(msigdbr)
  library(ggrastr) # 用于散点图光栅化，防止PDF过大卡顿
  mycolors <-c('#E64A35','#4DBBD4' ,'#01A187'  ,'#6BD66B','#3C5588'  ,'#F29F80'  ,
               '#8491B6','#91D0C1','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
               '#739B57','#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
  )
}

# 2. 数据加载与亚群提取
# 读取全局单细胞对象并提取上皮细胞（Epithelial），同时根据文献逻辑，通过综合评分（Scoring）的中位数将上皮细胞划分为放疗耐药高分组（SUhighmc）和低分组（SUlowmc）。

sce.epi<-qread("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/4.提取上皮细胞进行分组富集分析/sce.epi.adjust.qs")

#####CytoTRACE的结果可能会更好
library(CytoTRACE)
#将 sce 对象中的 RNA 计数矩阵提取出来，并转换为一个普通的矩阵
mat <- as.matrix(sce.epi@assays$RNA@counts)
# 接着，用CytoTRACE 函数分化潜能评估
results <- CytoTRACE(mat = mat, ncores = 32)
save(results, file = 'CytoTRACE_results.Rdata')



load('CytoTRACE_results.Rdata')

##############################################################################
# cytotrace的可视化
##############################################################################
#提取出细胞干性得分，重要！！
#绘制一个柱状图，以 pdf文件保存，显示了基于与 CytoTRACE 的相关性而选择的最不分化和最分化的细胞相关的基因。
plotCytoGenes(results,
              numOfGenes = 10,
              outputDir = "./")#图片储存路径
dev.off()
#运行plotCytoTRACE 函数，这个函数会生成两个文件：一个 t-SNE 图的 pdf，
#显示了 CytoTRACE、表型和基因表达，
#一个不同单细胞亚群的CytoTRACE的打分的差异箱线图，反映了不同细胞亚群的分化状态。
phenotype = as.character(sce.epi$Group)
names(phenotype) <- rownames(sce.epi@meta.data)
plotCytoTRACE(results,
              phenotype = phenotype,#细胞类型注释
              gene = NULL,#映射特定基因表达
              outputDir = "./")#图片储存路径
dev.off()


boxdata <- data.frame(Cell = names(results$CytoTRACE),cytoTRACE=results$CytoTRACE)

phenotype<-sce.epi@meta.data
phenotype$Cell<-rownames(phenotype)
colnames(phenotype)
# phenotype<-phenotype[,c('Cell',"stage",'tissue.x',"cnv_score1","Group","cnv_score2","group2")]

#提取出分组
boxdata <- left_join(boxdata,phenotype[,c('Cell','Group')],by='Cell')
boxdata$Group<-boxdata$Group
table(boxdata$Group)
boxdata$Group <- factor(boxdata$Group,levels = c("SUlowmc","SUhighmc"))
library(ggplot2)
library(dplyr)

############绘制雨云图代码##############
###定义绘图函数
{
  "%||%" <- function(a, b) {
    if (!is.null(a)) a else b
  }
  geom_flat_violin <- function(mapping = NULL, data = NULL, stat = "ydensity",
                               position = "dodge", trim = TRUE, scale = "area",
                               show.legend = NA, inherit.aes = TRUE, ...) {
    layer(
      data = data,
      mapping = mapping,
      stat = stat,
      geom = GeomFlatViolin,
      position = position,
      show.legend = show.legend,
      inherit.aes = inherit.aes,
      params = list(
        trim = trim,
        scale = scale,
        ...
      )
    )
  }
  
  #' @rdname ggplot2-ggproto
  #' @format NULL
  #' @usage NULL
  #' @export
  GeomFlatViolin <-
    ggproto("GeomFlatViolin", Geom,
            setup_data = function(data, params) {
              data$width <- data$width %||%
                params$width %||% (resolution(data$x, FALSE) * 0.9)
              
              # ymin, ymax, xmin, and xmax define the bounding rectangle for each group
              data %>%
                group_by(group) %>%
                mutate(ymin = min(y),
                       ymax = max(y),
                       xmin = x,
                       xmax = x + width / 2)
              
            },
            
            draw_group = function(data, panel_scales, coord) {
              # Find the points for the line to go all the way around
              data <- transform(data, xminv = x,
                                xmaxv = x + violinwidth * (xmax - x))
              
              # Make sure it's sorted properly to draw the outline
              newdata <- rbind(plyr::arrange(transform(data, x = xminv), y),
                               plyr::arrange(transform(data, x = xmaxv), -y))
              
              # Close the polygon: set first and last point the same
              # Needed for coord_polar and such
              newdata <- rbind(newdata, newdata[1,])
              
              ggplot2:::ggname("geom_flat_violin", GeomPolygon$draw_panel(newdata, panel_scales, coord))
            },
            
            draw_key = draw_key_polygon,
            
            default_aes = aes(weight = 1, colour = "grey20", fill = "white", size = 0.5,
                              alpha = NA, linetype = "solid"),
            
            required_aes = c("x", "y")
    )
}
#ggolot可视化，全部生成在一个图里面，
P1<-ggplot(boxdata, aes(x = Group,     #x轴分组
                        y = cytoTRACE,     #y轴干性得分
                        fill = Group)) +
  #小提琴图
  geom_flat_violin(aes(fill = Group),position = position_nudge(x = 0.1, y = 0),
                   trim = TRUE, 
                   alpha = .5, 
                   colour = NA)+
  #散点图
  geom_point(aes(x = .55, 
                 y = cytoTRACE, 
                 colour = Group),
             position = position_jitter(width = .05), 
             size = 1, 
             shape = 20)+
  #箱线图
  geom_boxplot(aes(x = Group, 
                   y = cytoTRACE, 
                   fill = Group),
               outlier.shape = NA, 
               alpha = .5, 
               width = .1, 
               colour = "black")+
  #配色
  scale_colour_manual(values =  c("#0072b5","#bc3c29"))+
  scale_fill_manual(values = c("#0072b5","#bc3c29"))+
  #主题背景
  theme_classic()+
  #计算p值
  geom_signif(comparisons = list(c("SUlowmc","SUhighmc")),
              map_signif_level = TRUE,
              test = "wilcox.test")+
  #调整字体大小
  theme(axis.title = element_text(size=15),
        axis.title.x = element_blank(),
        axis.text = element_text(size=12))+
  #添加y轴标题
  # ylim(0,1)+
  ylab('CytoTRACE scores')
P1
library(ggview)
P1+canvas(width = 6,height = 5)
ggsave(P1,filename="CytoTRACE_epigroup.pdf",width = 6,height = 5)


#CytoTRACE与LR评分相关性分析
boxdata <- data.frame(Cell = names(results$CytoTRACE),cytoTRACE=results$CytoTRACE)

phenotype<-sce.epi@meta.data
phenotype$Cell<-rownames(phenotype)
colnames(phenotype)
phenotype<-phenotype[,c('Cell',"SUscore_adjusted")]
#提取出分组
boxdata <- left_join(boxdata,phenotype[,c('Cell','SUscore_adjusted')],by='Cell')
rownames(boxdata)<-boxdata[,1]
boxdata$Cell<-NULL
boxdata$CytoTRACE <- as.numeric(boxdata$cytoTRACE)
boxdata$SUscore_adjusted <- as.numeric(boxdata$SUscore_adjusted)

#散点图
t <- ggscatter(boxdata, x = "SUscore_adjusted", y = "cytoTRACE",
               size = 1.5,
               color = "#F29F80", # 散点颜色
               add = "reg.line",  # 添加回归线
               add.params = list(color = "grey", fill = "grey", size = 1),  # 自定义回归线的颜色
               conf.int = TRUE  # 添加置信区间
) +
  stat_cor(method = "spearman", #pearson,
           label.x = 0.25, # 相关系数标签的 x 坐标
           label.y = 1.2, # 相关系数标签的 y 坐标
           size = 6) +  # 相关系数标签的大小
  xlab("SUscore") +
  ylab("cytoTRACE") +
  theme(plot.title = element_text(hjust = 0.5))
t
library(ggview)
t+canvas(width = 5.5,height = 5)
ggsave(t,filename="CytoTRACE_score_cor.pdf",width = 5.5,height = 5)
dev.off()


#############################################
#####不加CytoTRACE的拟时序分析
##############################################
#Mono.cds <- orderCells(Mono.cds)  #这个地方会报错
#出现Error in if (class(projection) != "matrix") projection <- as.matrix(projection) : the condition has length > 1
#问题后，直接运行：
trace('project2MST', edit = T, where = asNamespace("monocle"))
#在弹出的窗口第35行找到
#if (elass(projection) != "matrix")删除该语句并保存再次运行Mono.cds <- orderCells(Mono.cds)

#monocle构建CDS需要3个矩阵：基因表达矩阵expr.matrix、基因信息文件fd和表型信息文件pd
#1.基因表达矩阵
Mono_tj<-sce.epi
Mono_matrix<-as(as.matrix(GetAssayData(Mono_tj,slot = "counts")), 'sparseMatrix')
#2.表型信息文件pd
sample_ann<-Mono_tj@meta.data
rownames(sample_ann)<-colnames(Mono_matrix)
Mono_pd<-new("AnnotatedDataFrame", data =sample_ann)

#3.构建featuredata，一般featuredata需要两个col，一个是gene_id,一个是gene_short_name,row对应counts的rownames
feature_ann<-data.frame(gene_id=rownames(Mono_matrix),gene_short_name=rownames(Mono_matrix))
rownames(feature_ann)<-rownames(Mono_matrix)
Mono_fd<-new("AnnotatedDataFrame", data = feature_ann)

## 以下代码一律不得修改 ！
#创建CellDataSet对象
Mono.cds<-newCellDataSet(Mono_matrix,
                         phenoData =Mono_pd,
                         featureData =Mono_fd,
                         expressionFamily=negbinomial.size())

#伪时间分析流程（需要时间较长）分别为估计尺度因子和估计离散度，这一步是为后续的差异分析做铺垫
Mono.cds <- estimateSizeFactors(Mono.cds)
Mono.cds <- estimateDispersions(Mono.cds,cores=4, relative_expr = TRUE)

#筛选基因,这里可以根据自己的需要筛选特定的基因：
disp_table <- dispersionTable(Mono.cds)
unsup_clustering_genes <-subset(disp_table, mean_expression >= 0.15 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
Mono.cds <- setOrderingFilter(Mono.cds, unsup_clustering_genes)

#基于关键基因进行降维分析
Mono.cds <- reduceDimension(Mono.cds,
                            max_components = 2,
                            method = 'DDRTree')

#沿着时间轨迹排序细胞
#计算psudotime值：根据关键基因的表达模式及其变化趋势，对细胞进行排序，并据此构建出细胞发育的轨迹。
orderCells <- local({
  f <- monocle::orderCells
  env <- new.env(parent = environment(f))
  
  project <- getFromNamespace("project2MST", "monocle")
  src <- paste(deparse(body(project), width.cutoff = 500L), collapse = "\n")
  src <- sub("suppressWarnings(nei(", "suppressWarnings(.nei(", src, fixed = TRUE)
  body(project) <- parse(text = src)[[1L]]
  
  env$project2MST <- project
  environment(f) <- env
  f
})

Mono.cds <- orderCells(Mono.cds)

head(Biobase::pData(Mono.cds)[, c("Pseudotime", "State")])

#轨迹可视化
colnames(Mono.cds@phenoData@data)
save(Mono.cds,unsup_clustering_genes,file="Mono.cds.hepato_adj.Rdata")




# 结果可视化
# ==============================================================================
# 2. 提取 Monocle2 底层数据，用于 ggplot2 精修 (复现 Figure 5D 和 5E)
# ==============================================================================
# 2.1 提取细胞二维坐标与元数据

library(viridis)
library(scatterpie)
load("Mono.cds.hepato_T.Rdata")

pie_cols <- c("SUhighmc" = "#bc3c29", "SUlowmc" = "#0072b5")
trend_colors <- c("SUhighmc" = "#18927f", "SUlowmc" = "#3e4e7a")
Epi.cds<-Mono.cds
data_df <- t(reducedDimS(Epi.cds)) %>% 
  as.data.frame() %>% 
  dplyr::select(Component_1 = 1, Component_2 = 2) %>% 
  tibble::rownames_to_column("cells") %>% 
  dplyr::mutate(
    State = Biobase::pData(Epi.cds)$State,
    Pseudotime = Biobase::pData(Epi.cds)$Pseudotime,
    Group = Biobase::pData(Epi.cds)$Group
  )

# 2.2 提取纯黑色的轨迹骨架 (Minimum Spanning Tree)
dp_mst <- minSpanningTree(Epi.cds)
reduced_dim_coords <- reducedDimK(Epi.cds)
ica_space_df <- Matrix::t(reduced_dim_coords) %>% 
  as.data.frame() %>% 
  select(prin_graph_dim_1 = 1, prin_graph_dim_2 = 2) %>% 
  mutate(sample_name = rownames(.), sample_state = rownames(.))

edge_df <- dp_mst %>% 
  igraph::as_data_frame() %>% 
  dplyr::select(source = "from", target = "to") %>% 
  
  # 连接起点坐标，并强制使用 dplyr::rename
  dplyr::left_join(ica_space_df, by = c("source" = "sample_name")) %>% 
  dplyr::rename(source_prin_graph_dim_1 = prin_graph_dim_1, 
                source_prin_graph_dim_2 = prin_graph_dim_2) %>%
  
  # 连接终点坐标，并强制使用 dplyr::rename
  dplyr::left_join(ica_space_df, by = c("target" = "sample_name")) %>%
  dplyr::rename(target_prin_graph_dim_1 = prin_graph_dim_1, 
                target_prin_graph_dim_2 = prin_graph_dim_2)

# 打印看一下结果是否成功（应该会看到包含 source, target 以及四列坐标的数据框）
head(edge_df)

# 2.3 准备饼图数据 (追踪 State 1, 2, 3 的位置计算比例)
state_centers <- data_df %>% group_by(State) %>% summarise(X = mean(Component_1), Y = mean(Component_2))

# 2.3 准备饼图数据 (强行指定使用 dplyr 包的函数防冲突)
state_centers <- data_df %>% 
  dplyr::group_by(State) %>% 
  dplyr::summarise(X = mean(Component_1), Y = mean(Component_2))

state_props_wide <- data_df %>%
  dplyr::filter(State %in% c(1, 2, 3)) %>%
  dplyr::group_by(State, Group) %>%
  dplyr::summarise(count = dplyr::n(), .groups = 'drop') %>%  # 关键修复点：加了 dplyr::n() 和 dplyr::summarise
  dplyr::group_by(State) %>%
  dplyr::mutate(prop = count / sum(count)) %>%
  dplyr::select(-count) %>%
  tidyr::pivot_wider(names_from = Group, values_from = prop, values_fill = list(prop=0)) %>%
  dplyr::left_join(state_centers, by = "State") %>%
  # 微调饼图坐标防止遮挡主轴
  dplyr::mutate(
    X_pie = dplyr::case_when(State == 1 ~ X - 1.5, State == 2 ~ X + 1.5, State == 3 ~ X + 1.0, TRUE ~ X),
    Y_pie = dplyr::case_when(State == 1 ~ Y + 1.5, State == 2 ~ Y - 1.5, State == 3 ~ Y + 2.0, TRUE ~ Y)
  )

# ==============================================================================
# 3. 绘制高颜值拟时轨迹图
# ==============================================================================
custom_theme <- theme_void() + theme(legend.position = "right", panel.background = element_rect(fill = "white", color = NA))

# Figure 5D: 拟时序渐变 + 纯黑骨架 + 饼图叠加
p_fig5D <- ggplot() + 
  geom_point_rast(data = data_df, aes(x = Component_1, y = Component_2, color = Pseudotime), size = 0.8) + 
  scale_color_viridis(option = "D", name = "Pseudotime") +
  geom_segment(data = edge_df, aes(x = source_prin_graph_dim_1, y = source_prin_graph_dim_2, 
                                   xend = target_prin_graph_dim_1, yend = target_prin_graph_dim_2), 
               linewidth = 1, linetype = "solid", color = "black", na.rm = TRUE) +
  geom_scatterpie(data = state_props_wide, aes(x = X_pie, y = Y_pie, group = State, r = 0.8), 
                  cols = c("SUhighmc", "SUlowmc"), color = "black", size = 0.3) +
  scale_fill_manual(values = pie_cols, name = "celltype") +
  custom_theme

print(p_fig5D)
library(ggview)
p_fig5D+canvas(width = 5.5,height = 4)
ggsave(p_fig5D, filename='p_fig5D.pdf',width =5.5,height = 4)
dev.off()

# Figure 5E: 分组上色 + 纯黑骨架
p_fig5E <- ggplot() + 
  geom_point_rast(data = data_df, aes(x = Component_1, y = Component_2, color = Group), size = 0.8) + 
  scale_color_manual(values = trend_colors, name = "Group") +
  geom_segment(data = edge_df, aes(x = source_prin_graph_dim_1, y = source_prin_graph_dim_2, 
                                   xend = target_prin_graph_dim_1, yend = target_prin_graph_dim_2), 
               linewidth = 1, color = "black") +
  custom_theme

print(p_fig5E)
library(ggview)
p_fig5E+canvas(width = 5.5,height = 4)
ggsave(p_fig5E, filename='p_fig5E.pdf',width = 5.5,height = 4)
dev.off()

# ==============================================================================
# 5. 随拟时序显著变化的基因热图 (复现 Figure 5F)
# ==============================================================================
library(dplyr)
library(viridis)

# 1. 计算随拟时序变化的差异基因 
sig_genes <- differentialGeneTest(Epi.cds[unsup_clustering_genes, ], 
                                  fullModelFormulaStr = "~sm.ns(Pseudotime)", 
                                  cores = 4) 

# 2. 提取显著性最高的前 100 个基因 (保证热图紧凑美观)
# 直接按 qval 升序排列，然后提取前 100 行的“行名”
sig_genes_sorted <- sig_genes[order(sig_genes$qval), ]
write.csv(sig_genes_sorted,"sig_genes_sorted.csv")

sig_genes_sorted<-read.csv("sig_genes_sorted.csv",header=T,row.names = 1)
top_genes <- rownames(sig_genes_sorted)[1:38]
top_genes
# 3. 定义颜色系 (对齐文献的深蓝-绿-黄渐变)
main_colors <- viridis(100, option = "D") 

p_fig5F <- plot_pseudotime_heatmap(
  Epi.cds[top_genes, ],
  num_clusters = 4,            
  hmcols = main_colors,        
  show_rownames = T,
  cores = 4,
  return_heatmap = T
)
pdf("Fig5F_pseudotime_heatmap.pdf", width = 12, height = 16)
print(p_fig5F)
dev.off()


# ==============================================================================
# 4. 计算通路得分并绘制表达趋势平滑图
# 使用 Hallmark gene sets + Seurat AddModuleScore
# ==============================================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(msigdbr)
library(Seurat)
library(Biobase)
library(reshape2)
library(mgcv)

sce.epi<-qread("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/4.提取上皮细胞进行分组富集分析/sce.epi.adjust.qs")


# 4.1 获取 Hallmark 通路基因
m_df <- msigdbr::msigdbr(
  species = "Homo sapiens",
  category = "H"
)
# target_pathways <- c(
#   "HALLMARK_ANGIOGENESIS",
#   "HALLMARK_APOPTOSIS",
#   "HALLMARK_DNA_REPAIR",
#   "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
#   "HALLMARK_PI3K_AKT_MTOR_SIGNALING"
# )
# genes_list <- m_df %>%
#   dplyr::filter(gs_name %in% target_pathways) %>%
#   split(x = .$gene_symbol, f = .$gs_name)
# # 保证 genes_list 顺序与 target_pathways 完全一致
# genes_list <- genes_list[target_pathways]
# # 只保留在 Seurat 对象中存在的基因，避免 AddModuleScore 因基因缺失报错
# genes_list <- lapply(genes_list, function(x) {
#   intersect(x, rownames(sce.epi))
# })
# # 检查每个通路剩余基因数
# gene_count_check <- sapply(genes_list, length)
# print(gene_count_check)
# 
# # 如果某个通路匹配到的基因过少，建议先检查基因名格式
# if (any(gene_count_check < 5)) {
#   warning("部分通路在 sce.epi 中匹配到的基因少于 5 个，请检查基因名格式是否为 human gene symbol。")
# }

# 获取全部 Hallmark 通路名称，并保持稳定顺序
target_pathways <- m_df %>%
  dplyr::distinct(gs_name) %>%
  dplyr::pull(gs_name) %>%
  sort()

message("Hallmark 通路总数：", length(target_pathways))
# 每个通路对应一个基因向量
genes_list <- m_df %>%
  dplyr::filter(gs_name %in% target_pathways) %>%
  dplyr::distinct(gs_name, gene_symbol) %>%
  dplyr::group_by(gs_name) %>%
  dplyr::summarise(
    genes = list(unique(gene_symbol)),
    .groups = "drop"
  )
# 按 target_pathways 的顺序构建 list
genes_list <- setNames(genes_list$genes, genes_list$gs_name)
genes_list <- genes_list[target_pathways]

# 仅保留 Seurat 对象中实际存在的基因
genes_list <- lapply(genes_list, function(x) {
  intersect(x, rownames(sce.epi))
})

# 检查每个通路匹配到的基因数
gene_count_check <- sapply(genes_list, length)
print(gene_count_check)

# 移除没有匹配基因的通路，防止 AddModuleScore 报错
valid_pathways <- names(gene_count_check)[gene_count_check > 0]
invalid_pathways <- names(gene_count_check)[gene_count_check == 0]

if (length(invalid_pathways) > 0) {
  warning(
    "以下通路在 sce.epi 中未匹配到基因，已跳过：\n",
    paste(invalid_pathways, collapse = ", ")
  )
}

# 可选：过滤基因数太少的通路，例如至少保留 5 个基因
min_gene_num <- 5
valid_pathways <- names(gene_count_check)[gene_count_check >= min_gene_num]

excluded_pathways <- setdiff(target_pathways, valid_pathways)

if (length(excluded_pathways) > 0) {
  warning(
    "以下通路匹配基因数少于 ", min_gene_num, "，已跳过：\n",
    paste(excluded_pathways, collapse = ", ")
  )
}

genes_list <- genes_list[valid_pathways]
target_pathways <- valid_pathways

message("最终参与 AddModuleScore 的 Hallmark 通路数：", length(target_pathways))
# ------------------------------------------------------------------------------
# 4.2 使用 Seurat AddModuleScore 计算通路分数
# ------------------------------------------------------------------------------
# 记录 AddModuleScore 之前已有的 meta.data 列
meta_cols_before <- colnames(sce.epi@meta.data)

sce <- Seurat::AddModuleScore(
  object = sce.epi,
  features = genes_list,
  name = "Hallmark"
)

# 识别 AddModuleScore 新增的列
meta_cols_after <- colnames(sce@meta.data)
new_score_cols <- setdiff(meta_cols_after, meta_cols_before)

print("AddModuleScore 新增的列为：")
print(new_score_cols)

# 检查新生成列数量是否和通路数量一致
if (length(new_score_cols) != length(target_pathways)) {
  stop(
    "AddModuleScore 新生成的分数列数量和 target_pathways 数量不一致。\n",
    "新生成列为：", paste(new_score_cols, collapse = ", ")
  )
}

# 给新生成的 Hallmark 分数列重命名
score_cols_named <- paste0(target_pathways, "_Score")

colnames(sce@meta.data)[match(new_score_cols, colnames(sce@meta.data))] <- score_cols_named

# 再检查是否重命名成功
print("重命名后的通路分数列为：")
print(score_cols_named)

print("当前 sce@meta.data 中包含的通路相关列：")
print(grep("HALLMARK|Hallmark|Scoring", colnames(sce@meta.data), value = TRUE))

# ------------------------------------------------------------------------------
# 添加Scoring 分数
# ------------------------------------------------------------------------------
# 最终需要同步到 Epi.cds 的列
score_cols <- c(score_cols_named, "UCell")

# 检查这些列是否真的存在
missing_score_cols <- setdiff(score_cols, colnames(sce@meta.data))

if (length(missing_score_cols) > 0) {
  stop(
    "以下分数列在 sce@meta.data 中不存在：",
    paste(missing_score_cols, collapse = ", ")
  )
}

print("最终用于绘图的分数列为：")
print(score_cols)

# ------------------------------------------------------------------------------
# 4.3 将 Seurat 中的分数同步到 Monocle 的 pData
# ------------------------------------------------------------------------------
pd <- Biobase::pData(Epi.cds)

common_cells <- intersect(colnames(sce), rownames(pd))

if (length(common_cells) == 0) {
  stop("sce 和 Epi.cds 没有匹配到共同细胞，请检查细胞名是否一致。")
}

message("匹配到共同细胞数：", length(common_cells))

# 再次确认行列都存在
if (!all(common_cells %in% rownames(sce@meta.data))) {
  stop("部分 common_cells 不在 sce@meta.data 的行名中。")
}

if (!all(score_cols %in% colnames(sce@meta.data))) {
  stop(
    "以下列不在 sce@meta.data 中：",
    paste(setdiff(score_cols, colnames(sce@meta.data)), collapse = ", ")
  )
}

# 赋值到 pd
pd[common_cells, score_cols] <- sce@meta.data[common_cells, score_cols, drop = FALSE]

# 写回 Epi.cds
Biobase::pData(Epi.cds) <- pd

# 检查是否写入成功
print("写入 Epi.cds 后的分数列检查：")
print(head(Biobase::pData(Epi.cds)[common_cells, score_cols, drop = FALSE]))
# ------------------------------------------------------------------------------
# 4.4 整理绘图数据
# ------------------------------------------------------------------------------
data_g <- Biobase::pData(Epi.cds) %>%
  dplyr::select(
    Group,
    Pseudotime,
    dplyr::all_of(score_cols)
  ) %>%
  tidyr::drop_na()

data_long_g <- reshape2::melt(
  data_g,
  id.vars = c("Group", "Pseudotime"),
  measure.vars = score_cols,
  variable.name = "Pathway",
  value.name = "Relative_expression"
) %>%
  dplyr::mutate(
    Pathway = gsub("^HALLMARK_|_Score$", "", Pathway)
  ) %>%
  dplyr::mutate(
    Pathway = dplyr::if_else(Pathway == "UCell", "Scoring", Pathway)
  )

# 按 Hallmark 原始顺序排列，MCD 放在最后
pathway_order <- c(
  gsub("^HALLMARK_", "", target_pathways),
  "Scoring"
)

data_long_g$Pathway <- factor(
  data_long_g$Pathway,
  levels = pathway_order
)
data_long_g$Pathway
# ------------------------------------------------------------------------------
# 4.5 绘制 Figure 5G 风格拟时序趋势图
# ------------------------------------------------------------------------------
n_pathways <- length(unique(data_long_g$Pathway))
facet_ncol <- 4
facet_nrow <- ceiling(n_pathways / facet_ncol)

p_fig5G <- ggplot2::ggplot(
  data_long_g,
  ggplot2::aes(
    x = Pseudotime,
    y = Relative_expression,
    color = Group
  )
) +
  ggplot2::geom_smooth(
    ggplot2::aes(fill = Group),
    method = "gam",
    formula = y ~ s(x, bs = "cs"),
    linewidth = 0.7,
    se = TRUE,
    alpha = 0.2
  ) +
  ggplot2::scale_color_manual(values = trend_colors) +
  ggplot2::scale_fill_manual(values = trend_colors) +
  ggplot2::facet_wrap(
    ~Pathway,
    scales = "free_y",
    ncol = facet_ncol
  ) +
  ggplot2::labs(
    x = "Pseudotime",
    y = "Relative expression"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    strip.text = ggplot2::element_text(size = 8),
    axis.title = ggplot2::element_text(size = 11),
    axis.text = ggplot2::element_text(size = 8),
    legend.position = "top"
  )

print(p_fig5G)

# 根据通路数动态调整图像高度
ggplot2::ggsave(
  "Figure_5G_All_Hallmark_Trends.pdf",
  plot = p_fig5G,
  width = 16,
  height = max(8, facet_nrow * 3.2),
  device = cairo_pdf
)
dev.off()

# 将所有的结果进行拼图保存
library(patchwork)
library(ggplotify)

# 1. 确保热图被转换为 ggplot 对象
p_fig5F_ggplot <- as.ggplot(p_fig5F)

# 2. 像搭乐高一样设计“画板阵列” (将总宽度划分为 16 格)
# 第1行: A=图A(5格), B=图B(5格), C=图C(6格，给P值留空间)
# 第2行: D=图D(9格，包含饼图需更宽), E=图E(7格)
# 第3行: F=热图(独占16格全宽)
# 第4行: G=趋势图(独占16格全宽)
layout_design <- "
  AAAAABBBBBCCCCCC
  DDDDDDDDDEEEEEEE
  FFFFFFFFFFFFFFFF
  GGGGGGGGGGGGGGGG
"

# 3. 将 7 张图依次相加，并套用设计好的网格阵列！
final_figure_5 <-  p_fig5D + p_fig5E + p_fig5F_ggplot  +
  plot_layout(design = layout_design, heights = c(1, 1.2, 1.5, 1.5)) +
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 24, face = 'bold'))

# 4. 导出为高清 PDF
ggsave("Figure_5.pdf", 
       plot = final_figure_5, 
       width = 20,      # 稍微加宽一点，防止图 C 的 P 值被挤压
       height = 24,     
       device = cairo_pdf) 

ggsave("Figure_5G_Trends.pdf", plot = p_fig5G, width = 16, height = 6, device = cairo_pdf)





Mono.cds=readRDS(file = 'Mono.cds.hepato.RDS')
#State轨迹分布图
#绘图：分别按照细胞状态、时间、细胞类型、细胞来源上色
p1 <- plot_cell_trajectory(Mono.cds, color_by = "State",cell_size = 1) 
p1
table(Mono.cds$Group)
#按照计算的细胞状态进行分面展示，以便清晰地展示每个细胞状态的位置
#按照计算的细胞状态进行分面展示，以便清晰地展示每个细胞状态的位置
p2 <- plot_cell_trajectory(Mono.cds, color_by = "Pseudotime",cell_size = 1)  #对 Pseudotime 进行着色（Pseudotime是monocle 2
p2
p3 <- plot_cell_trajectory(Mono.cds, color_by = "Group",cell_size = 1)+ scale_color_manual(
  values = c(
    "SUlowmc" = "#0072b5",
    "SUhighmc" = "#bc3c29"
  ))
p3
##合并出图
plotc <- p1|p2|p3
plotc
library(ggview)
plotc+canvas(width = 10,height = 4)
ggsave(plotc, filename='monocle.pdf',width = 10,height = 4)
dev.off()

####分组和细胞分化的比例图
library(dplyr)
Ratio <- Mono.cds@phenoData@data %>%
  group_by(Group, State) %>%
  tally(name = "n") %>%  # Use tally() to count occurrences, and specify column name "n"
  group_by(Group) %>%
  mutate(Freq = n / sum(n) * 100) %>%
  ungroup()
# 关键修改：设置 factor 的水平顺序
Ratio$Group <- factor(Ratio$Group, levels = c("LCNV", "MCNV", "HCNV"))

p1<-ggplot(Ratio, aes(x = Group, y = Freq, fill = State))+
  geom_col()+
  geom_text(aes(label = paste(round(Freq, 1),"%")), 
            position = position_stack(vjust = 0.5))+
  theme_classic()+
  theme(axis.ticks = element_line(linetype = "blank"),
        legend.position = "top",
        panel.grid.minor = element_line(colour = NA,linetype = "blank"), 
        panel.background = element_rect(fill = NA),
        plot.background = element_rect(colour = NA)) +
  labs(x = " ", fill = NULL)+labs(y = 'Relative proportion(%)')+
  scale_fill_manual(values = c("#0072b5", "#7BAFDE","#FB8072",  "#882E72","#B17BA6", 
                               "#FF7F00", "#FDB462", "#E7298A", "#E78AC3","#33A02C", 
                               "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D","#E6AB02"))+
  theme_few()+
  theme(plot.title = element_text(size=12,hjust=0.5))
p1
library(ggview)
p1+canvas(width = 4,height = 5)
ggsave(p1,filename="State_cnv.pdf",width = 4,height = 5)


##############################################################################
#细胞周期计算
##############################################################################
sce = CellCycleScoring(object = sce, 
                       g2m.features = cc.genes$g2m.genes,
                       s.features = cc.genes$s.genes)

table(sce$Group,sce$Phase)
library(dplyr)
library(ggthemes)
Ratio <- sce@meta.data %>%
  group_by(Group, Phase) %>%
  tally(name = "n") %>%  # Use tally() to count occurrences, and specify column name "n"
  group_by(Group) %>%
  mutate(Freq = n / sum(n) * 100) %>%
  ungroup()
# 关键修改：设置 factor 的水平顺序
Ratio$Group <- factor(Ratio$Group, levels = c("SUlowmc", "SUhighmc"))

p1<-ggplot(Ratio, aes(x = Group, y = Freq, fill = Phase))+
  geom_col()+
  geom_text(aes(label = paste(round(Freq, 1),"%")), 
            position = position_stack(vjust = 0.5))+
  theme_classic()+
  theme(axis.ticks = element_line(linetype = "blank"),
        legend.position = "top",
        panel.grid.minor = element_line(colour = NA,linetype = "blank"), 
        panel.background = element_rect(fill = NA),
        plot.background = element_rect(colour = NA)) +
  labs(x = " ", fill = NULL)+labs(y = 'Relative proportion(%)')+
  scale_fill_manual(values = c("#1965B0", "#7BAFDE","#FB8072",  "#882E72","#B17BA6", 
                               "#FF7F00", "#FDB462", "#E7298A", "#E78AC3","#33A02C", 
                               "#B2DF8A", "#55A1B1", "#8DD3C7", "#A6761D","#E6AB02"))+
  theme_few()+
  theme(plot.title = element_text(size=12,hjust=0.5))
p1
p1+canvas(width = 5,height = 5)
ggsave(p1,filename="Phase_MCD.pdf",width = 5,height = 5)




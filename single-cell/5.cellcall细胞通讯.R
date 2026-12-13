# 基于 CellCall 的肿瘤微环境细胞通讯分析 (复现 Figure 8)
# 1. 环境准备与全局注释整合
# 文献 Figure 8 的核心在于：探究放疗耐药上皮细胞 (MCDRhighepi) 是如何通过配受体与微环境中的其他细胞（尤其是内皮细胞 Endothelial）进行交流的。 因此，我们需要把前期细分的上皮细胞标签融合回全局的单细胞对象中，不过这一步我们在复现Figure4的时候已经完成啦。

setwd("/home/snoopy/MCDR/GSE149614单细胞多种评分/5.cellcall细胞通讯/")
getwd()
gc()
# 清空环境并加载依赖包
rm(list=ls())
library(Seurat)
library(stringr)
library(cellcall)
library(ggplot2)
library(ComplexHeatmap)
library(grid)

# 1. 加载全局数据
sce.all=readRDS("/home/snoopy/MCDR/GSE149614单细胞多种评分/1.单细胞多种评分/GSE149614.celltype_NT_scoring.rds")
#提取上皮细胞
table(sce.all$tissue)
scRNA_T=subset(sce.all,tissue=='T')
scRNA_T_epi=scRNA_T[,scRNA_T$celltype %in% c("Hepatocyte")]

## 可以记忆这样的分细胞亚组的形式
scRNA_T_epi$MCDR_group=ifelse(scRNA_T_epi$Scoring > median(scRNA_T_epi$Scoring),'MCDRhighepi','MCDRlowepi')
scRNA_T_other=subset(scRNA_T,celltype != 'Hepatocyte')
table(scRNA_T_other$celltype)
## 记得同等地给一列，与celltype保持一致即可。
scRNA_T_other$MCDR_group=scRNA_T_other$celltype

scRNA_cellcall=merge(scRNA_T_other,scRNA_T_epi)
table(scRNA_cellcall$MCDR_group)
scRNA_cellcall$celltype<-scRNA_cellcall$MCDR_group

library(cellcall)

# 整理cellcall所需要的形式！
#提取 Counts 并转换为矩阵，最后转为数据框
counts=as.data.frame(scRNA_cellcall@assays$RNA@counts)
colnames(counts)
# 确保没有点(.)、横杠(-)等非法字符，只保留下划线连接
colnames(counts)=stringr::str_replace(colnames(counts),pattern = '_',replacement = '-')
colnames(counts)
colnames(counts)=paste0(colnames(counts),'_',scRNA_cellcall$celltype)
colnames(counts)

gc()

# names.field标识-所分开的第几个元素
# names.delin最好为-
#创建对象
mt <- CreateNichConObject(data=counts, min.feature = 3,
                          names.field = 2,
                          names.delim = "_",   # 双下划线
                          source = "UMI",
                          scale.factor = 10^6,
                          Org = "Homo sapiens",
                          project = "Microenvironment")

#计算通讯分数
mt <- TransCommuProfile(object = mt,
                        pValueCor = 0.05, # 目标基因与 TF 相关性显著性阈值
                        CorValue = 0.1,# 相关系数阈值
                        topTargetCor=1,
                        p.adjust =0.05,  ## 若无通路，可放大到1
                        use.type="median",
                        probs = 0.9,# 设置表达百分位数
                        method="weighted",# 加权计算下游激活得分（默认且推荐）
                        IS_core = TRUE,
                        Org = 'Homo sapiens')

# 运行时间长，记得保存
save(mt,file ='cellcall_result.Rdata')


# 3. 绘制 Figure 8A：细胞通讯和弦图 (Circos Plot)
# 展示 MCDRhighepi 与微环境中其他主要细胞类型（如成纤维细胞、内皮细胞、巨噬细胞等）的整体通讯强度。

# 重新加载对象（如果之前已经跑完）
load("cellcall_result.Rdata")
test <-mt 
rm(mt)
# 1. 提取实际存在的活跃细胞类型
n <- test@data$expr_l_r_log2_scale
active_cells <- unique(unlist(strsplit(colnames(n), "-")))
active_cells

# 2. 定义颜色字典 (根据你的实际亚群调整)
my_colors <- c(
  "MCDRhighepi" = "#b5591f", 
  "MCDRlowepi" = "#666867",
  "Endothelial" = "#bcaad0", 
  "Fibroblast" = "#f5b985",
  "Marcophage" = "#f4f097", 
  "T" = "#219573",
  "B" = "#7bc27d",
  "NK" = "#df1b78",
  "DC" = "#32659f",
  "Monocyte" = "#84B1ED",
  "Plasma" = "#ce5e16"
)

# 匹配并过滤出活跃细胞的颜色
cell_color_df <- data.frame(color = my_colors[active_cells], stringsAsFactors = FALSE)
rownames(cell_color_df) <- active_cells

# 3. 定义绘图排序 (确保 MCDRhighepi 在关键位置)
my_order <- c("MCDRhighepi", "MCDRlowepi", "Marcophage", "Fibroblast", "Endothelial", "Monocyte", "DC","NK", "T", "B", "Plasma")

my_order_fixed <- my_order[my_order %in% active_cells]

cell_color_df_fixed <- cell_color_df[my_order_fixed, , drop=FALSE]

# 4. 绘制并导出和弦图
# 3. 再次绘图，并将 gap.degree 降低到 1
pdf("ViewInterCircos.pdf", width = 12, height = 12)
ViewInterCircos(
  object = test,
  font = 2,
  cellColor = cell_color_df_fixed,
  lrColor = c("#F16B6F", "#84B1ED"),
  arr.type = "big.arrow",
  arr.length = 0.04,
  trackhight1 = 0.05,
  slot = "expr_l_r_log2_scale",
  linkcolor.from.sender = TRUE,
  gap.degree = 0.5,
  order.vector = my_order_fixed,
  trackhight2 = 0.03,
  track.margin2 = c(0.01, 0.03),
  DIY = FALSE
)
dev.off()



# 4. 绘制 Figure 8B：核心通讯方向的通路激活气泡图
# 复现文献中展示的，由 MCDRhighepi 发出的信号主要激活了哪些下游通路（如 Focal adhesion, MAPK signaling 等）。

# 1. 定义文献关注的核心通讯方向 (发送者-接收者)
target_pairs <- c(
  "MCDRhighepi-Endothelial",  
  "MCDRhighepi-Fibroblast",
  "MCDRhighepi-MCDRlowepi",
  "MCDRhighepi-MCDRhighepi"
)

# 保留数据中实际存在的配对
available_pairs <- intersect(target_pairs, colnames(n))

# 2. 超几何通路富集分析
pathway.hyper.list <- lapply(available_pairs, function(i){
  getHyperPathway(data = n, object = test, cella_cellb = i, Org = "Homo sapiens")
})

# 3. 整合数据并绘图
myPub.df <- getForBubble(pathway.hyper.list, cella_cellb = available_pairs)

p_fig8B <- plotBubble(myPub.df) + 
  theme_bw() + 
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, color = "black", face = "bold"),
    axis.text.y = element_text(color = "black", face = "italic"),
    panel.grid = element_blank()
  ) +
  labs(title = "Activated Pathways in MCDRhighepi Communication")

print(p_fig8B)

ggsave("Figure_8B.pdf", 
       plot = p_fig8B, 
       width = 8, 
       height = 7)

# 5. 绘制 Figure 8C：配受体 (L-R) 对通讯得分热图
# 提取具体的配受体分子（如 VEGFA-KDR, EFNA3-EPHA2），并使用 ComplexHeatmap 实现文献中的“标签置顶且倾斜 45 度”的高级排版。

# 1. 定义分析的细胞通讯方向
target_cell_pairs <- c(
  "MCDRhighepi-MCDRhighepi",
  "MCDRhighepi-RRlowepi",
  "MCDRhighepi-Fibroblast",
  "MCDRhighepi-Endothelial",
  "Fibroblast-MCDRhighepi",
  "Endothelial-MCDRhighepi"
)

# 2. 矩阵过滤与转置
sub_mat <- n[, intersect(target_cell_pairs, colnames(n))]
# 过滤掉通讯得分过低的噪音 L-R 对
sub_mat <- sub_mat[rowSums(sub_mat > 0.05) > 0, ]
plot_mat <- t(sub_mat) # 转置：行=细胞对，列=L-R分子对

# 3. 使用 ComplexHeatmap 绘制顶级热图
my_palette <- colorRampPalette(c("#4370ab", "#f6e9a3", "#cf3c31"))(100)
cell_size <- 6 # 设定正方形单元格大小 (mm)

ht <- Heatmap(plot_mat,
              # 标签置顶与倾斜
              column_names_side = "top",
              column_names_rot = 45,          
              column_names_gp = gpar(fontsize = 9, fontface = "bold.italic"), 
              row_names_gp = gpar(fontsize = 10, fontface = "bold"),
              
              # 禁用行列聚类，强制保持输入的顺序
              cluster_rows = FALSE,            
              cluster_columns = FALSE,         
              
              name = "NES",
              col = my_palette,
              
              # 强制单元格为正方形
              width = unit(ncol(plot_mat) * cell_size, "mm"), 
              height = unit(nrow(plot_mat) * cell_size, "mm"),
              
              # 绘制白色网格线
              rect_gp = gpar(col = "white", lwd = 0.5) 
)

# 4. 导出为高分辨率 PDF (必须显式调用 draw)

pdf("Figure_8C.pdf", width = 8, height = 7)
draw(ht, padding = unit(c(25, 10, 10, 10), "mm")) # 顶部预留给倾斜文字
dev.off()
## png 
##   2
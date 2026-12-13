
rm(list = ls())       # 清空变量
gc()  # 触发垃圾回收，释放内存

# 优先使用服务器系统库
user_lib <- "/data/t001/R/x86_64-pc-linux-gnu-library/4.5"
.libPaths(c(user_lib, .libPaths(), "/usr/lib/R/library"))

# 从系统库加载
library(Seurat)
library(SCP)
library(qs)
library(ggplot2)


# 2.设置工作路径 ----
setwd("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/4.提取上皮细胞进行分组富集分析")
getwd()


sce<-qread("sce.epi.adjust.qs")
colnames(sce@meta.data)
table(sce$Group)
sce$Group <- factor(sce$Group, levels = c("SUlowmc", "SUhighmc"))
p1<-FeatureStatPlot(
  srt = sce, group.by = "Group", bg.by = "Group",
  stat.by = c("SUscore_adjusted"), add_box = TRUE,
  comparisons = list(
    c("SUlowmc", "SUhighmc")
  )
)
library(ggview)
p1+canvas(width = 5,height = 6)
ggsave(filename="Group_score_voli.pdf",plot=p1,width = 5,height = 6)

table(sce$patients)



# 1. 检查患者配对
groups <- c("SUlowmc", "SUhighmc")
min_cells <- 1L  # 每位患者的每组至少有多少个细胞

meta <- sce[[]][, c("patients", "Group"), drop = FALSE]
meta$patients <- as.character(meta$patients)
meta <- meta[
  !is.na(meta$patients) & nzchar(meta$patients) & meta$Group %in% groups,
  , drop = FALSE
]
meta$Group <- factor(meta$Group, levels = groups)

cell_n <- with(meta, table(patients, Group))
print(cell_n)

paired_patients <- rownames(cell_n)[rowSums(cell_n >= min_cells) == 2L]
if (length(paired_patients) < 2L) {
  stop("符合条件的配对患者少于 2 位，请检查上面的细胞数交叉表。")
}

meta <- meta[meta$patients %in% paired_patients, , drop = FALSE]
message("纳入配对患者：", paste(paired_patients, collapse = ", "))

# 2. 按患者和组汇总 RNA 原始 counts
pb_sce <- subset(sce, cells = rownames(meta))
pb_id <- setNames(paste(meta$patients, meta$Group, sep = "-"), rownames(meta))
pb_sce$pb_id <- pb_id[colnames(pb_sce)]

# Seurat v5 中，如果 RNA counts 按样本拆成了多个层，先合并
if (inherits(pb_sce[["RNA"]], "Assay5")) {
  count_layers <- SeuratObject::Layers(pb_sce[["RNA"]], search = "^counts($|\\.)")
  if (length(count_layers) > 1L) {
    pb_sce <- SeuratObject::JoinLayers(
      pb_sce, assay = "RNA", layers = "counts", new = "counts"
    )
  }
}

aggregate_args <- list(
  object = pb_sce, assays = "RNA", group.by = "pb_id",
  return.seurat = FALSE, verbose = FALSE
)
# Seurat v4 需要显式指定 counts
if ("slot" %in% names(formals(Seurat::AggregateExpression))) {
  aggregate_args$slot <- "counts"
}
pb_counts <- as.matrix(do.call(Seurat::AggregateExpression, aggregate_args)$RNA)

# 3. 对齐样本信息，拟合配对模型
pb_meta <- unique(meta)
rownames(pb_meta) <- paste(pb_meta$patients, pb_meta$Group, sep = "-")
stopifnot(setequal(colnames(pb_counts), rownames(pb_meta)))
pb_meta <- pb_meta[colnames(pb_counts), , drop = FALSE]
pb_meta$patients <- factor(pb_meta$patients)

if (anyNA(pb_counts) || any(pb_counts < 0 | pb_counts != floor(pb_counts))) {
  stop("聚合矩阵含缺失值或非整数，请检查 RNA 原始 counts。")
}
if (any(colSums(pb_counts) == 0)) {
  stop("有 pseudobulk 样本的总 counts 为 0，请检查对应的患者和组。")
}
pb_counts <- pb_counts[rowSums(pb_counts) > 0, , drop = FALSE]

dds <- DESeq2::DESeqDataSetFromMatrix(
  countData = pb_counts,
  colData = pb_meta,
  design = ~ patients + Group
)

# 当每个基因都至少有一个零计数时，改用 poscounts 估计归一化因子
sf_type <- if (any(rowSums(pb_counts == 0) == 0)) "ratio" else "poscounts"
dds <- DESeq2::DESeq(dds, sfType = sf_type)

# 4. 导出 SUhighmc / SUlowmc 的结果
deg_pb <- as.data.frame(DESeq2::results(
  dds,
  contrast = c("Group", "SUhighmc", "SUlowmc"),
  alpha = 0.05
))
deg_pb <- deg_pb[order(deg_pb$padj), , drop = FALSE]
write.csv(deg_pb, "SUhighmc_vs_SUlowmc_pseudobulk_DESeq2.csv")

ann_path <- "wgEncodeGencodeAttrsV49.txt.gz"
# 第 2 列是基因名，第 3 列是基因类型
ann <- read.delim(
  ann_path,
  header = FALSE,
  quote = "",
  colClasses = c("NULL", "character", "character", rep("NULL", 12))
)
names(ann) <- c("gene_name", "gene_type")

coding_genes <- unique(ann$gene_name[ann$gene_type %in% "protein_coding"])
keep <- rownames(deg_pb) %in% coding_genes
if (!any(keep)) stop("没有匹配到蛋白编码基因，请检查 deg 的行名")

deg_coding <- deg_pb[keep, , drop = FALSE]
write.csv(deg_coding, "SUhighmc_deg_protein_coding.csv")

deg_sig <- subset(
  deg_coding,
  !is.na(log2FoldChange) & !is.na(padj) &
    abs(log2FoldChange) > 0.25 & padj < 0.05
)
write.csv(deg_sig, "SUhighmc_vs_SUlowmc_pseudobulk_protein_coding_sig.csv")


#双向差异基因火山图+GO富集分析图
# 第 1 步｜做差异分析并画双向火山图
# 沿用你的 FindMarkers()，用 RNA 表达矩阵比较现有的两组。`pct.1 - pct.2 = 0.10` 表示该基因在高分组的检出比例高 10 个百分点。图中按校正后 P < 0.05、`|log2FC| ≥ 0.5`、检出比例相差至少 10 个百分点且方向一致来着色。每个方向自动标注 5 个基因。 Seurat FindMarkers() 文档
library(Seurat)
library(dplyr)
library(ggplot2)

# 已经读入 sce 的话，直接从这里继续
# sce <- qs::qread("sce.epi.adjust.qs")
table(sce$Group)

# 用临时对象处理 Seurat v5 的 RNA 层，原 sce 的分组不变
sce_de <- sce
if (inherits(sce_de[["RNA"]], "Assay5")) {
  sce_de <- SeuratObject::JoinLayers(
    sce_de, assay = "RNA", layers = c("counts", "data")
  )
  
  # 如果只有 counts，先生成归一化表达层
  if (!"data" %in% SeuratObject::Layers(sce_de[["RNA"]])) {
    sce_de <- NormalizeData(sce_de, assay = "RNA", verbose = FALSE)
  }
}

# ident.1 是高分组，所以正 log2FC 表示 SUhighmc 表达更高
deg <- FindMarkers(
  object = sce_de,
  group.by = "Group",
  ident.1 = "SUhighmc",
  ident.2 = "SUlowmc",
  assay = "RNA",
  test.use = "wilcox",
  logfc.threshold = 0,
  min.pct = 0.01,
  only.pos = FALSE
)
write.csv(deg,"SUhighmc_deg.csv")

ann_path <- "wgEncodeGencodeAttrsV49.txt.gz"

if (!file.exists(ann_path)) {
  stop("当前工作目录找不到注释文件：", getwd(),
       "。请把 ann_path 改成上传文件的完整路径。")
}

# 第 2 列是基因名，第 3 列是基因类型
ann <- read.delim(
  ann_path,
  header = FALSE,
  quote = "",
  colClasses = c("NULL", "character", "character", rep("NULL", 12))
)
names(ann) <- c("gene_name", "gene_type")

coding_genes <- unique(ann$gene_name[ann$gene_type %in% "protein_coding"])
keep <- rownames(deg) %in% coding_genes
if (!any(keep)) stop("没有匹配到蛋白编码基因，请检查 deg 的行名")

deg_coding <- deg[keep, , drop = FALSE]
write.csv(deg_coding, "SUhighmc_deg_protein_coding.csv")



library(ggplot2)
library(dplyr)

# 红色对应高分组，蓝色对应低分组
point_cols <- c(SUhighmc = "#DC3828", SUlowmc = "#36A3C1")
bar_cols   <- c(SUhighmc = "#F08A70", SUlowmc = "#83C6DC")
# 火山图和 GO 富集共用这三个阈值
p_cut <- 0.05
fc_cut <- 0.5
pct_cut <- 0.10

de_plot <- deg %>%
  tibble::rownames_to_column("gene") %>%
  filter(is.finite(p_val_adj), is.finite(avg_log2FC)) %>%
  mutate(
    pct_diff = pct.1 - pct.2,
    Direction = case_when(
      p_val_adj < p_cut & avg_log2FC >=  fc_cut & pct_diff >=  pct_cut ~ "SUhighmc",
      p_val_adj < p_cut & avg_log2FC <= -fc_cut & pct_diff <= -pct_cut ~ "SUlowmc",
      TRUE ~ "Other"
    )
  ) %>%
  arrange(Direction != "Other")  # 先画灰点，再叠加彩色点

# 每个方向优先标注校正 P 值最小的 5 个基因
# 如果 P 值相同，则优先标注 |log2FC| 较大的基因
label_genes <- de_plot %>%
  filter(Direction != "Other") %>%
  group_by(Direction) %>%
  arrange(p_val_adj, desc(abs(avg_log2FC)), .by_group = TRUE) %>%
  slice_head(n = 5) %>%
  ungroup()
# 两张图共用同一套点大小比例尺
max_diff <- max(abs(de_plot$pct_diff), na.rm = TRUE)
size_step <- max(0.05, ceiling(max_diff / 0.20) * 0.05)
size_levels <- (0:4) * size_step

point_size_scale <- function() {
  scale_size_continuous(
    limits = c(0, max(size_levels)),
    range = c(0.7, 4.3),
    guide = "none"
  )
}

p_volcano <- ggplot(de_plot, aes(x = pct_diff, y = avg_log2FC)) +
  # 先画灰点，再叠加红蓝点
  geom_point(
    data = filter(de_plot, Direction == "Other"),
    aes(size = abs(pct_diff)),
    colour = "#A7A7A7", alpha = 0.8, stroke = 0
  ) +
  geom_point(
    data = filter(de_plot, Direction != "Other"),
    aes(size = abs(pct_diff), colour = Direction),
    stroke = 0
  ) +
  geom_vline(
    xintercept = c(-pct_cut, pct_cut),
    linetype = "dashed", linewidth = 0.55, colour = "grey20"
  ) +
  geom_hline(
    yintercept = c(-fc_cut, fc_cut),
    linetype = "dashed", linewidth = 0.55, colour = "grey20"
  ) +
  ggrepel::geom_text_repel(
    data = label_genes, aes(label = gene),
    fontface = "italic", size = 2.7, seed = 123,
    box.padding = 0.3, min.segment.length = 0,
    segment.size = 0.25, max.overlaps = Inf
  ) +
  annotate(
    "text", x = 0, y = Inf, label = "SUhighmc\nVS\nSUlowmc",
    vjust = 1.2, fontface = "bold", colour = "#273D69",
    size = 3.6, lineheight = 0.9
  ) +
  scale_colour_manual(values = point_cols, guide = "none") +
  point_size_scale() +
  scale_x_continuous(breaks = c(-pct_cut, 0, pct_cut)) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.18))) +
  labs(
    x = "Percentage difference",
    y = expression(Log[2]~"(fold change)")
  ) +
  theme_classic(base_size = 11) +
  theme(
    panel.border = element_rect(colour = "grey55", fill = NA, linewidth = 0.4),
    axis.line = element_blank()
  )

print(p_volcano)
ggsave("01_SUhighmc_vs_SUlowmc_volcano.pdf",
       p_volcano, width = 6.2, height = 4.8)
# 第 2 步｜分别做两组的 GO-BP 富集，画双向条形图
# 把第 1 步的红点和蓝点分别送入 enrichGO()，用参与差异分析且能匹配人类注释库的基因作为共同背景。这里按你之前的 基因 Symbol 格式直接指定 keyType = "SYMBOL"。每侧按 BH 校正后的 P 值取最多 5 条通路。条形的左右方向表示基因来自哪一组，长度表示 −log10(校正后 P 值)。 clusterProfiler enrichGO() 手册
org_db <- org.Hs.eg.db::org.Hs.eg.db

# 从本次差异分析的基因中，取能在注释库匹配的基因做背景
go_background <- intersect(
  de_plot$gene,
  AnnotationDbi::keys(org_db, keytype = "SYMBOL")
)

if (length(go_background) == 0L) {
  stop("没有匹配到人类基因 Symbol，请检查 head(de_plot$gene) 的 ID 格式")
}

# 对指定方向的差异基因做 GO Biological Process 富集
run_go <- function(group_name) {
  genes <- de_plot$gene[de_plot$Direction == group_name]
  genes <- intersect(genes, go_background)
  if (length(genes) == 0L) return(NULL)
  
  result <- clusterProfiler::enrichGO(
    gene = genes,
    universe = go_background,
    OrgDb = org_db,
    keyType = "SYMBOL",
    ont = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff = 1,
    qvalueCutoff = 1,
    minGSSize = 5,
    maxGSSize = 500
  )
  if (is.null(result)) return(NULL)
  
  # 用 BH 校正后的 P 值筛选，再取该方向最显著的 5 条
  as.data.frame(result) %>%
    filter(is.finite(p.adjust), p.adjust < 0.05) %>%
    arrange(p.adjust, ID) %>%
    slice_head(n = 10) %>%
    mutate(Direction = group_name)
}

go_plot <- bind_rows(run_go("SUhighmc"), run_go("SUlowmc"))
# write.csv(go_plot,"go_plot.csv")

go_plot<-read.csv("go_plot.csv")

# 两组各取最多 5 条 GO 通路，并给红蓝两组留出间隔
if (nrow(go_plot) > 0L) {
  go_draw <- go_plot %>%
    group_by(Direction) %>%
    arrange(p.adjust, ID, .by_group = TRUE) %>%
    slice_head(n = 5) %>%
    mutate(
      y = if_else(Direction == "SUhighmc", 10.5, 4.4) -
        (row_number() - 1) * 1.05,
      score = -log10(pmax(p.adjust, .Machine$double.xmin)),
      bar_end = if_else(Direction == "SUhighmc", score, -score),
      term = stringr::str_wrap(Description, width = 34)
    ) %>%
    ungroup()
} else {
  go_draw <- tibble::tibble(
    Direction = character(), y = numeric(),
    bar_end = numeric(), term = character()
  )
}

# 按实际富集结果设置横轴。红蓝条共用 go_left 作为左边界
go_max <- max(1, abs(go_draw$bar_end))
go_left <- -1.35 * go_max
go_right <- 1.85 * go_max
go_width <- go_right - go_left

# 右图上方左侧放颜色图例，右侧放点大小图例
colour_key <- data.frame(
  Direction = c("SUhighmc", "SUlowmc"),
  x = go_left + 0.04 * go_width,
  y = c(14.3, 13.1)
)

size_key <- data.frame(
  x = go_left + 0.67 * go_width,
  y = seq(14.8, 11.75, length.out = length(size_levels)),
  value = size_levels
)

p_go <- ggplot() +
  # 每根色条从共同左边界画到对应的 bar_end
  geom_rect(
    data = go_draw,
    aes(xmin = go_left, xmax = bar_end,
        ymin = y - 0.43, ymax = y + 0.43, fill = Direction)
  ) +
  geom_text(
    data = go_draw,
    aes(x = go_left + 0.02 * go_width, y = y, label = term),
    hjust = 0, size = 2.85, lineheight = 0.9, colour = "#202020"
  ) +
  # 手工绘制颜色图例
  geom_point(
    data = colour_key, aes(x = x, y = y, colour = Direction),
    size = 3.4
  ) +
  geom_text(
    data = colour_key,
    aes(x = x + 0.05 * go_width, y = y, label = Direction),
    hjust = 0, size = 2.9
  ) +
  # 手工绘制点大小图例，比例尺和左图一致
  annotate(
    "text", x = size_key$x[1], y = 16.4,
    label = "Percentage\ndifference", hjust = 0, vjust = 1, size = 3
  ) +
  geom_point(data = size_key, aes(x = x, y = y, size = value)) +
  geom_text(
    data = size_key,
    aes(x = x + 0.055 * go_width, y = y, label = sprintf("%.2f", value)),
    hjust = 0, size = 2.8
  ) +
  scale_fill_manual(values = bar_cols, guide = "none") +
  scale_colour_manual(values = point_cols, guide = "none") +
  point_size_scale() +
  scale_x_continuous(breaks = scales::breaks_extended(n = 5)) +
  coord_cartesian(
    xlim = c(go_left, go_right), ylim = c(-0.35, 16.7),
    expand = FALSE
  ) +
  labs(x = expression("Signed " * -log[10] * "(BH-adjusted P)"), y = NULL) +
  theme_classic(base_size = 11) +
  theme(
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.y = element_blank()
  )

if (nrow(go_draw) == 0L) {
  p_go <- p_go + annotate(
    "text", x = 0, y = 7, label = "No significant GO-BP terms", size = 3
  )
}

print(p_go)
ggsave("02_SUhighmc_vs_SUlowmc_GO_BP.pdf",
       p_go, width = 7.4, height = 5.6)
# 这里保留了核糖体和线粒体基因。你前面正在解读翻译和核糖体相关通路，预先排除这些基因会直接改变这部分的富集结果。
# 第 3 步｜拼成一张图
# 左边放差异基因，右边放 GO；给通路名称多留一点宽度
p_combined <- patchwork::wrap_plots(
  p_volcano, p_go,
  nrow = 1, widths = c(1.15, 1)
)

print(p_combined)
library(ggview)
p_combined+canvas(width = 10, height = 5.6)
ggsave(
  "SUhighmc_vs_SUlowmc_reference_style.pdf",
  p_combined, width = 10, height = 5.6, bg = "white"
)






rm(list = ls())
gc()

suppressPackageStartupMessages({
  library(copykat)
  library(Matrix)
  library(dplyr)
  library(ggplot2)
  library(gplots)
  library(RColorBrewer)
  library(parallelDist)
  library(aplot)
  library(qs)
  library(scales)
})

set.seed(123)

#### 1. Set parameters ####
input_qs <- "GSE149614.celltype_NT_scoring.qs"

epi_label <- "Epithelial"
reference_label <- "T/NK cell"
sample_name <- "HCC"
n_cores <- 32

setwd(work_dir)

#### 2. Load the data and prepare the CopyKAT input ####

sce <- qread(input_qs)
sce_Normal=sce[,sce$tissue %in% c("N")]
sce_Tumor=sce[,sce$tissue %in% c("T")]
required_meta <- c("celltype", "Scoring")
missing_meta <- setdiff(required_meta, colnames(sce@meta.data))
if (length(missing_meta) > 0) {
  stop("Seurat 对象缺少以下 meta.data 列：", paste(missing_meta, collapse = ", "))
}

Idents(sce) <- "celltype"
print(table(sce$celltype))

sce_epi <- subset(sce_Tumor, subset = celltype == epi_label)
sce_Tcell <- subset(sce_Normal, subset = celltype == reference_label)

if (ncol(sce_epi) == 0) {
  stop("没有找到上皮细胞：", epi_label)
}
if (ncol(sce_Tcell) == 0) {
  stop("没有找到参考细胞：", reference_label)
}

saveRDS(sce_epi, "sce_epi_NT.rds")

# Add prefixes to ensure unique barcodes across the two cell types.
sce_epi_Tcell <- merge(
  x = sce_epi,
  y = sce_Tcell,
  add.cell.ids = c("Epithelial", "T/NK cell"),
  merge.data = FALSE
)

# In Seurat v4, extract raw UMI counts from the RNA assay.
raw_counts <- GetAssayData(
  object = sce_epi_Tcell,
  assay = "RNA",
  slot = "counts"
)

ref <- WhichCells(
  object = sce_epi_Tcell,
  expression = celltype == reference_label
)

stopifnot(length(ref) > 0)
stopifnot(all(ref %in% colnames(raw_counts)))
stopifnot(!anyDuplicated(colnames(raw_counts)))
stopifnot(nrow(raw_counts) > 0, ncol(raw_counts) > 0)

cat("CopyKAT 输入矩阵：", nrow(raw_counts), "genes ×", ncol(raw_counts), "cells\n")
cat("参考 T cells：", length(ref), "\n")

#### 3. Run CopyKAT ####

copykat.test <- copykat(
  rawmat = raw_counts,
  id.type = "S",
  cell.line = "no",
  ngene.chr = 5,
  win.size = 25,
  KS.cut = 0.15,
  norm.cell.names = ref,
  sam.name = sample_name,
  distance = "euclidean",
  genome = "hg20",
  n.cores = n_cores
)

saveRDS(copykat.test, "copykat.test.rds")


#### 4. Organize the CopyKAT predictions ####
copykat.test<-readRDS("copykat.test.rds")
sce_epi<-readRDS("sce_epi_NT.rds")
sce <- qread(input_qs)

pred <- as.data.frame(
  copykat.test$prediction,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

if (!all(c("cell.names", "copykat.pred") %in% colnames(pred))) {
  stop("copykat.test$prediction 中缺少 cell.names 或 copykat.pred 列。")
}

# Keep the original CopyKAT classifications for the heatmap of aneuploid cells.
pred$copykat.pred.original <- pred$copykat.pred

# Remove the prefixes added by merge(add.cell.ids=...) to restore the original cell names in sce.
pred$original_cell <- sub(
  "^(Epithelial_|T/NK cell_)",
  "",
  pred$cell.names
)

if (anyDuplicated(pred$original_cell)) {
  stop("去除前缀后出现重复细胞名，无法安全匹配到原始 Seurat 对象。")
}

# As requested, include cells labeled not.defined in the diploid group.
pred$copykat.pred[pred$copykat.pred == "not.defined"] <- "diploid"

print(table(pred$copykat.pred, useNA = "ifany"))

#### 5. Color only epithelial cells on the full UMAP and show all other cells in gray ####

copykat_vec <- setNames(pred$copykat.pred, pred$original_cell)
epi_cells <- colnames(sce)[sce$celltype == epi_label]
epi_prediction <- copykat_vec[epi_cells]
matched_epi <- !is.na(epi_prediction)

cat("上皮细胞总数：", length(epi_cells), "\n")
cat("成功匹配 CopyKAT：", sum(matched_epi), "\n")
cat("未匹配 CopyKAT：", sum(!matched_epi), "\n")

copykat_plot <- setNames(rep("Other", ncol(sce)), colnames(sce))
copykat_plot[epi_cells[matched_epi]] <- unname(epi_prediction[matched_epi])

sce <- AddMetaData(
  object = sce,
  metadata = copykat_plot,
  col.name = "copykat_plot"
)

sce$copykat_plot <- factor(
  sce$copykat_plot,
  levels = c("Other", "diploid", "aneuploid")
)

print(table(sce$copykat_plot, useNA = "ifany"))

p_umap <- DimPlot(
  object = sce,
  reduction = "umap",
  group.by = "copykat_plot",
  order = c("Other", "diploid", "aneuploid"),
  cols = c(
    "Other" = "grey80",
    "diploid" = "#4575B4",
    "aneuploid" = "#D73027"
  ),
  pt.size = 0.5
) +
  ggtitle("CopyKAT classification of epithelial cells") +
  theme_classic()

print(p_umap)

ggsave(
  filename = "CopyKAT_celltype.pdf",
  plot = p_umap,
  width = 6.5,
  height = 6
)

# qsave(sce, "GSE149614_with_CopyKAT.qs")

#### 7. Compare Scoring values across CopyKAT classifications in epithelial cells ####
# Match cells by their original names. Do not assign predictions by row order in the prediction file.

epi_copykat <- copykat_vec[colnames(sce_epi)]

sce_epi <- AddMetaData(
  object = sce_epi,
  metadata = epi_copykat,
  col.name = "CopyKAT"
)

score_data <- sce_epi@meta.data %>%
  tibble::rownames_to_column("cell") %>%
  transmute(
    cell = cell,
    Scoring = suppressWarnings(as.numeric(as.character(Scoring))),
    CopyKAT = CopyKAT
  ) %>%
  filter(
    !is.na(Scoring),
    !is.na(CopyKAT),
    CopyKAT %in% c("diploid", "aneuploid")
  )

score_data$CopyKAT <- factor(
  score_data$CopyKAT,
  levels = c("diploid", "aneuploid")
)

print(table(score_data$CopyKAT, useNA = "ifany"))

if (nlevels(droplevels(score_data$CopyKAT)) != 2 ||
    any(table(score_data$CopyKAT) < 2)) {
  stop("CopyKAT 两组中至少有一组少于 2 个细胞，无法进行 t 检验。")
}

p_test <- t.test(Scoring ~ CopyKAT, data = score_data)
p_label <- if (is.na(p_test$p.value)) {
  "P = NA"
} else if (p_test$p.value < 0.001) {
  "P < 0.001"
} else {
  paste0("P = ", signif(p_test$p.value, 3))
}

copykat_colors <- c(
  "diploid" = "#4575B4",
  "aneuploid" = "#D73027"
)

p_top <- ggplot(
  score_data,
  aes(x = Scoring, color = CopyKAT, fill = CopyKAT)
) +
  geom_density(alpha = 0.3, linewidth = 0.8) +
  geom_rug(alpha = 0.3, sides = "b") +
  scale_color_manual(values = copykat_colors) +
  scale_fill_manual(values = copykat_colors) +
  labs(x = "PM score", y = NULL) +
  theme_classic() +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 12, color = "black"),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank()
  )

p_bottom <- ggplot(
  score_data,
  aes(x = CopyKAT, y = Scoring, fill = CopyKAT, color = CopyKAT)
) +
  geom_boxplot(width = 0.6, outlier.size = 0.5, linewidth = 0.6) +
  stat_summary(
    fun = median,
    geom = "crossbar",
    width = 0.4,
    color = "white",
    linewidth = 0.5
  ) +
  scale_fill_manual(values = copykat_colors) +
  scale_color_manual(values = copykat_colors) +
  annotate(
    geom = "text",
    x = 1.5,
    y = max(score_data$Scoring, na.rm = TRUE),
    label = p_label,
    size = 4,
    fontface = "bold"
  ) +
  labs(x = NULL, y = "SUscore") +
  coord_flip() +
  theme_classic() +
  theme(
    legend.position = "right",
    legend.title = element_blank(),
    axis.title.y = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    axis.text.x = element_text(size = 11, color = "black")
  )

p_score <- p_top %>%
  aplot::insert_bottom(p_bottom, height = 0.4)

print(p_score)

ggsave(
  filename = "Scoring_CopyKAT_boxdensity.pdf",
  plot = p_score,
  width = 6,
  height = 4
)
dev.off()
qsave(sce_epi, "sce_epi_NT_with_CopyKAT.qs")

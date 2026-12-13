
rm(list = ls())       # 清空变量
gc()  # 触发垃圾回收，释放内存

# 2.设置工作路径 ----
setwd("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/4.提取上皮细胞进行分组富集分析")
getwd()
options(stringsAsFactors = F)
{ library(Seurat)
  library(clusterProfiler)
  library(org.Hs.eg.db) # 人类基因注释数据库
  library(msigdbr)
  library(dplyr)
  library(qs)
  library(ggplot2)
  library(patchwork)
  library(GseaVis)
  mycolors <-c('#E64A35','#4DBBD4' ,'#01A187'  ,'#6BD66B','#3C5588'  ,'#F29F80'  ,
               '#8491B6','#91D0C1','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
               '#739B57','#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
  )
}

#单细胞绘制双向火山图教程：
#https://mp.weixin.qq.com/s/fheHvCTcadYgXrIBb1-Fow

# 读取前期处理好的只包含上皮细胞的 Seurat 对象，并基于 MCD_group（MCDhighepi vs MCDlowepi）进行差异基因分析。
sce.epi=qread("sce_epi_NT_with_CopyKAT.qs")
table(sce.epi$CopyKAT)
sce.epi=sce.epi[,sce.epi$tissue %in% c("T")]
sce.epi=sce.epi[,sce.epi$CopyKAT %in% c("aneuploid")]
table(sce.epi$patients)

# 计算 Scoring 的中位数
median_value <- median(sce.epi$Scoring, na.rm = TRUE)
median_value
# 根据中位数将样本分组
sce.epi$Group <- ifelse(sce.epi$Scoring > median_value, "SUhighmc", "SUlowmc")
table(sce.epi$Group)
qsave(sce.epi, file = "sce_epi_T_aneuploid.qs")

###########################################针对细胞周期和增殖进行矫正#####################################


# 第 1 步  读取 Seurat 对象，筛选 HCC 恶性细胞
# 用法  在 RStudio 打开本文件，从上到下逐段运行。第 1–5 步保持同一个 R 会话。
# 先用 getwd() 确认当前目录是你原来的 GSE149614 分析目录。
# 文件名和列名来自你原来的脚本。运行时先保留原对象，以下使用新对象 sc。
library(Seurat)
library(Matrix)
# 【1.1】如果你已运行原脚本并拥有 sce.epi，可以直接使用。
# 如果当前是一个新会话，下面会读取原来的 qs 文件。
if (!exists("sce.epi")) sce.epi <- qs::qread("sce_epi_NT_with_CopyKAT.qs")
meta0 <- sce.epi[[]]
stopifnot(all(c("tissue", "CopyKAT", "patients", "Scoring") %in% names(meta0)))
stopifnot(is.numeric(meta0$Scoring))
print(table(meta0$tissue, meta0$CopyKAT, useNA = "ifany"))

# 【1.2】保留肿瘤组织中 CopyKAT 判定为 aneuploid 的细胞。
# 患者编号和原评分必须可用，否则无法做原始分组与患者层面的统计。
tumour <- which(meta0$tissue == "T" & meta0$CopyKAT == "aneuploid")
keep <- tumour[is.finite(meta0$Scoring[tumour]) &
                 !is.na(meta0$patients[tumour]) & nzchar(trimws(as.character(meta0$patients[tumour])))]
stopifnot(length(keep) > 0L)
sc <- sce.epi[, rownames(meta0)[keep]]
cat("符合组织和倍性条件的细胞", length(tumour), "\n")
cat("纳入分析的细胞", length(keep), "\n")

# 【1.3】提取同一批细胞的原始 UMI counts 和 RNA 归一化表达。
# counts 供 pseudobulk 聚合。归一化表达用于计算基因集评分。
# Seurat 5 的 RNA assay 可能按样本拆为多个层，先合并再取矩阵。
stopifnot("RNA" %in% names(sc@assays))
if (inherits(sc[["RNA"]], "Assay5")) sc <- SeuratObject::JoinLayers(sc, assay = "RNA")
rna_layer <- function(object, layer) {
  if (utils::packageVersion("SeuratObject") >= "5.0.0") {
    return(SeuratObject::LayerData(object, assay = "RNA", layer = layer))
  }
  SeuratObject::GetAssayData(object, assay = "RNA", slot = layer)
}
counts <- rna_layer(sc, "counts")
stopifnot(nrow(counts) > 0L, ncol(counts) > 0L, !anyDuplicated(rownames(counts)))
log_rna <- suppressWarnings(rna_layer(sc, "data"))
if (!identical(dim(log_rna), dim(counts)) ||
    !all(rownames(counts) %in% rownames(log_rna)) ||
    !all(colnames(counts) %in% colnames(log_rna))) {
  sc <- NormalizeData(sc, assay = "RNA", normalization.method = "LogNormalize",
                      scale.factor = 1e4, verbose = FALSE)
  log_rna <- rna_layer(sc, "data")
}
counts <- counts[, colnames(sc), drop = FALSE]
log_rna <- log_rna[rownames(counts), colnames(sc), drop = FALSE]
stopifnot(identical(dimnames(counts), dimnames(log_rna)))

# 【1.4】用原始 RNA counts 计算文库大小与检出基因数，避免引用其他 assay 的质控值。
# log1p 表示 log(1 + x)，可减轻极大 UMI 数对线性回归的影响。
m <- sc[[]][colnames(counts), , drop = FALSE]
cells <- data.frame(barcode = colnames(counts), patient = trimws(as.character(m$patients)),
                    SU_original = m$Scoring, nCount_RNA = Matrix::colSums(counts),
                    nFeature_RNA = Matrix::colSums(counts > 0), row.names = NULL)
cells$log_UMI <- log1p(cells$nCount_RNA)
cells$log_features <- log1p(cells$nFeature_RNA)
split_SU <- function(score) ifelse(score > median(score), "SUhighmc", "SUlowmc")
cells$group_original <- split_SU(cells$SU_original)
out_sc <- "review_single_cell_figures"
dir.create(out_sc, showWarnings = FALSE)

# 【先看】每位患者及每组有多少细胞，基因行名是否是 HGNC 符号，如 ALB、MKI67。
# 如果行名是 ENSG 开头，先完成基因 ID 映射与重复基因处理，再进入第 2 步。
print(head(rownames(log_rna)))
su_colors <- c(SUlowmc = "#287E9C", SUhighmc = "#C34B45")

# 【1.5 出图】每位患者一行，蓝色为低分、红色为高分。横轴用细胞数，便于识别单一患者占比过大。
# 这个小函数在第 3 步也会使用。threshold 用于画最低细胞数线，paired 用于标出可配对的患者。
plot_patient_groups <- function(n, filename, title, subtitle, threshold = NULL, paired = NULL) {
  n <- n[order(rowSums(n), decreasing = FALSE), names(su_colors), drop = FALSE]
  ids <- rownames(n)
  if (!is.null(paired)) ids <- paste0(ids, ifelse(ids %in% paired, " *", ""))
  grDevices::pdf(filename, width = 8, height = max(4.4, 2.5 + 0.32 * nrow(n)))
  on.exit(grDevices::dev.off(), add = TRUE)
  par(mar = c(4.5, 8, 5, 1.5), las = 1)
  x_max <- 1.12 * max(n, threshold, 1)
  barplot(t(n), horiz = TRUE, beside = TRUE, col = unname(su_colors), border = NA,
          names.arg = ids, xlab = "Malignant cells", xlim = c(0, x_max))
  title(main = title, line = 3)
  mtext(subtitle, side = 3, line = 1.6, cex = 0.77)
  # 将高低组的颜色说明放在图的上方，避免覆盖任何患者的条形。
  mtext(names(su_colors), side = 3, line = 0.26, at = x_max * c(0.41, 0.59),
        col = unname(su_colors), font = 2, cex = 0.78)
  if (!is.null(threshold)) abline(v = threshold, lty = 2, col = "#4B5563")
}
original_counts <- table(cells$patient, factor(cells$group_original, levels = names(su_colors)))
fig01 <- file.path(out_sc, "01_malignant_cells_by_patient.pdf")
plot_patient_groups(original_counts, fig01, "Malignant cells by patient",
                    sprintf("Original SUscore split | %d patients and %s cells", nrow(original_counts), format(sum(original_counts), big.mark = ",")))
message("已出图  ", fig01)
fig01


# 第 2 步  校正细胞周期和测序深度，并计算用于对照的生物学评分
# 先完成第 1 步。在当前目录准备 SU_original_gene_symbols.txt，每行一个原始 SU 基因符号。
# 这个文件应来自论文实际使用的 SU 基因集。不要用高低组差异基因代替。

# 【2.1】读取基因集，核对有多少 SU 基因确实在本批恶性细胞中检出。
su_input <- unique(scan("SRGs.txt", what = character(), quiet = TRUE))
detected_fraction <- Matrix::rowMeans(counts > 0)
detected_genes <- rownames(counts)[detected_fraction > 0]
su_genes <- intersect(su_input, detected_genes)
cat("原始 SU 基因数", length(su_input), "，检出基因数", length(su_genes), "\n")
stopifnot(length(su_genes) >= 3L)

# 【2.2】准备 S 和 G2/M 连续评分，以及 G1/S/G2M 分期。
# 原对象若已有完整评分，优先沿用，以便对照论文的图。
# 需要重算时用 Seurat 的人类周期基因，并排除 SU 基因，避免直接重叠。
m <- sc[[]][cells$barcode, , drop = FALSE]
cycle_cols <- c("S.Score", "G2M.Score", "Phase")
cycle_available <- all(cycle_cols %in% names(m)) && is.numeric(m$S.Score) &&
  is.numeric(m$G2M.Score) && all(is.finite(m$S.Score)) &&
  all(is.finite(m$G2M.Score)) && all(m$Phase %in% c("G1", "S", "G2M"))
if (!cycle_available) {
  cycle <- Seurat::cc.genes.updated.2019
  s_genes <- intersect(setdiff(cycle$s.genes, su_input), detected_genes)
  g2m_genes <- intersect(setdiff(cycle$g2m.genes, su_input), detected_genes)
  stopifnot(min(length(s_genes), length(g2m_genes)) >= 10L)
  sc <- CellCycleScoring(sc, s.features = s_genes, g2m.features = g2m_genes, assay = "RNA",
                         ctrl = min(30L, length(s_genes), length(g2m_genes), max(1L, floor(nrow(log_rna) / 48L))), set.ident = FALSE)
  m <- sc[[]][cells$barcode, , drop = FALSE]
}
cells$S_score <- m$S.Score
cells$G2M_score <- m$G2M.Score
cells$Phase <- as.character(m$Phase)

# 【2.3】把原始 Scoring 和 SU 基因平均 log 表达分别对四个变量回归。
# QR 分解把线性模型的设计矩阵保存下来，后续也用它校正每个随机基因集。
# qr.resid 返回回归残差，即该评分中未被这四个变量线性解释的部分。
nuisance <- c("S_score", "G2M_score", "log_features", "log_UMI")
qc_design <- model.matrix(~ S_score + G2M_score + log_features + log_UMI, data = cells)
qc_qr <- qr(qc_design)
cat("校正矩阵秩", qc_qr$rank, "/", ncol(qc_design), "\n")
cells$SU_original_residual <- qr.resid(qc_qr, cells$SU_original)
cells$SU_mean_raw <- Matrix::colMeans(log_rna[su_genes, , drop = FALSE])
cells$SU_mean_residual <- qr.resid(qc_qr, cells$SU_mean_raw)
# 对固定的等权线性评分，先逐基因回归再求均值，与对均值评分回归得到的结果相同。
# 如果论文原评分是 UCell 或 AUCell，SU_mean_residual 应报告为独立敏感性评分。
cells$group_mean_adjusted <- split_SU(cells$SU_mean_residual)
cells$group_original_residual <- split_SU(cells$SU_original_residual)

# 【2.3 补图】用同一批细胞比较原分组和按原 Scoring 残差重新划分的高低组。
# Phase 沿用第 2.2 步的分期，只更换分组。比例的分母是对应组中分期有效的细胞数。
local({
  phases <- c("G1", "S", "G2M")
  groups <- c("SUlowmc", "SUhighmc")
  palette_phase <- c(G1 = "#AAB9C9", S = "#3A8F7A", G2M = "#C5893F")
  groupings <- list(
    "Before adjustment" = cells$group_original,
    "After adjustment" = cells$group_original_residual
  )
  valid <- cells$Phase %in% phases &
    cells$group_original %in% groups & cells$group_original_residual %in% groups
  if (!any(valid)) stop("没有可用于校正前后比较的有效分期细胞。")
  phase <- factor(cells$Phase[valid], levels = phases)
  counts <- lapply(groupings, function(group) {
    table(Phase = phase, Group = factor(group[valid], levels = groups))
  })
  if (any(vapply(counts, function(n) any(colSums(n) == 0L), logical(1)))) {
    stop("校正前后至少有一个高低组没有有效分期细胞，无法计算该组细胞周期比例。")
  }

  plot_data <- do.call(rbind, lapply(names(counts), function(label) {
    n <- counts[[label]]
    result <- as.data.frame(n, responseName = "Count")
    result$Panel <- label
    result$Fraction <- as.vector(prop.table(n, margin = 2L))
    result
  }))
  plot_data$Panel <- factor(plot_data$Panel, levels = names(groupings))
  plot_data$Percent <- ifelse(plot_data$Fraction >= 0.055, sprintf("%.1f%%", 100 * plot_data$Fraction), "")
  group_size <- stats::aggregate(Count ~ Panel + Group, plot_data, sum)
  group_size$Label <- paste0("n = ", format(group_size$Count, big.mark = ",", trim = TRUE))

  plot <- ggplot2::ggplot(plot_data, ggplot2::aes(Group, Fraction, fill = Phase)) +
    ggplot2::geom_col(width = 0.62, color = "white", linewidth = 0.3,
                     position = ggplot2::position_stack(reverse = TRUE)) +
    ggplot2::geom_text(ggplot2::aes(label = Percent),
                       position = ggplot2::position_stack(vjust = 0.5, reverse = TRUE),
                       color = "#18232C", size = 3.4) +
    ggplot2::geom_text(data = group_size, mapping = ggplot2::aes(Group, 1.035, label = Label),
                       inherit.aes = FALSE, color = "#374151", size = 3.35) +
    ggplot2::facet_wrap(ggplot2::vars(Panel), nrow = 1) +
    ggplot2::scale_fill_manual(values = palette_phase, limits = phases, drop = FALSE) +
    ggplot2::scale_x_discrete(limits = groups, drop = FALSE) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, 0.25),
                                labels = function(x) paste0(100 * x, "%"),
                                expand = ggplot2::expansion(mult = 0)) +
    ggplot2::coord_cartesian(ylim = c(0, 1.085)) +
    ggplot2::labs(
      title = "Cell-cycle composition before and after SUscore adjustment",
      subtitle = "Malignant epithelial cells grouped by the original score or its adjusted residual",
      x = NULL, y = "Proportion within SUscore group", fill = NULL,
      caption = "The same cells and phase labels are used in both panels."
    ) +
    ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(), panel.grid.minor = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(face = "bold", margin = ggplot2::margin(b = 5)),
      plot.title = ggplot2::element_text(face = "bold", size = 13.5),
      plot.subtitle = ggplot2::element_text(color = "#374151", size = 10),
      plot.caption = ggplot2::element_text(color = "#4B5563", hjust = 0),
      axis.text.x = ggplot2::element_text(face = "bold"),
      legend.position = "bottom"
    )
  fig_cycle_comparison <- file.path(out_sc, "02b_cell_cycle_proportions_before_after.pdf")
  ggplot2::ggsave(fig_cycle_comparison, plot, width = 8.2, height = 4.9, device = grDevices::pdf)
  message("已出图  ", fig_cycle_comparison)
})

# 【2.4】读入你现有的两个 GMT 文件，计算与 SU 基因不重叠的对照评分。
# CancerSEA Proliferation 用于评估增殖，E2F 和 G2M 分开保留。
# 胆汁酸和外源物代谢的并集是肝细胞功能代理。若已取得独立功能签名，可直接替换 hep_genes。
read_gmt_sets <- function(path) {
  rows <- strsplit(readLines(path, warn = FALSE), "\t", fixed = TRUE)
  rows <- Filter(function(x) length(x) >= 3L, rows)
  terms <- vapply(rows, `[`, character(1), 1L)
  stopifnot(length(rows) > 0L, !anyDuplicated(terms))
  setNames(lapply(rows, function(x) unique(x[-c(1L, 2L)])), terms)
}
hallmark <- read_gmt_sets("GeneSet/h.all.v2026.1.Hs.symbols.gmt")
cancersea <- read_gmt_sets("GeneSet/25geneset.gmt")
hep_genes <- union(hallmark[["HALLMARK_BILE_ACID_METABOLISM"]],
                   hallmark[["HALLMARK_XENOBIOTIC_METABOLISM"]])
reference_sets <- list(proliferation = cancersea[["Proliferation"]],
                       e2f = hallmark[["HALLMARK_E2F_TARGETS"]], hallmark_g2m = hallmark[["HALLMARK_G2M_CHECKPOINT"]],
                       hepatocyte_function = hep_genes)
used_sets <- lapply(reference_sets, function(g) intersect(setdiff(g, su_input), detected_genes))
print(lengths(used_sets))
stopifnot(all(lengths(used_sets) >= 5L))
for (nm in names(used_sets)) {
  cells[[nm]] <- Matrix::colMeans(log_rna[used_sets[[nm]], , drop = FALSE])
}

# 【2.5 出图】第一页比较原分组的周期比例与原评分、重算评分的分布。
# 第二页是校正前后与周期、深度及对照基因集的相关性热图。这里仅做细胞层面的描述。
# 若两条横排（校正前后）颜色差别大，回到第 4 步看以患者为单位的估计和置信区间。
phase_fraction <- prop.table(table(factor(cells$Phase, levels = c("G1", "S", "G2M")),
                                   factor(cells$group_original, levels = names(su_colors))), margin = 2)
phase_colors <- c(G1 = "#AAB9C9", S = "#3A8F7A", G2M = "#C5893F")
phase_fraction[!is.finite(phase_fraction)] <- 0
score_columns <- c("SU_original", "SU_original_residual", "SU_mean_raw", "SU_mean_residual",
                   "proliferation", "e2f", "hallmark_g2m", "hepatocyte_function", nuisance)
descriptive_rho <- suppressWarnings(cor(cells[, score_columns], method = "spearman"))
fig02 <- file.path(out_sc, "02_cell_cycle_and_score_adjustment.pdf")
grDevices::pdf(fig02, width = 10, height = 6)
par(mfrow = c(1, 2), mar = c(5, 4.7, 4.8, 1))
barplot(phase_fraction, col = phase_colors, border = NA, ylim = c(0, 1.2), axes = FALSE,
        ylab = "Fraction of cells", main = "Cell cycle by original SU group")
axis(2, at = seq(0, 1, 0.25), labels = paste0(seq(0, 100, 25), "%"), las = 1)
legend("top", names(phase_colors), fill = phase_colors, border = NA, bty = "n", horiz = TRUE, cex = 0.85)
plot(cells$SU_original, cells$SU_mean_raw, pch = 16, cex = 0.45, col = adjustcolor("#287E9C", 0.25),
     xlab = "Original Scoring", ylab = "Recomputed mean log expression", main = "Agreement with original score")
agreement <- descriptive_rho["SU_original", "SU_mean_raw"]
mtext(sprintf("Spearman rho = %.2f | %d of %d SU genes detected", agreement, length(su_genes), length(su_input)),
      side = 3, line = 0.3, cex = 0.75)

# 热图每个方格写相关系数。蓝色是负相关，红色是正相关，白色表示接近零。
par(mfrow = c(1, 1), mar = c(8, 12, 5, 2))
target_names <- c("proliferation", "e2f", "hallmark_g2m", "hepatocyte_function", nuisance)
heat <- descriptive_rho[score_columns[1:4], target_names, drop = FALSE]
heat_y <- seq_len(nrow(heat))
heat_x <- seq_len(ncol(heat))
gradient <- colorRampPalette(c("#287E9C", "#F8FAFC", "#C34B45"))(101L)
plot(NA, xlim = c(0.5, max(heat_x) + 0.5), ylim = c(max(heat_y) + 0.5, 0.5), xlab = "", ylab = "",
     axes = FALSE, main = "Score correlations before and after adjustment")
mtext("Cell-level Spearman correlations (descriptive)", side = 3, line = 0.25, cex = 0.8)
axis(1, at = heat_x, labels = c("Proliferation", "E2F", "G2M hallmark", "Hepatic function", "S score", "G2M score", "log genes", "log UMI"), las = 2, tick = FALSE)
axis(2, at = heat_y, labels = c("Original score", "Adjusted original", "Mean SU score", "Adjusted mean SU"), las = 1, tick = FALSE)
for (i in heat_y) for (j in heat_x) {
  r <- heat[i, j]
  fill <- if (is.finite(r)) gradient[1L + round(50 * (r + 1))] else "#E5E7EB"
  rect(j - 0.5, i - 0.5, j + 0.5, i + 0.5, col = fill, border = "white")
  text(j, i, if (is.finite(r)) sprintf("%.2f", r) else "NA", col = if (is.finite(r) && abs(r) > 0.75) "white" else "#111827")
}
invisible(grDevices::dev.off())
message("已出图  ", fig02)


# 第 3 步  患者计数与配对 pseudobulk
# 先完成第 1、2 步。每位患者的高分细胞和低分细胞分别加总，得到一对样本。
# 真正的重复单位是患者。一位患者有 1,000 个细胞，仍然只贡献一对样本。

# 【3.1】预先设定每位患者每组最低细胞数。这里先用 20，报告实际可配对人数。
# 分别审查论文原分组、校正后由 SU 基因重算的分组，以及原 Scoring 残差分组。
min_cells_each <- 20L
groupings <- list(original = cells$group_original, mean_adjusted = cells$group_mean_adjusted,
                  original_residual = cells$group_original_residual)
group_levels <- c("SUlowmc", "SUhighmc")

# 【3.2】循环中的每一段对应一套分组，你可以先把下一行改为 for (scheme in "original")。
for (scheme in names(groupings)) {
  group <- factor(groupings[[scheme]], levels = group_levels)
  n_by_patient <- table(cells$patient, group)
  patients_paired <- rownames(n_by_patient)[rowSums(n_by_patient >= min_cells_each) == 2L]
  # 先输出患者图，所以即便某套分组的有效配对太少，也能直观看出原因。
  paired_fig <- file.path(out_sc, paste0("03_", scheme, "_patient_pairs.pdf"))
  plot_patient_groups(n_by_patient, paired_fig, paste("Pseudobulk patient support -", scheme),
                      sprintf("%d low | %d high | %d paired (*) | at least %d cells per group",
                              sum(n_by_patient[, 1L] > 0), sum(n_by_patient[, 2L] > 0), length(patients_paired), min_cells_each),
                      threshold = min_cells_each, paired = patients_paired)
  message("已出图  ", paired_fig)
  if (length(patients_paired) < 4L) {
    message(scheme, " 的有效配对不足 4 对，本次输出患者配对图")
    next
  }
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    message("已生成患者配对图。运行 edgeR 差异分析需先安装 Bioconductor 的 edgeR")
    next
  }
  
  # 【3.3】构造细胞到“患者 × 高低组”的映射，再将原始 counts 按列相加。
  pb <- data.frame(patient = factor(rep(patients_paired, each = 2L)),
                   group = factor(rep(group_levels, times = length(patients_paired)), levels = group_levels))
  keep_cells <- which(cells$patient %in% patients_paired)
  col_j <- 2L * (match(cells$patient[keep_cells], patients_paired) - 1L) + as.integer(group[keep_cells])
  membership <- Matrix::sparseMatrix(i = seq_along(keep_cells), j = col_j, x = 1,
                                     dims = c(length(keep_cells), nrow(pb)))
  pb_counts <- as.matrix(counts[, keep_cells, drop = FALSE] %*% membership)
  colnames(pb_counts) <- paste0("PB", seq_len(nrow(pb)))
  pb$n_cells <- as.numeric(Matrix::colSums(membership))
  # 每个样本也保存周期和测序深度的细胞均值，供附加校正模型使用。
  for (v in nuisance) {
    pb[[v]] <- as.numeric(Matrix::crossprod(membership, cells[[v]][keep_cells])) / pb$n_cells
  }
  
  # 【3.4】基础模型由患者固定效应控制配对，补充模型再纳入周期和深度。
  # 如果患者数太少或协变量高度共线，控制台显示原因并跳过相应模型。
  y <- edgeR::DGEList(pb_counts)
  genes_keep <- edgeR::filterByExpr(y, group = pb$group)
  if (sum(genes_keep) < 2L) {
    message(scheme, " 的可表达基因过少，跳过模型")
    next
  }
  y <- edgeR::calcNormFactors(y[genes_keep, , keep.lib.sizes = FALSE])
  designs <- list(paired = model.matrix(~ patient + group, data = pb),
                  paired_cycle_depth = model.matrix(~ patient + group + S_score + G2M_score + log_features + log_UMI, data = pb))
  for (fit_name in names(designs)) {
    design <- designs[[fit_name]]
    residual_df <- nrow(design) - ncol(design)
    usable <- qr(design)$rank == ncol(design) && residual_df >= 3L
    file_stem <- paste("03", scheme, fit_name, sep = "_")
    if (!usable) {
      message(fit_name, " 的设计矩阵不满秩或残差自由度不足")
      next
    }
    y_disp <- edgeR::estimateDisp(y, design)
    ql <- edgeR::glmQLFit(y_disp, design)
    test <- edgeR::glmQLFTest(ql, coef = "groupSUhighmc")
    de <- edgeR::topTags(test, n = Inf)$table
    de$gene <- rownames(de)
    # 【3.5 出图】火山图。横轴是高分组相对低分组的 log2FC，虚线标出 FDR = 0.05。
    # 颜色区分显著上调、显著下调和未通过 FDR 阈值的基因。
    volcano_fig <- file.path(out_sc, paste0(file_stem, "_volcano.pdf"))
    valid <- is.finite(de$logFC) & is.finite(de$FDR)
    significant <- valid & de$FDR <= 0.05
    point_colors <- rep("#A5AFBD", nrow(de))
    point_colors[significant & de$logFC < 0] <- su_colors["SUlowmc"]
    point_colors[significant & de$logFC > 0] <- su_colors["SUhighmc"]
    significance <- -log10(pmax(de$FDR[valid], .Machine$double.xmin))
    grDevices::pdf(volcano_fig, width = 8, height = 5.5)
    par(mar = c(4.5, 4.8, 5, 1.3))
    if (any(valid)) {
      plot(de$logFC[valid], significance, pch = 16, cex = 0.62, col = point_colors[valid],
           xlab = "log2 fold change (high vs low)", ylab = "-log10(FDR)",
           ylim = c(0, max(significance, -log10(0.05)) * 1.06), main = "Paired pseudobulk differential expression")
      abline(h = -log10(0.05), v = 0, col = "#738095", lty = 2)
      legend("topright", c("Higher in low", "Higher in high", "FDR > 0.05"), pch = 16,
             col = c(su_colors, "#A5AFBD"), bty = "n", cex = 0.83)
    } else {
      plot.new()
      title("Paired pseudobulk differential expression")
      text(0.5, 0.5, "No estimable gene-level effects")
    }
    mtext(sprintf("%s | %s | %d paired patients", scheme, fit_name, length(patients_paired)), side = 3, line = 0.25, cex = 0.8)
    invisible(grDevices::dev.off())
    message("已出图  ", volcano_fig)
    
    # 【可选】检查 MYC、E2F、G2/M 等通路。排序时剔除定义 SU 分组的基因。
    # 这样可以减少用同一批基因分组并再次证明该批基因富集所造成的循环验证。
    ranks <- setNames(sign(de$logFC) * sqrt(de$F), de$gene)
    ranks <- sort(ranks[!names(ranks) %in% su_input & is.finite(ranks)], decreasing = TRUE)
    if (requireNamespace("fgsea", quietly = TRUE) && length(ranks) >= 15L) {
      set.seed(24601L)
      pathways <- as.data.frame(fgsea::fgseaMultilevel(hallmark, ranks, minSize = 15L, nproc = 1L))
      # 【3.6 可选出图】有 fgsea 时画前 10 个 Hallmark 通路，标签旁列出 FDR。
      # NES 的正负方向与火山图一致，浅色表示该通路 FDR > 0.05。
      if (nrow(pathways)) {
        top <- head(pathways[order(pathways$padj, -abs(pathways$NES)), , drop = FALSE], 10L)
        top <- top[is.finite(top$NES) & is.finite(top$padj), , drop = FALSE]
        if (nrow(top)) {
          top <- top[order(top$NES), , drop = FALSE]
          pathway_names <- gsub("_", " ", sub("^HALLMARK_", "", top$pathway))
          pathway_labels <- sprintf("%s  (q=%s)", pathway_names, formatC(top$padj, format = "g", digits = 2L))
          colors <- ifelse(top$NES < 0, su_colors["SUlowmc"], su_colors["SUhighmc"])
          colors[top$padj > 0.05] <- adjustcolor(colors[top$padj > 0.05], 0.40)
          pathway_fig <- file.path(out_sc, paste0(file_stem, "_Hallmark_NES.pdf"))
          grDevices::pdf(pathway_fig, width = 11.5, height = max(4, 2.8 + 0.36 * nrow(top)))
          par(mar = c(4.5, 19, 5, 1.4), las = 1)
          barplot(top$NES, names.arg = pathway_labels, horiz = TRUE, col = colors, border = NA,
                  xlim = range(c(0, top$NES)) * 1.12, xlab = "Normalized enrichment score (NES)", cex.names = 0.73)
          abline(v = 0, col = "#738095")
          title("Hallmark enrichment from paired pseudobulk", line = 3)
          mtext(sprintf("%s | %s | score-defining genes excluded", scheme, fit_name), side = 3, line = 1, cex = 0.78)
          invisible(grDevices::dev.off())
          message("已出图  ", pathway_fig)
        }
      }
    }
  }
}

# 【先看】03_original_patient_pairs.pdf。星号表示进入配对模型的患者。
# 再看原分组与校正分组的火山图和 Hallmark NES 图，横轴为正对应高分组。


# 第 4 步  用患者作统计单位，检验增殖、肝细胞功能和 CytoTRACE 关联
# 依赖第 1、2 步。第 3 步的结果不参与本步骤计算。
# 【4.1】将 cyto_col 改成对象里 Fig. 相关分析实际使用的列名。
# 用 grep("cyto", names(sc[[]]), value = TRUE, ignore.case = TRUE) 查找列名。
# 如果值在外部表中，先按下面注释用完整细胞条形码匹配，避免按行号拼接。
# cyto_table <- read.csv("CytoTRACE_per_cell.csv")
# stopifnot(!anyDuplicated(cyto_table$barcode))
# sc$CytoTRACE <- cyto_table$score[match(colnames(sc), cyto_table$barcode)]
cyto_col <- "CytoTRACE"
# 若已独立注释了恶性细胞亚状态，可以填它的列名。不能用 SU 高低分组充当该变量。
state_col <- ""
m <- sc[[]][cells$barcode, , drop = FALSE]
cells$cyto <- NA_real_
if (cyto_col %in% names(m)) {
  stopifnot(is.numeric(m[[cyto_col]]))
  cells$cyto <- m[[cyto_col]]
}
if (!any(is.finite(cells$cyto))) message("没找到可用 CytoTRACE，本步骤先输出增殖和肝细胞功能结果")
cat("成功关联 CytoTRACE 的细胞", sum(is.finite(cells$cyto)), "\n")
adjust_cycle_depth <- nuisance
if (nzchar(state_col)) {
  stopifnot(state_col %in% names(m), !tolower(state_col) %in% c("group", "phase", "scoring"))
  cells$independent_state <- as.character(m[[state_col]])
  adjust_cycle_depth <- c(nuisance, "independent_state")
}
adjust_full <- c(adjust_cycle_depth, "proliferation", "hepatocyte_function")
min_cells_patient <- 30L

# 【4.2】每位患者分别对 SU 评分和目标变量做同样的校正，然后计算两个残差的相关性。
# 固定其中一个变量不变或细胞不足时，该患者在这项分析中没有可估计的相关系数。
# 小函数也用于第 5 步，因此随机基因集和真实 SU 集使用完全相同的判断规则。
patient_partial <- function(x, y, d, covariates, min_cells = min_cells_patient) {
  x <- as.matrix(x)
  ok <- is.finite(y) & apply(is.finite(x), 1L, all)
  if (length(covariates)) ok <- ok & complete.cases(d[, covariates, drop = FALSE])
  patients <- unique(d$patient)
  value <- matrix(NA_real_, nrow = length(patients), ncol = ncol(x),
                  dimnames = list(patients, colnames(x)))
  n_cells <- setNames(integer(length(patients)), patients)
  for (id in patients) {
    i <- which(ok & d$patient == id)
    n_cells[id] <- length(i)
    if (length(i) < min_cells) next
    local <- d[i, covariates, drop = FALSE]
    varying <- vapply(local, function(v) length(unique(v)) > 1L, logical(1L))
    local <- local[, varying, drop = FALSE]
    local <- droplevels(local)
    design <- if (ncol(local)) model.matrix(~ ., data = local) else matrix(1, length(i), 1L)
    q <- qr(design)
    if (length(i) - q$rank < 4L) next
    ex <- qr.resid(q, x[i, , drop = FALSE])
    ey <- qr.resid(q, y[i])
    scale <- sqrt(colSums(ex^2) * sum(ey^2))
    good <- is.finite(scale) & scale > 1e-10
    if (!any(good)) next
    value[id, good] <- pmin(1, pmax(-1, as.numeric(crossprod(ey, ex[, good, drop = FALSE])) / scale[good]))
  }
  attr(value, "n_cells") <- n_cells
  value
}

# 【4.3】先把每位患者的 r 转成 Fisher z，再按患者等权计算平均值和 95% 置信区间。
# 这样不会让细胞数最多的患者自动主导结果，P 值也不把所有细胞当作独立重复。
combine_patients <- function(r) {
  r <- r[is.finite(r)]
  n <- length(r)
  z <- atanh(pmax(-0.999999, pmin(0.999999, r)))
  avg <- if (n) mean(z) else NA_real_
  se <- if (n >= 3L) sd(z) / sqrt(n) else NA_real_
  width <- if (is.finite(se)) qt(0.975, df = n - 1L) * se else NA_real_
  p <- if (is.finite(se) && se > 0) 2 * pt(-abs(avg / se), df = n - 1L) else NA_real_
  data.frame(n_patients = n, n_positive = sum(r > 0), n_negative = sum(r < 0),
             mean_r = tanh(avg), lcl = tanh(avg - width), ucl = tanh(avg + width), p = p)
}

# 【4.4】比较调整前后关联。第一个区块针对增殖、E2F、G2M 和肝细胞功能。
# 第二个区块专门复核 CytoTRACE，调整周期、深度、增殖和肝细胞功能。
# 对比 CancerSEA 增殖分数本身时，不把同一个增殖评分再塞入其自变量的校正项。
# 原评分和它的残差在使用同一批细胞及同一套协变量做偏相关时，可能得到相同结果。
# 这是因为偏相关已经扣除了残差化时移除的线性成分。比较变化时请看同一个评分的不同模型行。
sc_predictors <- c("SU_original", "SU_original_residual", "SU_mean_raw", "SU_mean_residual")
comparisons <- list()
compare_one <- function(x, y, model, d, adjust) {
  r <- patient_partial(d[[x]], d[[y]], d, adjust)
  data.frame(score = x, outcome = y, model = model, patient = rownames(r),
             n_cells = unname(attr(r, "n_cells")), r = r[, 1L], row.names = NULL)
}
for (score_name in sc_predictors) {
  for (outcome in c("proliferation", "e2f", "hallmark_g2m", "hepatocyte_function")) {
    comparisons[[length(comparisons) + 1L]] <- compare_one(score_name, outcome, "unadjusted", cells, character())
    comparisons[[length(comparisons) + 1L]] <- compare_one(score_name, outcome, "cycle_depth", cells, adjust_cycle_depth)
  }
}
if (any(is.finite(cells$cyto))) {
  # 若提供了亚状态列，使用完整的同一批细胞比较这几套 CytoTRACE 模型。
  cyto_data <- cells[is.finite(cells$cyto) & complete.cases(cells[, adjust_full, drop = FALSE]), , drop = FALSE]
  stopifnot(nrow(cyto_data) > 0L)
  for (score_name in c(sc_predictors, "proliferation")) {
    full_x <- setdiff(adjust_full, score_name)
    specs <- list(unadjusted = character(), cycle_depth = adjust_cycle_depth, full = full_x)
    for (model_name in names(specs)) {
      comparisons[[length(comparisons) + 1L]] <- compare_one(score_name, "cyto", model_name, cyto_data, specs[[model_name]])
    }
    g1 <- cyto_data[cyto_data$Phase == "G1", , drop = FALSE]
    if (nrow(g1)) {
      comparisons[[length(comparisons) + 1L]] <- compare_one(score_name, "cyto", "G1_full", g1, full_x)
    }
  }
}
r_by_patient <- do.call(rbind, comparisons)
r_blocks <- split(r_by_patient, list(r_by_patient$score, r_by_patient$outcome, r_by_patient$model), drop = TRUE)
r_summary <- do.call(rbind, lapply(r_blocks, function(x) {
  cbind(x[1L, c("score", "outcome", "model")], combine_patients(x$r))
}))
r_summary$BH_q <- p.adjust(r_summary$p, method = "BH")

# 【4.5 出图】灰色小点各代表一位患者，彩色大点是患者等权汇总，线段是 95% 置信区间。
# n 是可估计相关系数的患者数。第一张图看增殖和肝功能，第二张图看 CytoTRACE。
model_labels <- c(unadjusted = "Unadjusted", cycle_depth = "Cycle + depth", full = "Fully adjusted", G1_full = "G1 only, fully adjusted")
model_colors <- c(unadjusted = "#6C7787", cycle_depth = "#287E9C", full = "#C34B45", G1_full = "#3A8F7A")
if (nzchar(state_col)) model_labels["cycle_depth"] <- "Cycle + depth + state"

plot_correlation_forest <- function(rows, labels, headline, context) {
  y <- rev(seq_len(nrow(rows)))
  par(mar = c(5, 17.5, 5, 2.4), las = 1)
  plot(NA, xlim = c(-1, 1), ylim = c(0.4, nrow(rows) + 0.65), xlab = "Patient-level correlation (r)",
       ylab = "", yaxt = "n", main = headline)
  mtext(context, side = 3, line = 0.4, cex = 0.78)
  axis(2, y, labels = sprintf("%s  (n=%d)", labels, rows$n_patients), tick = FALSE, cex.axis = 0.76)
  abline(v = 0, lty = 2, col = "#7C8BA0")
  for (i in seq_along(y)) {
    index <- r_by_patient$score == rows$score[i] & r_by_patient$outcome == rows$outcome[i] &
      r_by_patient$model == rows$model[i] & is.finite(r_by_patient$r)
    patient_r <- r_by_patient$r[index]
    if (length(patient_r)) points(patient_r, rep(y[i] - 0.13, length(patient_r)), pch = 16, cex = 0.54, col = "#A5AFBD")
    color <- model_colors[rows$model[i]]
    if (is.finite(rows$lcl[i]) && is.finite(rows$ucl[i])) {
      segments(rows$lcl[i], y[i] + 0.10, rows$ucl[i], y[i] + 0.10, col = color, lwd = 2)
    }
    if (is.finite(rows$mean_r[i])) points(rows$mean_r[i], y[i] + 0.10, pch = 18, cex = 1.28, col = color)
    if (!is.finite(rows$mean_r[i])) text(0, y[i], "Insufficient data", cex = 0.7, col = "#7C8BA0")
  }
}

fig04 <- file.path(out_sc, "04_patient_correlations_and_CytoTRACE.pdf")
grDevices::pdf(fig04, width = 10.5, height = 7.5)
comparison_rows <- subset(r_summary, score == "SU_original" & outcome != "cyto")
outcome_labels <- c(proliferation = "CancerSEA proliferation", e2f = "Hallmark E2F", hallmark_g2m = "Hallmark G2M",
                    hepatocyte_function = "Hepatic function")
comparison_rows <- comparison_rows[order(match(comparison_rows$outcome, names(outcome_labels)),
                                         match(comparison_rows$model, names(model_labels))), ]
plot_correlation_forest(comparison_rows, paste(outcome_labels[comparison_rows$outcome], model_labels[comparison_rows$model], sep = " | "),
                        "Original SUscore vs independent signatures", "Gray dots: patients | Diamonds and lines: pooled r and 95% CI")

cyto_scores <- c(SU_original = "Original SUscore", SU_mean_raw = "Mean SU score", proliferation = "CancerSEA proliferation")
cyto_rows <- subset(r_summary, outcome == "cyto" & score %in% names(cyto_scores))
if (nrow(cyto_rows)) {
  cyto_rows <- cyto_rows[order(match(cyto_rows$score, names(cyto_scores)), match(cyto_rows$model, names(model_labels))), ]
  plot_correlation_forest(cyto_rows, paste(cyto_scores[cyto_rows$score], model_labels[cyto_rows$model], sep = " | "),
                          "Patient-level association with CytoTRACE", "Full SU models include proliferation and hepatic function")
} else {
  plot.new()
  title("Patient-level association with CytoTRACE")
  text(0.5, 0.5, "No matched CytoTRACE values. Check the metadata column and cell barcodes.")
}
invisible(grDevices::dev.off())
message("已出图  ", fig04)
# 【先看】CytoTRACE 页对比同一 SU 评分的 Unadjusted 与 Fully adjusted，注意 n 和区间宽度。




# 1. 按条形码匹配第 02 步得到的校正后评分
stopifnot(!anyDuplicated(cells$barcode))
idx <- match(colnames(sce.epi), cells$barcode)
stopifnot(!anyNA(idx))

su_adjusted <- cells$SU_original_residual[idx]
stopifnot(all(is.finite(su_adjusted)))

# 2. 保留原分组，方便查看哪些细胞换了组
if (!"Group_original" %in% colnames(sce.epi[[]])) {
  sce.epi$Group_original <- as.character(sce.epi$Group)
}

# 3. 按校正后 SUscore 的中位数重新分组
sce.epi$SUscore_adjusted <- su_adjusted
median_adjusted <- median(su_adjusted)
median_adjusted
sce.epi$Group <- ifelse(
  su_adjusted > median_adjusted,
  "SUhighmc",
  "SUlowmc"
)

qsave(sce.epi,"sce.epi.adjust.qs")

################################################################################
###############################################################################3
#####调整后的高低评分
# 设置比较组并计算差异基因
sce<-sce.epi
Idents(sce) <- "Group"
deg <- FindMarkers(sce, ident.1 = "SUhighmc", logfc.threshold = 0)
write.csv(deg,"high_lowepi_deg.csv")

deg<-read.csv("high_lowepi_deg.csv",header=T,row.names = 1)

# 构建排序基因列表 (按 log2FC 降序排列)
geneList <- deg$avg_log2FC
names(geneList) <- rownames(deg)
geneList <- sort(geneList, decreasing = TRUE)

# ID 转换：Symbol 转 EntrezID (Reactome 和 WikiPathways 需要)
gene_df <- bitr(names(geneList), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# 保持原有的排序顺序
geneList_entrez <- geneList[names(geneList) %in% gene_df$SYMBOL]
names(geneList_entrez) <- gene_df$ENTREZID[match(names(geneList_entrez), gene_df$SYMBOL)]

# 2. 多数据库 GSEA 分析
# 利用排好序的基因列表，分别在 Hallmark、Reactome 和 WikiPathways 三大数据库中进行富集分析。
# # 1. Hallmark 通路分析 (使用 Symbol)
# h_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
#   dplyr::select(gs_name, gene_symbol)
# gsea_hallmark <- GSEA(geneList, TERM2GENE = h_t2g, pvalueCutoff = 0.05)
# 
# # 2. Reactome 分析 (使用 EntrezID)
# gsea_reactome <- gsePathway(geneList_entrez, pvalueCutoff = 0.05, organism = "human")
# 
# # 3. WikiPathways 分析 (使用 EntrezID)
# gsea_wiki <- gseWP(geneList_entrez, organism = "Homo sapiens")
# 假如连接不上数据库，那咱们就从本地加载导入

# ====================================================================
# 2. 多数据库 GSEA 分析 (纯本地离线版)
# ====================================================================
# 1. 彻底解决网络超时 (HTTP 504) 问题。
# 2. 全面使用 Symbol 格式，省去了 EntrezID 转换的步骤。
# 3. 统一使用 clusterProfiler 的基础 GSEA() 函数，代码更整洁。

# -----------------------------
# 1) 读取基因集
# -----------------------------
Go_geneSet        <- read.gmt("GeneSet/c5.go.v7.5.1.symbols.gmt")
Hall_geneSet        <- read.gmt("GeneSet/h.all.v2026.1.Hs.symbols.gmt")
Kegg_geneSet        <- read.gmt("GeneSet/c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt")
Reactome_geneSet    <- read.gmt("GeneSet/c2.cp.reactome.v2026.1.Hs.symbols.gmt")
Wikipathway_geneSet <- read.gmt("GeneSet/c2.cp.wikipathways.v2026.1.Hs.symbols.gmt")

# -----------------------------
# 2) GSEA 分析
# -----------------------------
gsea_go <- GSEA(geneList, TERM2GENE = Go_geneSet, pvalueCutoff = 0.05)
gsea_hallmark <- GSEA(geneList, TERM2GENE = Hall_geneSet, pvalueCutoff = 0.05)
gsea_reactome <- GSEA(geneList, TERM2GENE = Reactome_geneSet, pvalueCutoff = 0.05)
gsea_wiki     <- GSEA(geneList, TERM2GENE = Wikipathway_geneSet, pvalueCutoff = 0.05)
gsea_kegg     <- GSEA(geneList, TERM2GENE = Kegg_geneSet, pvalueCutoff = 0.05)

# -----------------------------
# 3) 导出为 CSV
# -----------------------------
write.csv(as.data.frame(gsea_go), "GSEA_GO.csv", row.names = FALSE)
write.csv(as.data.frame(gsea_hallmark), "GSEA_Hallmark.csv", row.names = FALSE)
write.csv(as.data.frame(gsea_reactome), "GSEA_Reactome.csv", row.names = FALSE)
write.csv(as.data.frame(gsea_wiki),     "GSEA_Wikipathway.csv", row.names = FALSE)
write.csv(as.data.frame(gsea_kegg),     "GSEA_KEGG.csv", row.names = FALSE)

# 3. 绘制双向条形图 (复现 Figure 8B)
# 通过自定义绘图函数，提取各数据库中上调（Up）和下调（Down）最显著的 Top 5 通路，绘制带有内部标签和 P 值的镜像双向条形图。

# 定义 1:1 复现文献风格的绘图函数
# -----------------------------
# 0) 加载包
# -----------------------------
library(dplyr)
library(ggplot2)
library(stringr)
library(patchwork)

# -----------------------------
# 1) 绘图函数：直接读取已筛选好的 CSV
# -----------------------------
plot_gsea_from_csv <- function(csv_file, title_name) {
  df <- read.csv(csv_file, stringsAsFactors = FALSE)
  if (nrow(df) == 0) return(NULL)
  plot_data <- df %>%
    mutate(
      group = ifelse(NES > 0, "Up", "Down"),
      label_name = gsub("^GOBP_|^HALLMARK_|^REACTOME_|^WP_|^KEGG_", "", Description),
      label_name = sub("_", " ", label_name),
      label_name = str_wrap(label_name, width = 28),
      group_order = ifelse(NES > 0, 1, 2),
      nes_order = ifelse(NES > 0, -NES, NES)
    ) %>%
    arrange(group_order, nes_order) %>%
    mutate(
      group = factor(group, levels = c("Down", "Up")),
      label_name = factor(label_name, levels = rev(unique(label_name)))
    )
  
  p <- ggplot(plot_data, aes(x = label_name, y = NES, fill = group)) +
    geom_col(width = 0.7, color = "black", linewidth = 0.2) +
    
    # 通路名称
    geom_text(
      aes(
        y = ifelse(NES > 0, -0.18, 0.18),
        label = label_name
      ),
      hjust = ifelse(plot_data$NES > 0, 1, 0),
      size = 3.5,
      lineheight = 0.9,
      fontface = "plain",
      color = "black"
    ) +
    
    # P 值
    geom_text(
      aes(
        y = NES + ifelse(NES > 0, 0.12, -0.12),
        label = sprintf("%.2e", p.adjust),
        hjust = ifelse(NES > 0, 0, 1)
      ),
      size = 3.2,
      fontface = "italic",
      color = "#992024"
    ) +
    
    coord_flip(clip = "off") +
    scale_fill_manual(values = c("Up" = "#992024", "Down" = "#1a4779")) +
    scale_y_continuous(
      limits = c(-3, 3),
      breaks = seq(-3, 3, 1),
      name = "Normalized Enrichment Score"
    ) +
    theme_classic() +
    theme(
      axis.title.y = element_blank(),
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank(),
      axis.line.y = element_blank(),
      axis.line.x = element_line(linewidth = 0.6),
      axis.text.x = element_text(size = 10, color = "black", face = "bold"),
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14, vjust = 2),
      legend.position = "none",
      plot.margin = unit(c(5, 12, 5, 12), "mm"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank()
    ) +
    labs(title = title_name)
  
  return(p)
}


# -----------------------------
# 2) 直接读取你已经筛选好的 CSV
# -----------------------------
p1 <- plot_gsea_from_csv("GSEA_Reactome.csv", "Reactome")
p2 <- plot_gsea_from_csv("GSEA_Wikipathway.csv", "Wikipathway")
p3 <- plot_gsea_from_csv("GSEA_Hallmark.csv", "Hallmark")
p4 <- plot_gsea_from_csv("GSEA_KEGG.csv", "KEGG")
p5 <- plot_gsea_from_csv("GSEA_GO.csv", "GO")
# -----------------------------
# 3) 合并子图
# -----------------------------
final_plot_3b <- (p5) +
  plot_layout(widths = c(1, 1, 1))
print(final_plot_3b)
library(ggview)
final_plot_3b+canvas(width = 15,height = 5)
ggsave(final_plot_3b,file="final_plot_3b.pdf",width = 16,height = 5)
dev.off()



#GO富集分析
# 先确认排名向量的名字是什么类型
head(names(geneList))
# 如果是基因符号，直接重跑这一步
ego3 <- clusterProfiler::gseGO(
  geneList     = geneList,
  OrgDb        = org.Hs.eg.db,
  keyType      = "SYMBOL",
  ont          = "BP",
  minGSSize    = 5,
  maxGSSize    = 500,
  pvalueCutoff = 1
)
GOresult <- ego3@result
## 将富集结果中的 ENTREZID 重新转为 SYMBOL
for (i in 1:dim(GOresult)[1]) {
  arr = unlist(strsplit(as.character(GOresult[i,"core_enrichment"]), split="/"))
  gene_names = paste(unique(names(Symbol[Symbol %in% arr])), collapse="/")
  GOresult[i,"geneID"] = gene_names
}



#单通路画图
library(ggview)
library(GseaVis)
p1<-gseaNb(object = ego3,
           geneSetID = "GO:0042254", # 通路ID
           addPval=T,  # 显示p值 NES信息
           htHeight=0.6, # 热图高度占比
           subPlot = 2) # 画1，2两个部分，可以都尝试下 就知道有哪些
p1+canvas(width = 8.5,height = 6)
ggsave("gsea.pdf",width = 8.5,height = 6)
dev.off()




#读取 CancerSEA.csv
library(clusterProfiler)
library(dplyr)
library(readr)
library(GseaVis)
library(ggplot2)
library(patchwork)
#读取 GMT 文件
gmt_file <- "GeneSet/25geneset.gmt"
gmt_lines <- readLines(gmt_file)
head(gmt_lines)
#把 GMT 转成 TERM2GENE
gmt_list <- strsplit(gmt_lines, "\t")
term2gene <- do.call(rbind, lapply(gmt_list, function(x) {
  term <- x[1]
  genes <- x[-c(1,2)]
  
  data.frame(
    term = term,
    gene = genes,
    stringsAsFactors = FALSE
  )
}))
head(term2gene)

#排序 geneList
geneList <- sort(geneList, decreasing = TRUE)
head(geneList)
gsea_obj <- GSEA(
  geneList = geneList,
  TERM2GENE = term2gene,
  pvalueCutoff = 1,
  minGSSize = 1,
  maxGSSize = 500,
  verbose = FALSE
)
result<-gsea_obj@result
unique(term2gene$term)
write.csv(result,"CancerSEAresult.csv")

term_id <- "Proteasomal Degradation"
{core_str <- gsea_obj@result[gsea_obj@result$ID == term_id, "core_enrichment"]
  core_str <- as.character(core_str[1])
  genes_to_label <- head(unlist(strsplit(core_str, "/")), 5)
  genes_to_label
  p_Proteasomal <- gseaNb(
    object = gsea_obj,
    geneSetID = term_id,
    subPlot = 3,
    lineSize = 1.5,
    curveCol = "#924495",
    addGene = genes_to_label,
    geneCol = "#4570a0",
    arrowType = "open",
    newGsea = TRUE,
    rmSegment = TRUE,
    rmHt = TRUE,
    addPval = TRUE,
    pvalX = 0.9,
    pvalY = 0.9,
    rmPrefix = FALSE
  ) +
    labs(title = term_id, y = "Running Enrichment Score") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold.italic", size = 14),
      axis.title.y = element_text(size = 10, face = "bold.italic"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank()
    )
}
term_id <- "Protein Synthesis"
{core_str <- gsea_obj@result[gsea_obj@result$ID == term_id, "core_enrichment"]
  core_str <- as.character(core_str[1])
  genes_to_label <- head(unlist(strsplit(core_str, "/")), 5)
  genes_to_label
  p_Protein <- gseaNb(
    object = gsea_obj,
    geneSetID = term_id,
    subPlot = 3,
    lineSize = 1.5,
    curveCol = "#924495",
    addGene = genes_to_label,
    geneCol = "#4570a0",
    arrowType = "open",
    newGsea = TRUE,
    rmSegment = TRUE,
    rmHt = TRUE,
    addPval = TRUE,
    pvalX = 0.9,
    pvalY = 0.9,
    rmPrefix = FALSE
  ) +
    labs(title = term_id, y = "Running Enrichment Score") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold.italic", size = 14),
      axis.title.y = element_text(size = 10, face = "bold.italic"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank()
    )
}

term_id <- "Inflammation"
{core_str <- gsea_obj@result[gsea_obj@result$ID == term_id, "core_enrichment"]
  core_str <- as.character(core_str[1])
  genes_to_label <- head(unlist(strsplit(core_str, "/")), 5)
  genes_to_label
  p_Inflammation <- gseaNb(
    object = gsea_obj,
    geneSetID = term_id,
    subPlot = 3,
    lineSize = 1.5,
    curveCol = "#924495",
    addGene = genes_to_label,
    geneCol = "#4570a0",
    arrowType = "open",
    newGsea = TRUE,
    rmSegment = TRUE,
    rmHt = TRUE,
    addPval = TRUE,
    pvalX = 0.9,
    pvalY = 0.9,
    rmPrefix = FALSE
  ) +
    labs(title = term_id, y = "Running Enrichment Score") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold.italic", size = 14),
      axis.title.y = element_text(size = 10, face = "bold.italic"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank()
    )
}
term_id <- "Quiescence"
{core_str <- gsea_obj@result[gsea_obj@result$ID == term_id, "core_enrichment"]
  core_str <- as.character(core_str[1])
  genes_to_label <- head(unlist(strsplit(core_str, "/")), 5)
  genes_to_label
  p_Quiescence <- gseaNb(
    object = gsea_obj,
    geneSetID = term_id,
    subPlot = 3,
    lineSize = 1.5,
    curveCol = "#924495",
    addGene = genes_to_label,
    geneCol = "#4570a0",
    arrowType = "open",
    newGsea = TRUE,
    rmSegment = TRUE,
    rmHt = TRUE,
    addPval = TRUE,
    pvalX = 0.9,
    pvalY = 0.9,
    rmPrefix = FALSE
  ) +
    labs(title = term_id, y = "Running Enrichment Score") +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold.italic", size = 14),
      axis.title.y = element_text(size = 10, face = "bold.italic"),
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank()
    )
}
# 组合四宫格
final_fig4c <- (p_Proteasomal | p_Protein) / (p_Inflammation | p_Quiescence)
print(final_fig4c)
library(ggview)
final_fig4c+canvas(width = 13,height = 5)
ggsave(final_fig4c,file="final_fig4c.pdf",width = 13,height = 5)
dev.off()

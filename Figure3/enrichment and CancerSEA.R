
rm(list = ls())       # Clear the workspace.
gc()  # Run garbage collection to free memory.


options(stringsAsFactors = F)
{ library(Seurat)
  library(clusterProfiler)
  library(org.Hs.eg.db) # Human gene annotation database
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
sce.epi=qread("sce_epi_NT_with_CopyKAT.qs")
table(sce.epi$CopyKAT)
sce.epi=sce.epi[,sce.epi$tissue %in% c("T")]
sce.epi=sce.epi[,sce.epi$CopyKAT %in% c("aneuploid")]
table(sce.epi$patients)

# Calculate the median of Scoring.
median_value <- median(sce.epi$Scoring, na.rm = TRUE)
median_value
# Group samples by the median score.
sce.epi$Group <- ifelse(sce.epi$Scoring > median_value, "SUhighmc", "SUlowmc")
table(sce.epi$Group)
qsave(sce.epi, file = "sce_epi_T_aneuploid.qs")

###########################################Adjust for cell cycle and proliferation#####################################
# Step 1. Load the Seurat object and select malignant HCC cells.
# Open this file in RStudio and run each section in order. Use the same R session for steps 1-5.
# Use getwd() to confirm that the working directory is the original GSE149614 analysis directory.
# File and column names follow the original script. Keep the original object and use a new object named sc below.
library(Seurat)
library(Matrix)
# [1.1] Use sce.epi directly if it is already available from the original script.
# In a new session, the code below loads the original qs file.
if (!exists("sce.epi")) sce.epi <- qs::qread("sce_epi_NT_with_CopyKAT.qs")
meta0 <- sce.epi[[]]
stopifnot(all(c("tissue", "CopyKAT", "patients", "Scoring") %in% names(meta0)))
stopifnot(is.numeric(meta0$Scoring))
print(table(meta0$tissue, meta0$CopyKAT, useNA = "ifany"))

# [1.2] Retain cells from tumor tissue that CopyKAT classified as aneuploid.
# Patient IDs and original scores are required to reproduce the original groups and calculate patient-level statistics.
tumour <- which(meta0$tissue == "T" & meta0$CopyKAT == "aneuploid")
keep <- tumour[is.finite(meta0$Scoring[tumour]) &
                 !is.na(meta0$patients[tumour]) & nzchar(trimws(as.character(meta0$patients[tumour])))]
stopifnot(length(keep) > 0L)
sc <- sce.epi[, rownames(meta0)[keep]]
cat("符合组织和倍性条件的细胞", length(tumour), "\n")
cat("纳入分析的细胞", length(keep), "\n")

# [1.3] Extract raw UMI counts and normalized RNA expression for the same cells.
# Use counts for pseudobulk aggregation and normalized expression for gene set scoring.
# In Seurat 5, the RNA assay may have separate layers for each sample. Join the layers before extracting the matrices.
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

# [1.4] Calculate library size and the number of detected genes from raw RNA counts to avoid using QC metrics from another assay.
# The log1p transformation computes log(1 + x) and reduces the influence of very large UMI counts on linear regression.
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

# [First check] Review cell counts by patient and group. Check that gene row names are HGNC symbols such as ALB and MKI67.
# If row names start with ENSG, map the gene IDs and resolve duplicate genes before step 2.
print(head(rownames(log_rna)))
su_colors <- c(SUlowmc = "#287E9C", SUhighmc = "#C34B45")

# [1.5 Plot] Each row shows one patient. Blue denotes low scores and red denotes high scores. Cell counts on the x-axis help identify overrepresented patients.
# Step 3 reuses this function. The threshold argument sets the minimum cell count line, and paired marks patients eligible for paired analysis.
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
  # Place the group color legend above the plot so it does not obscure any patient bars.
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


# Step 2. Adjust for cell cycle and sequencing depth and calculate biological control scores.
# Complete step 1 first. Prepare SU_original_gene_symbols.txt in the working directory with one original SU gene symbol per line.
# Use the SU gene set used in the paper. Do not substitute differentially expressed genes from the high versus low comparison.

# [2.1] Load the gene set and check how many SU genes were detected in these malignant cells.
su_input <- unique(scan("SRGs.txt", what = character(), quiet = TRUE))
detected_fraction <- Matrix::rowMeans(counts > 0)
detected_genes <- rownames(counts)[detected_fraction > 0]
su_genes <- intersect(su_input, detected_genes)
cat("原始 SU 基因数", length(su_input), "，检出基因数", length(su_genes), "\n")
stopifnot(length(su_genes) >= 3L)

# [2.2] Prepare continuous S and G2/M scores and assign G1, S or G2/M phase.
# Reuse complete scores from the original object when available to facilitate comparison with the figures in the paper.
# If recalculation is needed, use Seurat's human cell cycle genes and exclude SU genes to avoid direct overlap.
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

# [2.3] Regress the original Scoring values and the mean log expression of SU genes separately on the four covariates.
# Store the QR decomposition of the design matrix and reuse it to adjust each random gene set.
# qr.resid returns the portion of each score that the four covariates do not explain linearly.
nuisance <- c("S_score", "G2M_score", "log_features", "log_UMI")
qc_design <- model.matrix(~ S_score + G2M_score + log_features + log_UMI, data = cells)
qc_qr <- qr(qc_design)
cat("校正矩阵秩", qc_qr$rank, "/", ncol(qc_design), "\n")
cells$SU_original_residual <- qr.resid(qc_qr, cells$SU_original)
cells$SU_mean_raw <- Matrix::colMeans(log_rna[su_genes, , drop = FALSE])
cells$SU_mean_residual <- qr.resid(qc_qr, cells$SU_mean_raw)
# For a fixed, equally weighted linear score, averaging gene-level regression residuals gives the same result as regressing the mean score.
# If the paper used UCell or AUCell for the original score, report SU_mean_residual as a separate sensitivity score.
cells$group_mean_adjusted <- split_SU(cells$SU_mean_residual)
cells$group_original_residual <- split_SU(cells$SU_original_residual)

# [2.3 Supplementary plot] Compare the original groups with groups defined by the original Scoring residuals using the same cells.
# Keep the Phase assignments from step 2.2 and change only the grouping. Use cells with valid phase assignments in each group as the denominator.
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

# [2.4] Read the two existing GMT files and calculate control scores using gene sets that exclude SU genes.
# Use CancerSEA Proliferation to assess proliferation and retain separate E2F and G2M scores.
# Use the union of bile acid and xenobiotic metabolism genes as a proxy for hepatocyte function. Replace hep_genes if an independent functional signature is available.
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

# [2.5 Plot] Page 1 compares cell cycle phase proportions and the distributions of original and recalculated scores across the original groups.
# Page 2 shows correlations with cell cycle, sequencing depth and control gene sets before and after adjustment. These cell-level comparisons are descriptive only.
# If the colors differ substantially between the two rows, review the patient-level estimates and confidence intervals in step 4.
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

# Label each heatmap cell with its correlation coefficient. Blue indicates negative values, red indicates positive values and white indicates values near zero.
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


# Step 3. Count patients and generate paired pseudobulk samples.
# Complete steps 1 and 2 first. Sum counts separately for high- and low-score cells within each patient to obtain one sample pair.
# Each patient is one replicate. A patient with 1,000 cells still contributes only one sample pair.

# [3.1] Prespecify a minimum cell count per patient per group. Start with 20 and report how many patients qualify for pairing.
# Review three grouping schemes separately: the original groups, groups based on recalculated adjusted SU gene scores, and groups based on the original Scoring residuals.
min_cells_each <- 20L
groupings <- list(original = cells$group_original, mean_adjusted = cells$group_mean_adjusted,
                  original_residual = cells$group_original_residual)
group_levels <- c("SUlowmc", "SUhighmc")

# [3.2] Each iteration processes one grouping scheme. To start with the original groups only, use for (scheme in "original") on the next line.
for (scheme in names(groupings)) {
  group <- factor(groupings[[scheme]], levels = group_levels)
  n_by_patient <- table(cells$patient, group)
  patients_paired <- rownames(n_by_patient)[rowSums(n_by_patient >= min_cells_each) == 2L]
  # Plot patient counts first to show why a grouping scheme may yield too few eligible pairs.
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
  
  # [3.3] Map each cell to a patient and score group, then sum the corresponding columns of the raw count matrix.
  pb <- data.frame(patient = factor(rep(patients_paired, each = 2L)),
                   group = factor(rep(group_levels, times = length(patients_paired)), levels = group_levels))
  keep_cells <- which(cells$patient %in% patients_paired)
  col_j <- 2L * (match(cells$patient[keep_cells], patients_paired) - 1L) + as.integer(group[keep_cells])
  membership <- Matrix::sparseMatrix(i = seq_along(keep_cells), j = col_j, x = 1,
                                     dims = c(length(keep_cells), nrow(pb)))
  pb_counts <- as.matrix(counts[, keep_cells, drop = FALSE] %*% membership)
  colnames(pb_counts) <- paste0("PB", seq_len(nrow(pb)))
  pb$n_cells <- as.numeric(Matrix::colSums(membership))
  # Save the mean cell cycle scores and sequencing depth across cells in each sample for additional adjustment models.
  for (v in nuisance) {
    pb[[v]] <- as.numeric(Matrix::crossprod(membership, cells[[v]][keep_cells])) / pb$n_cells
  }
  
  # [3.4] The base model accounts for pairing through patient fixed effects. The additional model also includes cell cycle and sequencing depth.
  # If there are too few patients or the covariates are highly collinear, print the reason and skip the affected model.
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
    # [3.5 Plot] The volcano plot shows log2FC for the high-score group relative to the low-score group on the x-axis. The dashed line marks FDR = 0.05.
    # Colors distinguish significantly upregulated genes, significantly downregulated genes and genes that do not meet the FDR threshold.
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
    
    # [Optional] Examine pathways such as MYC, E2F and G2/M. Exclude genes used to define the SU groups from the ranking.
    # This reduces circularity from testing the enrichment of the same genes used to define the groups.
    ranks <- setNames(sign(de$logFC) * sqrt(de$F), de$gene)
    ranks <- sort(ranks[!names(ranks) %in% su_input & is.finite(ranks)], decreasing = TRUE)
    if (requireNamespace("fgsea", quietly = TRUE) && length(ranks) >= 15L) {
      set.seed(24601L)
      pathways <- as.data.frame(fgsea::fgseaMultilevel(hallmark, ranks, minSize = 15L, nproc = 1L))
      # [3.6 Optional plot] If fgsea is available, plot the top 10 Hallmark pathways with the FDR next to each label.
      # The sign of the NES follows the same convention as the volcano plot. Lighter colors indicate pathways with FDR > 0.05.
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

# [First check] Review 03_original_patient_pairs.pdf. Asterisks mark patients included in the paired model.
# Then compare the volcano and Hallmark NES plots for the original and adjusted groups. Positive x-axis values favor the high-score group.


# Step 4. Test associations with proliferation, hepatocyte function and CytoTRACE using patients as the units of analysis.
# This step requires steps 1 and 2 and does not use the results from step 3.
# [4.1] Set cyto_col to the object column used for the correlation analysis in the figure.
# Find candidate columns with grep("cyto", names(sc[[]]), value = TRUE, ignore.case = TRUE).
# For values stored in an external table, match complete cell barcodes as shown below. Avoid joining rows by position.
# cyto_table <- read.csv("CytoTRACE_per_cell.csv")
# stopifnot(!anyDuplicated(cyto_table$barcode))
# sc$CytoTRACE <- cyto_table$score[match(colnames(sc), cyto_table$barcode)]
cyto_col <- "CytoTRACE"
# If malignant cell substates were independently annotated, enter the column name here. Do not use the high and low SU groups as substates.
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

# [4.2] Within each patient, apply the same adjustment to the SU score and the target variable, then correlate their residuals.
# A patient's correlation cannot be estimated if either variable is constant or too few cells are available.
# Step 5 reuses this function to apply identical criteria to the random gene sets and the original SU gene set.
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

# [4.3] Apply Fisher's z transformation to each patient's r, then calculate the mean and 95% confidence interval with equal weight per patient.
# This prevents patients with the most cells from dominating the results and avoids treating individual cells as independent replicates when calculating P values.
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

# [4.4] Compare associations before and after adjustment. The first block covers proliferation, E2F, G2M and hepatocyte function.
# The second block reassesses CytoTRACE after adjustment for cell cycle, sequencing depth, proliferation and hepatocyte function.
# When testing the CancerSEA proliferation score itself, exclude that score from the adjustment covariates.
# The original score and its residuals may yield identical partial correlations when evaluated on the same cells with the same covariates.
# Partial correlation already removes the linear components removed by residualization. To assess changes, compare model rows for the same score.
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
  # If a substate column is available, compare these CytoTRACE models using the same cells with complete data.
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

# [4.5 Plot] Small gray points show individual patients. Large colored points show equally weighted patient summaries, and lines show 95% confidence intervals.
# Here n counts patients with estimable correlations. The first plot covers proliferation and hepatocyte function, and the second covers CytoTRACE.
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
# [First check] On the CytoTRACE page, compare Unadjusted and Fully adjusted for the same SU score, paying attention to n and interval width.




# 1. Match the adjusted scores from step 02 by cell barcode.
stopifnot(!anyDuplicated(cells$barcode))
idx <- match(colnames(sce.epi), cells$barcode)
stopifnot(!anyNA(idx))

su_adjusted <- cells$SU_original_residual[idx]
stopifnot(all(is.finite(su_adjusted)))

# 2. Retain the original groups to identify cells that changed groups.
if (!"Group_original" %in% colnames(sce.epi[[]])) {
  sce.epi$Group_original <- as.character(sce.epi$Group)
}

# 3. Reassign groups using the median adjusted SUscore.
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
#####Adjusted high- and low-score groups
# Set the comparison groups and identify differentially expressed genes.
sce<-sce.epi
Idents(sce) <- "Group"
deg <- FindMarkers(sce, ident.1 = "SUhighmc", logfc.threshold = 0)

# Rank genes by log2FC in descending order.
geneList <- deg$avg_log2FC
names(geneList) <- rownames(deg)
geneList <- sort(geneList, decreasing = TRUE)

# Convert gene symbols to Entrez IDs for Reactome and WikiPathways.
gene_df <- bitr(names(geneList), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Hs.eg.db)

# Preserve the original ranking.
geneList_entrez <- geneList[names(geneList) %in% gene_df$SYMBOL]
names(geneList_entrez) <- gene_df$ENTREZID[match(names(geneList_entrez), gene_df$SYMBOL)]

# 2. Run GSEA across multiple databases.
# Use the ranked gene list to run separate enrichment analyses for Hallmark, Reactome and WikiPathways.
# # 1. Hallmark pathway analysis using gene symbols
# h_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>% 
#   dplyr::select(gs_name, gene_symbol)
# gsea_hallmark <- GSEA(geneList, TERM2GENE = h_t2g, pvalueCutoff = 0.05)
# 
# # 2. Reactome analysis using Entrez IDs
# gsea_reactome <- gsePathway(geneList_entrez, pvalueCutoff = 0.05, organism = "human")
# 
# # 3. WikiPathways analysis using Entrez IDs
# gsea_wiki <- gseWP(geneList_entrez, organism = "Homo sapiens")
# Load local files if the database connection fails.

# ====================================================================
# 2. Run GSEA across multiple databases using only local files.
# ====================================================================
# 1. Avoid network timeouts (HTTP 504).
# 2. Use gene symbols throughout to avoid conversion to Entrez IDs.
# 3. Simplify the code by using the same clusterProfiler GSEA() function throughout.

# -----------------------------
# 1) Load the gene sets.
# -----------------------------
Go_geneSet        <- read.gmt("GeneSet/c5.go.v7.5.1.symbols.gmt")
Hall_geneSet        <- read.gmt("GeneSet/h.all.v2026.1.Hs.symbols.gmt")
Kegg_geneSet        <- read.gmt("GeneSet/c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt")
Reactome_geneSet    <- read.gmt("GeneSet/c2.cp.reactome.v2026.1.Hs.symbols.gmt")
Wikipathway_geneSet <- read.gmt("GeneSet/c2.cp.wikipathways.v2026.1.Hs.symbols.gmt")

# -----------------------------
# 2) Run GSEA.
# -----------------------------
gsea_go <- GSEA(geneList, TERM2GENE = Go_geneSet, pvalueCutoff = 0.05)
gsea_hallmark <- GSEA(geneList, TERM2GENE = Hall_geneSet, pvalueCutoff = 0.05)
gsea_reactome <- GSEA(geneList, TERM2GENE = Reactome_geneSet, pvalueCutoff = 0.05)
gsea_wiki     <- GSEA(geneList, TERM2GENE = Wikipathway_geneSet, pvalueCutoff = 0.05)
gsea_kegg     <- GSEA(geneList, TERM2GENE = Kegg_geneSet, pvalueCutoff = 0.05)

# 3. Draw bidirectional bar charts to reproduce Figure 8B.
# For each database, select the five most significant upregulated and downregulated pathways per direction and draw mirrored bars with internal labels and P values.

# Define a plotting function that reproduces the published figure style.
# -----------------------------
# 0) Load packages.
# -----------------------------
library(dplyr)
library(ggplot2)
library(stringr)
library(patchwork)

# -----------------------------
# 1) Define a plotting function that reads the filtered CSV file directly.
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
    
    # Pathway name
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
    
    # P value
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
# 2) Read the previously filtered CSV files directly.
# -----------------------------
p1 <- plot_gsea_from_csv("GSEA_Reactome.csv", "Reactome")
p2 <- plot_gsea_from_csv("GSEA_Wikipathway.csv", "Wikipathway")
p3 <- plot_gsea_from_csv("GSEA_Hallmark.csv", "Hallmark")
p4 <- plot_gsea_from_csv("GSEA_KEGG.csv", "KEGG")
p5 <- plot_gsea_from_csv("GSEA_GO.csv", "GO")
# -----------------------------
# 3) Combine the plot panels.
# -----------------------------
final_plot_3b <- (p5) +
  plot_layout(widths = c(1, 1, 1))
print(final_plot_3b)
library(ggview)
final_plot_3b+canvas(width = 15,height = 5)
ggsave(final_plot_3b,file="final_plot_3b.pdf",width = 16,height = 5)
dev.off()



#GO enrichment analysis
# Check the identifier type used for the names of the ranked vector.
head(names(geneList))
# If the identifiers are gene symbols, rerun this step directly.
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
## Convert ENTREZID values in the enrichment results back to SYMBOL values.
for (i in 1:dim(GOresult)[1]) {
  arr = unlist(strsplit(as.character(GOresult[i,"core_enrichment"]), split="/"))
  gene_names = paste(unique(names(Symbol[Symbol %in% arr])), collapse="/")
  GOresult[i,"geneID"] = gene_names
}



#Plot a single pathway.
library(ggview)
library(GseaVis)
p1<-gseaNb(object = ego3,
           geneSetID = "GO:0042254", # Pathway ID
           addPval=T,  # Display the P value and NES.
           htHeight=0.6, # Fraction of the plot height allocated to the heatmap
           subPlot = 2) # Try subplot options 1 and 2 to see which components each displays.
p1+canvas(width = 8.5,height = 6)
ggsave("gsea.pdf",width = 8.5,height = 6)
dev.off()




#Read CancerSEA.csv.
library(clusterProfiler)
library(dplyr)
library(readr)
library(GseaVis)
library(ggplot2)
library(patchwork)
#Read the GMT file.
gmt_file <- "GeneSet/25geneset.gmt"
gmt_lines <- readLines(gmt_file)
head(gmt_lines)
#Convert the GMT data to TERM2GENE format.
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

#Sort geneList.
geneList <- sort(geneList, decreasing = TRUE)
head(geneList)
gsea_obj <- GSEA(
  geneList = geneList,
  TERM2GENE = term2gene,
  pvalueCutoff = 1,
  minGSSize = 5,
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
# Arrange the four plots in a 2-by-2 grid.
final_fig4c <- (p_Proteasomal | p_Protein) / (p_Inflammation | p_Quiescence)
print(final_fig4c)
library(ggview)
final_fig4c+canvas(width = 13,height = 5)
ggsave(final_fig4c,file="final_fig4c.pdf",width = 13,height = 5)
dev.off()




#Bidirectional volcano plot of differentially expressed genes and GO enrichment plot
# Step 1. Perform differential expression analysis and draw a bidirectional volcano plot.
# Use FindMarkers() to compare the two existing groups using the RNA expression matrix. A value of 'pct.1 - pct.2 = 0.10' means the detection rate is 10 percentage points higher in the high-score group. Color genes with adjusted P < 0.05, |log2FC| >= 0.5 and a detection rate difference of at least 10 percentage points in the same direction as the fold change. Automatically label five genes in each direction. See the Seurat FindMarkers() documentation.
library(Seurat)
library(dplyr)
library(ggplot2)

# If sce is already loaded, continue here.
# sce <- qs::qread("sce.epi.adjust.qs")
table(sce$Group)

# Use a temporary object to handle Seurat v5 RNA layers without changing the group assignments in sce.
sce_de <- sce
if (inherits(sce_de[["RNA"]], "Assay5")) {
  sce_de <- SeuratObject::JoinLayers(
    sce_de, assay = "RNA", layers = c("counts", "data")
  )
  
  # If only counts are available, create a normalized expression layer first.
  if (!"data" %in% SeuratObject::Layers(sce_de[["RNA"]])) {
    sce_de <- NormalizeData(sce_de, assay = "RNA", verbose = FALSE)
  }
}

# Since ident.1 is the high-score group, positive log2FC values indicate higher expression in SUhighmc.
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

# Column 2 contains gene names and column 3 contains gene types.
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

# Red represents the high-score group and blue represents the low-score group.
point_cols <- c(SUhighmc = "#DC3828", SUlowmc = "#36A3C1")
bar_cols   <- c(SUhighmc = "#F08A70", SUlowmc = "#83C6DC")
# Use the same three thresholds for the volcano plot and GO enrichment analysis.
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
  arrange(Direction != "Other")  # Draw gray points first, then overlay the colored points.

# In each direction, label the five genes with the smallest adjusted P values.
# Break ties by giving priority to genes with larger absolute log2FC values.
label_genes <- de_plot %>%
  filter(Direction != "Other") %>%
  group_by(Direction) %>%
  arrange(p_val_adj, desc(abs(avg_log2FC)), .by_group = TRUE) %>%
  slice_head(n = 5) %>%
  ungroup()
# Use the same point size scale in both plots.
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
  # Draw gray points first, then overlay the red and blue points.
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
# Step 2. Run GO Biological Process enrichment for each group and draw a bidirectional bar chart.
# Run enrichGO() separately for the genes shown in red and blue in step 1. Use all genes tested for differential expression that match the human annotation database as the shared background. Set keyType = "SYMBOL" to match the gene identifiers. Select up to five terms per side by BH-adjusted P value. Bar direction identifies the source group, and bar length represents -log10(adjusted P value). See the clusterProfiler enrichGO() manual.
org_db <- org.Hs.eg.db::org.Hs.eg.db

# Use genes tested for differential expression that match the annotation database as the background.
go_background <- intersect(
  de_plot$gene,
  AnnotationDbi::keys(org_db, keytype = "SYMBOL")
)

if (length(go_background) == 0L) {
  stop("没有匹配到人类基因 Symbol，请检查 head(de_plot$gene) 的 ID 格式")
}

# Run GO Biological Process enrichment for differentially expressed genes in the specified direction.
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
  
  # Filter by BH-adjusted P value and retain the five most significant terms in this direction.
  as.data.frame(result) %>%
    filter(is.finite(p.adjust), p.adjust < 0.05) %>%
    arrange(p.adjust, ID) %>%
    slice_head(n = 10) %>%
    mutate(Direction = group_name)
}

go_plot <- bind_rows(run_go("SUhighmc"), run_go("SUlowmc"))
# write.csv(go_plot,"go_plot.csv")

go_plot<-read.csv("go_plot.csv")

# Select up to five GO terms per group and leave a gap between the red and blue groups.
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

# Set the x-axis range based on the enrichment results. Use go_left as the left boundary for both red and blue bars.
go_max <- max(1, abs(go_draw$bar_end))
go_left <- -1.35 * go_max
go_right <- 1.85 * go_max
go_width <- go_right - go_left

# Above the right panel, place the color legend on the left and the point size legend on the right.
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
  # Draw each colored bar from the shared left boundary to its corresponding bar_end.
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
  # Draw the color legend manually.
  geom_point(
    data = colour_key, aes(x = x, y = y, colour = Direction),
    size = 3.4
  ) +
  geom_text(
    data = colour_key,
    aes(x = x + 0.05 * go_width, y = y, label = Direction),
    hjust = 0, size = 2.9
  ) +
  # Draw the point size legend manually using the same scale as the left panel.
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
# Retain ribosomal and mitochondrial genes. Excluding them in advance would directly affect enrichment results for the translation and ribosome pathways under study.
# Step 3. Combine the panels into one figure.
# Place differentially expressed genes on the left and GO terms on the right. Allow extra width for the term names.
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






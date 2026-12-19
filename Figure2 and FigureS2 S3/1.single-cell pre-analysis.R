

# Step 1. Set paths and load packages ----
project_dir <- getwd()
options(stringsAsFactors = FALSE)
getwd()
library(qs)
library(Seurat)
library(ggplot2)
library(patchwork)
library(DoubletFinder)
library(tidydr)

qc_dir <- file.path(project_dir, "1-QC")
harmony_dir <- file.path(project_dir, "2-harmony")
cell_dir <- file.path(project_dir, "3-cell")
dir.create(qc_dir, showWarnings = FALSE)
dir.create(harmony_dir, showWarnings = FALSE)
dir.create(cell_dir, showWarnings = FALSE)

# Step 2. Perform quality control ----
sce <- qread(file.path(project_dir, "GSE149614_NT.qs"))
DefaultAssay(sce) <- "RNA"

if (inherits(sce[["RNA"]], "Assay5")) {
  sce <- SeuratObject::JoinLayers(sce, assay = "RNA")
}
print(table(sce$orig.ident, useNA = "ifany"))

# Step 2.1. Calculate QC metrics ----
mito_genes <- grep("^MT-", rownames(sce), ignore.case = TRUE, value = TRUE)
if (length(mito_genes) == 0L) {
  stop("未找到 MT- 开头的基因，请检查 RNA assay 的基因名格式。")
}
sce <- PercentageFeatureSet(sce, features = mito_genes, col.name = "percent_mito")

ribo_genes <- grep("^RP[SL]", rownames(sce), ignore.case = TRUE, value = TRUE)
sce <- PercentageFeatureSet(sce, features = ribo_genes, col.name = "percent_rb")

# Plot QC metrics before filtering.
feats <- c("nFeature_RNA", "nCount_RNA", "percent_mito")

vln_before <- VlnPlot(
  sce, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 1
) + NoLegend()
print(vln_before)

w_before <- length(unique(sce$orig.ident)) / 3 + 5
ggsave(file.path(qc_dir, "Vlnplot1.pdf"),
       plot = vln_before, width = w_before, height = 10)

scatter_before <- FeatureScatter(
  sce, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5
)
print(scatter_before)
ggsave(file.path(qc_dir, "Scatterplot.pdf"), plot = scatter_before)

# Step 2.2. Filter cells using the original thresholds ----
sce.filt <- subset(
  sce,
  subset = nFeature_RNA > 200 & nFeature_RNA < 6000 &
    nCount_RNA > 1000 & nCount_RNA < 100000 &
    percent_mito < 15
)

# Step 2.3. Remove doublets by 10x capture batch ----
# If orig.ident does not identify the 10x capture batch, use the corresponding metadata column instead.
capture_col <- "orig.ident"
expected_doublet_rate <- 0.05  # The initial estimate is 5%. Adjust it based on the actual number of cells loaded.
cells_after_filter <- ncol(sce.filt)

capture <- trimws(as.character(sce.filt[[]][[capture_col]]))
if (length(capture) != cells_after_filter || anyNA(capture) || any(!nzchar(capture))) {
  stop("请检查 ", capture_col, " 列是否为每个细胞提供了 10x 捕获批次编号。")
}
cells_by_capture <- split(colnames(sce.filt), capture)

# Retrieve raw RNA counts from the RNA assay in Seurat v4 or v5.
if (utils::packageVersion("SeuratObject") >= "5.0.0") {
  rna <- sce.filt[["RNA"]]
  count_pattern <- "^counts(\\.|$)"
  count_layers <- grep(count_pattern, SeuratObject::Layers(rna), value = TRUE)
  if (!length(count_layers)) stop("RNA assay 中找不到原始 counts。")
  if (length(count_layers) > 1L) {
    rna <- SeuratObject::JoinLayers(rna, layers = count_pattern, new = "counts")
    count_layers <- "counts"
  }
  counts <- SeuratObject::LayerData(rna, layer = count_layers[[1L]])
  rm(rna)
} else {
  counts <- Seurat::GetAssayData(sce.filt, assay = "RNA", slot = "counts")
}
if (!all(colnames(sce.filt) %in% colnames(counts))) {
  stop("RNA counts 缺少部分通过初步 QC 的细胞。")
}

run_doubletfinder <- function(cell_names, capture_name) {
  message("DoubletFinder 批次 ", capture_name, "，质控后细胞数 ", length(cell_names))
  n_exp <- round(expected_doublet_rate * length(cell_names))
  if (n_exp < 1L || n_exp >= length(cell_names)) {
    stop("批次 ", capture_name, " 的预期 doublet 数不在有效范围。请检查细胞数和预期比例。")
  }
  
  # Use the temporary object only for detection. Preserve the original metadata and cell names by matching barcodes.
  tmp <- CreateSeuratObject(counts = counts[, cell_names, drop = FALSE])
  tmp <- NormalizeData(tmp, normalization.method = "LogNormalize", scale.factor = 10000,
                       verbose = FALSE)
  tmp <- FindVariableFeatures(tmp, selection.method = "vst", nfeatures = 2000,
                              verbose = FALSE)
  features <- VariableFeatures(tmp)
  n_pc <- min(10L, length(cell_names) - 1L, length(features) - 1L)
  if (n_pc < 2L) stop("批次 ", capture_name, " 的有效细胞或高变基因不足，无法执行 PCA。")
  tmp <- ScaleData(tmp, features = features, verbose = FALSE)
  tmp <- Seurat::RunPCA(tmp, features = features, npcs = n_pc, verbose = FALSE)
  n_pc <- ncol(Embeddings(tmp, "pca"))
  if (n_pc < 2L) stop("批次 ", capture_name, " 的有效主成分少于 2 个。")
  pcs <- seq_len(n_pc)
  
  sweep <- DoubletFinder::paramSweep(tmp, PCs = pcs, sct = FALSE)
  sweep_stats <- DoubletFinder::summarizeSweep(sweep, GT = FALSE)
  pk_stats <- DoubletFinder::find.pK(sweep_stats)
  valid <- which(is.finite(pk_stats$BCmetric))
  if (!length(valid)) stop("批次 ", capture_name, " 的参数扫描没有得到有效的 pK。")
  best <- valid[which.max(pk_stats$BCmetric[valid])]
  best_pk <- as.numeric(as.character(pk_stats$pK[best]))
  
  tmp <- DoubletFinder::doubletFinder(
    tmp, PCs = pcs, pN = 0.25, pK = best_pk, nExp = n_exp, sct = FALSE
  )
  meta <- tmp[[]]
  df_col <- grep("^DF\\.classifications_", colnames(meta), value = TRUE)
  if (length(df_col) != 1L) stop("批次 ", capture_name, " 的分类列无法唯一识别。")
  calls <- setNames(as.character(meta[[df_col]]), rownames(meta))
  if (!setequal(names(calls), cell_names) || !all(calls %in% c("Singlet", "Doublet"))) {
    stop("批次 ", capture_name, " 的 DoubletFinder 分类不完整。")
  }
  
  list(
    calls = calls,
    pk_scan = data.frame(
      capture = capture_name,
      pK = as.numeric(as.character(pk_stats$pK)),
      BCmetric = pk_stats$BCmetric
    ),
    counts = data.frame(
      capture = capture_name,
      post_filter_cells = length(cell_names),
      best_pK = best_pk,
      expected_doublets = n_exp,
      predicted_doublets_removed = sum(calls == "Doublet"),
      singlets_retained = sum(calls == "Singlet")
    )
  )
}

set.seed(123)
df_results <- lapply(names(cells_by_capture), function(capture_name) {
  run_doubletfinder(cells_by_capture[[capture_name]], capture_name)
})
df_calls <- do.call(c, lapply(df_results, function(result) result$calls))
singlet_cells <- colnames(sce.filt)[df_calls[colnames(sce.filt)] == "Singlet"]
if (!length(singlet_cells)) stop("DoubletFinder 后没有保留细胞。")
sce.filt <- subset(sce.filt, cells = singlet_cells)

doublet_counts <- do.call(rbind, lapply(df_results, function(result) result$counts))
print(doublet_counts, row.names = FALSE)
write.csv(doublet_counts, file.path(qc_dir, "doublet_counts_by_capture.csv"), row.names = FALSE)
pk_plot_data <- do.call(rbind, lapply(df_results, function(result) result$pk_scan))
rm(counts, df_results)

# Step 2.3. Supplementary plots of doublet detection results by batch ----
# Panel A. Singlets retained and predicted doublets removed.
plot_counts <- rbind(
  data.frame(capture = doublet_counts$capture,
             classification = "Retained singlets",
             cells = doublet_counts$singlets_retained),
  data.frame(capture = doublet_counts$capture,
             classification = "Removed predicted doublets",
             cells = doublet_counts$predicted_doublets_removed)
)
plot_counts$capture <- factor(plot_counts$capture, levels = rev(doublet_counts$capture))
plot_counts$classification <- factor(
  plot_counts$classification, levels = c("Retained singlets", "Removed predicted doublets")
)

p_doublet_counts <- ggplot(plot_counts, aes(capture, cells, fill = classification)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE)) +
  coord_flip() +
  scale_fill_manual(values = c("#4D779D", "#A24568")) +
  scale_y_continuous(labels = scales::label_comma()) +
  labs(x = "10x capture", y = "Number of cells", fill = NULL) +
  theme_classic(base_size = 11) + theme(legend.position = "top")
ggsave(file.path(qc_dir, "FigS_DoubletFinder_cell_counts.pdf"), p_doublet_counts,
       width = 8, height = max(4.5, 0.28 * nrow(doublet_counts) + 1.5), bg = "white")

# Panel B. The dashed line in each batch's pK sweep marks the pK used for classification.
pk_plot_data <- subset(pk_plot_data, is.finite(pK) & pK > 0 & is.finite(BCmetric))
pk_plot_data$capture <- factor(pk_plot_data$capture, levels = doublet_counts$capture)
selected_pk <- doublet_counts[, c("capture", "best_pK")]
selected_pk$capture <- factor(selected_pk$capture, levels = doublet_counts$capture)

p_pk_scan <- ggplot(pk_plot_data, aes(pK, BCmetric)) +
  geom_line(colour = "#4D779D") +
  geom_point(colour = "#4D779D", size = 1.1) +
  geom_vline(data = selected_pk, aes(xintercept = best_pK),
             colour = "#A24568", linetype = "dashed") +
  facet_wrap(~ capture, ncol = 4, scales = "free_y") +
  scale_x_log10() +
  labs(x = "pK (log scale)", y = "BCmvn") +
  theme_bw(base_size = 10)
ggsave(file.path(qc_dir, "FigS_DoubletFinder_pK_scan.pdf"), p_pk_scan,
       width = 12, height = max(4, 2.2 * ceiling(nrow(doublet_counts) / 4) + 1), bg = "white")

# Step 2.4. Plot the final QC metrics and count cells and patients ----
vln_after <- VlnPlot(
  sce.filt, group.by = "orig.ident", features = feats, pt.size = 0, ncol = 1
) + NoLegend()
print(vln_after)

w_after <- length(unique(sce.filt$orig.ident)) / 3 + 5
ggsave(file.path(qc_dir, "Vlnplot_filt.pdf"),
       plot = vln_after, width = w_after, height = 10)

scatter_after <- FeatureScatter(
  sce.filt, "nCount_RNA", "nFeature_RNA", group.by = "orig.ident", pt.size = 0.5
)
print(scatter_after)
ggsave(file.path(qc_dir, "Scatterplot_filt.pdf"), plot = scatter_after)

####Step 4. Count the remaining cells and patients and save the QC object.
print(table(sce.filt$tissue, useNA = "ifany"))

patient_id <- trimws(as.character(sce.filt[[]][["patients"]]))
if (length(patient_id) != ncol(sce.filt)) {
  stop("找不到 patients 列，请用 colnames(sce.filt[[]]) 查看实际列名。")
}

has_id <- !is.na(patient_id) & nzchar(patient_id)
n_cells <- ncol(sce.filt)
n_patients <- length(unique(patient_id[has_id]))
n_missing <- sum(!has_id)

qc_counts <- data.frame(
  pre_QC_cells = ncol(sce),
  post_filter_cells = cells_after_filter,
  predicted_doublets_removed = cells_after_filter - n_cells,
  post_QC_cells = n_cells,
  post_QC_patients = n_patients,
  cells_missing_patient_ID = n_missing
)

print(qc_counts, row.names = FALSE)
write.csv(qc_counts, file.path(qc_dir, "post_QC_counts.csv"), row.names = FALSE)

# Generate an English figure caption if all retained cells have patient IDs.
if (n_missing == 0L) {
  cat(sprintf(
    "After quality control, %s cells from %d patients were retained for downstream analysis.\n",
    format(n_cells, big.mark = ",", scientific = FALSE),
    n_patients
  ))
} else {
  warning("有 ", n_missing, " 个保留细胞缺少患者编号，请核对后再报告患者总数。")
}

# Use the filtered object for subsequent analyses.
sce <- sce.filt
qsave(sce, file.path(qc_dir, "1_scRNA_qc.qs"))

# Step 5. Renormalize the data and calculate cell cycle scores.
sce <- NormalizeData(sce, normalization.method = "LogNormalize", scale.factor = 10000)
sce <- FindVariableFeatures(sce, selection.method = "vst", nfeatures = 2000)
hvg <- VariableFeatures(sce)

cc <- Seurat::cc.genes.updated.2019
s_genes <- intersect(cc$s.genes, rownames(sce))
g2m_genes <- intersect(cc$g2m.genes, rownames(sce))
if (min(length(s_genes), length(g2m_genes)) < 5L) {
  stop("匹配到的细胞周期基因太少，请检查 RNA 基因名。")
}
sce <- CellCycleScoring(sce, s.features = s_genes, g2m.features = g2m_genes,
                        set.ident = FALSE, ctrl = 10L, seed = 42L)
print(table(sce$Phase))

n_pcs <- min(50L, length(hvg) - 1L, ncol(sce) - 1L)
if (n_pcs < 2L) stop("无法计算至少两个 PCA 主成分。")
phase_colors <- c(G1 = "#4D779D", S = "#D39B32", G2M = "#A24568")
embedding_theme <- theme_classic() +
  theme_dr(xlength = 0.22, ylength = 0.22,
           arrow = grid::arrow(length = grid::unit(0.15, "inches"), type = "closed")) +
  theme(panel.grid = element_blank())

# Run PCA before regression and keep the original output filename, 02.rawpca.pdf.
sce <- ScaleData(sce, features = hvg)
sce <- Seurat::RunPCA(sce, features = hvg, npcs = n_pcs, seed.use = 42L)
pc_before <- Embeddings(sce, "pca")
p_raw <- DimPlot(sce, reduction = "pca", raster = TRUE) + embedding_theme
ggsave(file.path(harmony_dir, "02.rawpca.pdf"), p_raw, width = 7.5, height = 5.5)
p_before <- DimPlot(sce, reduction = "pca", group.by = "Phase", cols = phase_colors,
                    raster = TRUE, shuffle = TRUE, seed = 42L) +
  ggtitle("Before cell-cycle regression")

# Regress out the continuous S.Score and G2M.Score values and rerun PCA using the same cells and highly variable genes.
sce <- ScaleData(sce, features = hvg, vars.to.regress = c("S.Score", "G2M.Score"))
sce <- Seurat::RunPCA(sce, features = hvg, npcs = n_pcs, seed.use = 42L)
pc_after <- Embeddings(sce, "pca")
p_after <- DimPlot(sce, reduction = "pca", group.by = "Phase", cols = phase_colors,
                   raster = TRUE, shuffle = TRUE, seed = 42L) +
  ggtitle("After cell-cycle regression")
p_cycle <- p_before + p_after + plot_layout(guides = "collect")
ggsave(file.path(harmony_dir, "03_CellCycle_PCA_before_after.pdf"), p_cycle,
       width = 11.5, height = 5.2)

# Measure the correlation of each principal component with the cell cycle scores before and after regression.
pc_for_plot <- seq_len(min(30L, ncol(pc_before), ncol(pc_after)))
phase_scores <- as.matrix(sce[[]][, c("S.Score", "G2M.Score"), drop = FALSE])
pc_correlation <- function(embedding, stage) {
  rho <- stats::cor(embedding[, pc_for_plot, drop = FALSE],
                    phase_scores[rownames(embedding), , drop = FALSE], method = "spearman")
  data.frame(stage = stage, PC = rep(pc_for_plot, 2L),
             score = rep(c("S score", "G2/M score"), each = length(pc_for_plot)),
             rho = as.vector(rho))
}
pc_cor <- rbind(pc_correlation(pc_before, "Before regression"),
                pc_correlation(pc_after, "After regression"))
pc_cor$stage <- factor(pc_cor$stage, levels = c("Before regression", "After regression"))
write.csv(pc_cor, file.path(harmony_dir, "CellCycle_PC_correlations.csv"), row.names = FALSE)
p_cor <- ggplot(pc_cor, aes(PC, score, fill = abs(rho))) + geom_tile(colour = "white") +
  facet_grid(stage ~ .) +
  scale_fill_gradient(low = "#FAF9F7", high = "#723D6B", limits = c(0, 1),
                      name = "Absolute\nSpearman rho", na.value = "grey80") +
  labs(title = "Cell-cycle scores and principal components", x = "Principal component", y = NULL) +
  theme_minimal() + theme(panel.grid = element_blank(), strip.text.y = element_text(angle = 0))
ggsave(file.path(harmony_dir, "03_CellCycle_PC_correlations.pdf"), p_cor,
       width = 11.5, height = 4.5)

# Step 4. Run Harmony, t-SNE, UMAP and clustering at the original resolutions ----
PC <- min(30L, ncol(Embeddings(sce, "pca")))
dims_use <- seq_len(PC)
seuratObj <- sce
reduction_use <- "pca"
if (length(unique(sce$orig.ident)) > 1L) {
  set.seed(42L)
  seuratObj <- harmony::RunHarmony(sce, group.by.vars = "orig.ident", dims.use = dims_use)
  reduction_use <- "harmony"
}

# Save the original dimensionality reduction plots. For a single sample, use the corrected PCA directly.
if (reduction_use == "harmony") {
  p_harmony <- DimPlot(seuratObj, reduction = "harmony", raster = TRUE) + embedding_theme
  ggsave(file.path(harmony_dir, "03.harmony.pdf"), p_harmony, width = 7.5, height = 5.5)
}
seuratObj <- Seurat::RunTSNE(seuratObj, dims = dims_use, reduction = reduction_use,
                             seed.use = 42L, perplexity = min(30L, (ncol(seuratObj) - 2L) %/% 3L))
seuratObj <- RunUMAP(seuratObj, dims = dims_use, reduction = reduction_use,
                     seed.use = 42L, n.neighbors = min(30L, ncol(seuratObj) - 1L))
p_tsne <- DimPlot(seuratObj, reduction = "tsne", raster = TRUE) + embedding_theme
p_umap <- DimPlot(seuratObj, reduction = "umap", raster = TRUE) + embedding_theme
ggsave(file.path(harmony_dir, "03.tsne_harmony.pdf"), p_tsne, width = 7.5, height = 5.5)
ggsave(file.path(harmony_dir, "03.umap_harmony.pdf"), p_umap, width = 7.5, height = 5.5)
qs::qsave(seuratObj, file.path(harmony_dir, "sce_harmony.qs"))

p_elbow <- ElbowPlot(seuratObj, ndims = ncol(Embeddings(seuratObj, "pca")), reduction = "pca")
ggsave(file.path(harmony_dir, "04.ElbowPlot.pdf"), p_elbow, width = 7, height = 4.5)

sce.all <- FindNeighbors(seuratObj, dims = dims_use, reduction = reduction_use,
                         k.param = min(20L, ncol(seuratObj) - 1L))
for (res in c(0.1, 0.2, 0.3, 0.4, 0.5, 0.8, 1)) {
  sce.all <- FindClusters(sce.all, resolution = res, algorithm = 1, random.seed = 42L)
}
cluster_meta <- sce.all[[]]
print(lapply(cluster_meta[, grepl("^RNA_snn_res\\.", names(cluster_meta)), drop = FALSE], table))

resolution_plot <- function(res) {
  DimPlot(sce.all, reduction = "umap", group.by = paste0("RNA_snn_res.", res),
          raster = TRUE) + ggtitle(paste("Louvain", res))
}
p_low <- wrap_plots(lapply(c(0.1, 0.2, 0.3), resolution_plot), ncol = 3)
p_high <- wrap_plots(lapply(c(0.5, 0.8, 1), resolution_plot), ncol = 3)
ggsave(file.path(harmony_dir, "Dimplot_diff_resolution_low_umap.pdf"), p_low, width = 14, height = 5.5)
ggsave(file.path(harmony_dir, "Dimplot_diff_resolution_high_umap.pdf"), p_high, width = 14, height = 5.5)
p_tree <- clustree::clustree(cluster_meta, prefix = "RNA_snn_res.")
ggsave(file.path(harmony_dir, "04.clustertree.pdf"), p_tree, width = 12, height = 10)

# Use clusters at resolution 0.8 for subsequent annotation, as in the original script.
sel.clust <- "RNA_snn_res.0.8"
sce.all <- SetIdent(sce.all, value = sel.clust)
sce.all$seurat_clusters <- Idents(sce.all)
print(table(Idents(sce.all)))
saveRDS(sce.all, file.path(harmony_dir, "sce.all_int.rds"))

p_cluster_umap <- DimPlot(sce.all, reduction = "umap", label = TRUE, label.size = 3.5,
                          raster = TRUE) + embedding_theme
p_cluster_tsne <- DimPlot(sce.all, reduction = "tsne", label = TRUE, label.size = 3.5,
                          raster = TRUE) + embedding_theme
ggsave(file.path(harmony_dir, "05-cluster.UMAP.pdf"), p_cluster_umap, width = 8, height = 7)
ggsave(file.path(harmony_dir, "05-cluster.TSNE.pdf"), p_cluster_tsne, width = 7, height = 5.5)

# Step 5. Inspect the new clusters, run SingleR and plot marker expression ----
sce.all <- readRDS(file.path(harmony_dir, "sce.all_int.rds"))
sel.clust <- "RNA_snn_res.0.8"
sce.all <- SetIdent(sce.all, value = sel.clust)
cluster_id <- as.character(sce.all[[]][[sel.clust]])
print(table(Idents(sce.all)))

# The two original reference datasets are stored in the 3-cell directory.
bp_file <- file.path(cell_dir, "BlueprintEncode_bpe.se_human.RData")
hpca_file <- file.path(cell_dir, "HumanPrimaryCellAtlas_hpca.se_human.RData")
if (file.exists(bp_file) && file.exists(hpca_file) &&
    requireNamespace("SingleR", quietly = TRUE)) {
  refs <- new.env()
  load(bp_file, envir = refs)
  load(hpca_file, envir = refs)
  if (packageVersion("SeuratObject") >= "5.0.0") {
    log_expr <- SeuratObject::LayerData(sce.all, assay = "RNA", layer = "data")
  } else {
    log_expr <- GetAssayData(sce.all, assay = "RNA", slot = "data")
  }
  anno <- SingleR::SingleR(
    log_expr, ref = list(BP = refs$bpe.se, HPCA = refs$hpca.se),
    labels = list(refs$bpe.se$label.main, refs$hpca.se$label.main),
    clusters = cluster_id[match(colnames(log_expr), colnames(sce.all))]
  )
  sce.all$singleR_label <- anno$labels[match(cluster_id, rownames(anno))]
  rm(log_expr)
  p_sr_umap <- DimPlot(sce.all, reduction = "umap", group.by = "singleR_label",
                       label = TRUE, label.box = TRUE, raster = TRUE) + embedding_theme
  p_sr_tsne <- DimPlot(sce.all, reduction = "tsne", group.by = "singleR_label",
                       label = TRUE, label.box = TRUE, raster = TRUE) + embedding_theme
  ggsave(file.path(cell_dir, "singR_markers_umap.pdf"), p_sr_umap, width = 18, height = 14)
  ggsave(file.path(cell_dir, "singR_markers_tsne.pdf"), p_sr_tsne, width = 18, height = 14)
  saveRDS(sce.all, file.path(cell_dir, "sce.celltype.rds"))
} else {
  message("SingleR 参考文件或 SingleR 包缺失，继续生成原有 marker 图。")
}

# Keep the original marker list below.
genes_to_check <- list(
  B_cell=c("CD79A", "CD19","MS4A1"),
  Plasma=c("MZB1", "IGHG1","JCHAIN"),
  Endo=c('PECAM1', 'CLDN5', 'CDH5', 'FLT1'),  #Endothelial cells
  Epi=c('ALB','EPCAM',"SERPINA1","HNF4A"),
  # myeloid=c('CD68',"CD163",'CD14','LYZ','S100A9'),
  T_NK=c("CD3D","CD3E","GNLY","NKG7"),
  Mac=c('CD68',"CD163" ,"ITGAX"),
  Mono=c('CD14','LYZ', 'S100A9'),
  #CD4T=c("CD3D","CD3E","CD4","TRAC"),
  #CD8T=c("CD8A","CD8B","GZMK"),
  #NK=c("GNLY","NKG7"),
  DC=c("C1orf54","LGALS2","CD1C","XCR1"),
  Fib=c("COL1A2","DCN","COL3A1","COL6A1","ACTA2")
)

genes_in_rna <- rownames(sce.all[["RNA"]])
plot_markers <- lapply(genes_to_check, intersect, y = genes_in_rna)
plot_markers <- plot_markers[lengths(plot_markers) > 0L]
if (!length(plot_markers)) stop("原 marker 列表中没有基因匹配到 RNA assay。")
p_markers <- DotPlot(sce.all, features = plot_markers, assay = "RNA") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1.2, vjust = 1.1, size = 8))
p_marker_tsne <- DimPlot(sce.all, reduction = "tsne", group.by = sel.clust,
                         label = TRUE, label.box = TRUE, raster = TRUE) + embedding_theme
p_marker_umap <- DimPlot(sce.all, reduction = "umap", group.by = sel.clust,
                         label = TRUE, label.box = TRUE, raster = TRUE) + embedding_theme
ggsave(file.path(cell_dir, "markers_tsne_umap.pdf"),
       p_markers + p_marker_tsne + p_marker_umap, width = 20, height = 8)

# Plot the tissue distribution directly from the newly clustered object.
p_tissue <- DimPlot(sce.all, reduction = "umap", group.by = "tissue", raster = TRUE,
                    cols = c("#E15759", "#388BC0", "#F0C0BD", "#FB6264",
                             "#4E9C99", "#70C055", "#E98A27", "#FEBC28")) + embedding_theme
ggsave(file.path(cell_dir, "Figure 1E_tissue.pdf"), p_tissue, width = 8, height = 6)

# Step 6. Manually annotate the new clusters and plot cell types ----
# Use the marker plots from step 5 to fill in the celltype column in 3-cell/celltype_mapping.csv.
# After confirming the cluster IDs and labels, set the next line to TRUE and rerun this section.
apply_manual_celltype <- FALSE
mapping_file <- file.path(cell_dir, "celltype_mapping.csv")
if (!file.exists(mapping_file)) {
  new_clusters <- levels(Idents(sce.all))
  mapping <- data.frame(ClusterID = new_clusters, celltype = "")
  if ("singleR_label" %in% names(sce.all[[]])) {
    mapping$SingleR <- sce.all$singleR_label[match(new_clusters, cluster_id)]
  }
  write.csv(mapping, mapping_file, row.names = FALSE)
}

# The original cluster labels are for reference only. Recheck them against the new plots after doublet removal and cell cycle regression.
celltype=data.frame(ClusterID=0:29,
                    celltype=0:29)
celltype[celltype$ClusterID %in% c("1","2",'4',"5","10","16","23","28"),2]='T/NK cell'
celltype[celltype$ClusterID %in% c("3","8","15","17","18",'17',"19",'20',"21","22","26"),2]='Epithelial'
celltype[celltype$ClusterID %in% c("0","24","25"),2]='Macrophage'
celltype[celltype$ClusterID %in% c("6"),2]='Monocyte'
celltype[celltype$ClusterID %in% c("11"),2]='DC'
celltype[celltype$ClusterID %in% c( "7","12","27"),2]='Endothelial cell'
celltype[celltype$ClusterID %in% c( '13'),2]='B cell'
celltype[celltype$ClusterID %in% c( '9'),2]='Fibroblast'
celltype[celltype$ClusterID %in% c( '14',"29"),2]='Plasma'
head(celltype)
celltype
table(celltype$celltype)
sce.all@meta.data$celltype = "NA"

for(i in 1:nrow(celltype)){
  sce.all@meta.data[which(sce.all@meta.data$RNA_snn_res.0.8 == celltype$ClusterID[i]),'celltype'] <- celltype$celltype[i]}
table(sce.all@meta.data$celltype)
sce.all<- subset(sce.all, subset = celltype != "None")
#Assign the desired color to each cell type.
mycolors <- c("B cell" = "#a6cee3", "T/NK cell" = "#1f78b4",
              "Endothelial cell" = "#b2df8a", "Fibroblast" = "#33a02c",
              "Epithelial" = "#ff7f00", "Macrophage" = "#fdbf6f",
              "Monocyte" = "#fb9a99", "DC" = "#e31a1c", "Plasma" ="#6a3c9a")

DimPlot(sce.all, reduction = "umap",raster=FALSE,group.by = 'celltype',cols = mycolors,label = T,repel = T,pt.size = 0.01)+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
ggsave('UMAP.pdf',width = 8,height = 8)
DimPlot(sce.all, reduction = "tsne",raster=FALSE,group.by = 'celltype',cols = mycolors,label = T,repel = T,pt.size = 0.01)+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
ggsave('TSNE.pdf',width = 8,height = 8)

qsave(sce.all,"sce.celltype.qs")



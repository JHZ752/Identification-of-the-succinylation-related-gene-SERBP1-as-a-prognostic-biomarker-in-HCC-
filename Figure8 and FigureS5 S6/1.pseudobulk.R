
rm(list = ls())       # Clear the workspace.
gc()  # Run garbage collection to free memory.
library(Seurat)
library(SCP)
library(qs)
library(ggplot2)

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


# 1. Check patient pairing.
groups <- c("SUlowmc", "SUhighmc")
min_cells <- 1L  # Minimum number of cells per group for each patient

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

# 2. Sum raw RNA counts by patient and group.
pb_sce <- subset(sce, cells = rownames(meta))
pb_id <- setNames(paste(meta$patients, meta$Group, sep = "-"), rownames(meta))
pb_sce$pb_id <- pb_id[colnames(pb_sce)]

# In Seurat v5, join the RNA count layers first if they are split by sample.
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
# In Seurat v4, specify counts explicitly.
if ("slot" %in% names(formals(Seurat::AggregateExpression))) {
  aggregate_args$slot <- "counts"
}
pb_counts <- as.matrix(do.call(Seurat::AggregateExpression, aggregate_args)$RNA)

# 3. Align the sample metadata and fit the paired model.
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

# If every gene has at least one zero count, use poscounts to estimate size factors.
sf_type <- if (any(rowSums(pb_counts == 0) == 0)) "ratio" else "poscounts"
dds <- DESeq2::DESeq(dds, sfType = sf_type)

# 4. Export the results for SUhighmc versus SUlowmc.
deg_pb <- as.data.frame(DESeq2::results(
  dds,
  contrast = c("Group", "SUhighmc", "SUlowmc"),
  alpha = 0.05
))
deg_pb <- deg_pb[order(deg_pb$padj), , drop = FALSE]
write.csv(deg_pb, "SUhighmc_vs_SUlowmc_pseudobulk_DESeq2.csv")

ann_path <- "wgEncodeGencodeAttrsV49.txt.gz"
# Column 2 contains gene names and column 3 contains gene types.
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
write.csv(deg_coding, "SUhighmc_deg.csv")

# Select significant protein-coding DEGs.
deg_sig <- subset(
  deg_coding,
  !is.na(log2FoldChange) &
    !is.na(padj) &
    abs(log2FoldChange) > 0.25 &
    padj < 0.05
)

# Add gene symbols as the first column.
deg_sig$gene <- rownames(deg_sig)

deg_sig <- deg_sig[, c(
  "gene",
  setdiff(colnames(deg_sig), "gene")
)]

# Export significant DEGs.
write.csv(
  deg_sig,
  "SUhighmc_vs_SUlowmc_pseudobulk_sig.csv",
  row.names = FALSE
)
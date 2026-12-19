rm(list = ls())

library(GSVA)
library(GSEABase)
library(limma)

# ============================================================
# 1. Load the preprocessed TCGA-LIHC tumor expression matrix
# ============================================================

input_dir <- getwd()
tcga_dir <- Sys.getenv("BULK_OUT", unset = file.path(input_dir, "processed", "TCGA_TPM"))
load(file.path(tcga_dir, "lihc_T_tpm.RData"))

# Rows represent gene symbols and columns represent the 368 tumor samples.
expr_mat <- as.matrix(exp_lihc_T)
storage.mode(expr_mat) <- "numeric"

# Check for duplicate sample IDs.
if (anyDuplicated(colnames(expr_mat))) {
  stop("表达矩阵中存在重复的样本名。")
}

# ============================================================
# 2. Calculate Succinylation ssGSEA scores
# ============================================================

mcd_gene_sets <- getGmt("Succinylation.gmt")

if (packageVersion("GSVA") >= "1.50.0") {
  mcd_param <- ssgseaParam(
    exprData = expr_mat,
    geneSets = mcd_gene_sets,
    minSize = 1,
    maxSize = Inf,
    normalize = TRUE
  )
  
  mcd_score <- gsva(mcd_param, verbose = TRUE)
} else {
  mcd_score <- gsva(
    expr = expr_mat,
    gset.idx.list = mcd_gene_sets,
    method = "ssgsea",
    min.sz = 1,
    max.sz = Inf,
    verbose = TRUE
  )
}

# ============================================================
# 3. Scale the scores for each gene set to the interval [0, 1]
# ============================================================

normalize_01 <- function(x) {
  x_range <- range(x, na.rm = TRUE)
  
  if (!all(is.finite(x_range)) || diff(x_range) == 0) {
    return(rep(0, length(x)))
  }
  
  (x - x_range[1]) / diff(x_range)
}

mcd_score_norm <- t(apply(mcd_score, 1, normalize_01))

# Export the scores with gene sets in rows and samples in columns.
write.table(
  mcd_score_norm,
  file = "Succinylation_ssGSEA_score.txt",
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# ============================================================
# 4. Group samples by the median Succinylation score
# ============================================================

# Check that the gene set names include Succinylation.
if (!"Succinylation" %in% rownames(mcd_score_norm)) {
  stop(
    paste0(
      "Succinylation.gmt 中未找到名称为 Succinylation 的基因集。当前基因集名称为：",
      paste(rownames(mcd_score_norm), collapse = ", ")
    )
  )
}

result <- data.frame(
  Samples = colnames(mcd_score_norm),
  Succinylation = as.numeric(mcd_score_norm["Succinylation", ]),
  stringsAsFactors = FALSE
)

med <- median(result$Succinylation, na.rm = TRUE)

# Assign samples with scores equal to the median to the High group.
result$group <- ifelse(result$Succinylation >= med, "High", "Low")
result$group <- factor(result$group, levels = c("Low", "High"))

write.table(
  result,
  file = "Succinylation_group.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Succinylation 中位数：", med, "\n")
print(table(result$group, useNA = "ifany"))

# ============================================================
# 5. Run ssGSEA using the Hallmark gene sets
# ============================================================

hall <- getGmt(
  "h.all.v2026.1.Hs.symbols.gmt",
  geneIdType = SymbolIdentifier()
)

if (packageVersion("GSVA") >= "1.50.0") {
  hall_param <- ssgseaParam(
    exprData = expr_mat,
    geneSets = hall,
    minSize = 10,
    maxSize = 500,
    normalize = TRUE
  )
  
  hall_score <- gsva(hall_param, verbose = TRUE)
} else {
  hall_score <- gsva(
    expr = expr_mat,
    gset.idx.list = hall,
    method = "ssgsea",
    min.sz = 10,
    max.sz = 500,
    verbose = TRUE
  )
}

# ============================================================
# 6. Align Hallmark scores with the Succinylation groups
# ============================================================

common_samples <- intersect(result$Samples, colnames(hall_score))

if (length(common_samples) == 0) {
  stop("Hallmark 得分矩阵与 Succinylation 分组表之间没有共同样本。")
}

# Match the group labels to the column order of the aligned Hallmark score matrix.
hall_score <- hall_score[, common_samples, drop = FALSE]
sample_index <- match(common_samples, result$Samples)
group_aligned <- result$group[sample_index]

if (anyNA(group_aligned)) {
  stop("样本分组对齐失败，请检查样本名称。")
}

cat("用于差异分析的样本数：", length(common_samples), "\n")
print(table(group_aligned))

# ============================================================
# 7. Compare Hallmark pathway scores between the High and Low groups using limma
# ============================================================

limma_DEG <- function(exp_mat, group, high_label = "High",
                      low_label = "Low") {
  group <- factor(group, levels = c(low_label, high_label))
  
  if (anyNA(group)) {
    stop("group 中存在无法识别的分组。")
  }
  
  if (sum(group == high_label) < 2 || sum(group == low_label) < 2) {
    stop("High 组和 Low 组都至少需要两个样本。")
  }
  
  design <- model.matrix(~ 0 + group)
  colnames(design) <- levels(group)
  
  contrast_matrix <- makeContrasts(
    High_vs_Low = High - Low,
    levels = design
  )
  
  fit <- lmFit(exp_mat, design)
  fit <- contrasts.fit(fit, contrast_matrix)
  fit <- eBayes(fit)
  
  topTable(
    fit,
    coef = "High_vs_Low",
    number = Inf,
    adjust.method = "BH",
    sort.by = "P"
  )
}

Diff <- limma_DEG(
  exp_mat = hall_score,
  group = group_aligned,
  high_label = "High",
  low_label = "Low"
)

# Add the pathway names.
Diff$Pathway <- rownames(Diff)
Diff <- Diff[, c("Pathway", setdiff(colnames(Diff), "Pathway"))]

write.table(
  Diff,
  file = "Hallmark_High_vs_Low_limma.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Identify pathways with an adjusted p-value below 0.05.
significant_diff <- subset(Diff, adj.P.Val < 0.05)

cat("FDR < 0.05 的差异通路数量：", nrow(significant_diff), "\n")

library(ComplexHeatmap)
library(circlize)
library(grid)

# ============================================================
# 1. Prepare the differential analysis results for the heatmap
#    Diff contains the limma results, including Pathway, logFC and adj.P.Val.
#    hall_score contains ssGSEA scores with pathways in rows and samples in columns.
#    result contains the Samples and group columns.
# ============================================================

# Use pathways with an adjusted p-value below 1 for heatmap selection.
sig <- Diff[Diff$adj.P.Val < 1, ]

# Group pathways by the sign of the log fold change.
sig$Direction <- ifelse(sig$logFC > 0, "High_up", "Low_up")

# Select up to 40 pathways per direction, ranked by the magnitude of logFC.
top_n <- 40
high_up <- sig[sig$Direction == "High_up", ]
low_up  <- sig[sig$Direction == "Low_up", ]

high_up <- high_up[order(-high_up$logFC), ]
low_up  <- low_up[order(low_up$logFC), ]   # Place the most negative values first.

high_use <- head(high_up$Pathway, top_n)
low_use  <- head(low_up$Pathway, top_n)

use_pathways <- c(high_use, low_use)

# Keep only pathways present in the Hallmark score matrix.
use_pathways <- use_pathways[use_pathways %in% rownames(hall_score)]

# ============================================================
# 2. Align samples and sort them by group
# ============================================================

common_samples <- intersect(result$Samples, colnames(hall_score))
mat <- hall_score[use_pathways, common_samples, drop = FALSE]

sample_index <- match(common_samples, result$Samples)
group2 <- result$group[sample_index]

# Order samples from Low to High.
sample_order <- order(group2)
mat <- mat[, sample_order, drop = FALSE]
group2 <- group2[sample_order]

# ============================================================
# 3. Standardize each row to compare patterns across pathways
# ============================================================

mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0
rownames(mat_z) <- gsub("^HALLMARK_", "", rownames(mat_z))
# ============================================================
# 4. Prepare directional row annotations for optional heatmap splitting
# ============================================================

row_anno <- ifelse(rownames(mat_z) %in% high_use, "High_up", "Low_up")
row_anno <- factor(row_anno, levels = c("High_up", "Low_up"))

# ============================================================
# 5. Define the group and heatmap colors
# ============================================================

group_col <- c("Low" = "#4DBBD5", "High" = "#E64B35")

ha <- HeatmapAnnotation(
  Group = group2,
  col = list(Group = group_col),
  annotation_height = unit(4, "mm")
)

col_fun <- colorRamp2(
  c(-2, 0, 2),
  c("#4DBBD5", "white", "#E64B35")
)

# ============================================================
# 6. Draw the heatmap
#    Enable row_split to separate pathways with higher scores in each group.
#    When rows are split, cluster_row_slices controls clustering of the slice means.
# ============================================================

pdf("Succinylation_Grouped_Heatmap.pdf", width = 9, height = 13)

Heatmap(
  mat_z,
  name = "ssGSEA",
  col = col_fun,
  top_annotation = ha,
  # row_split = row_anno,
  cluster_rows = TRUE,
  cluster_row_slices = TRUE,
  cluster_columns = FALSE,
  show_column_names = FALSE,
  show_row_names = TRUE,
  row_names_gp = gpar(fontsize = 9),
  column_title = NULL,
  row_title = NULL,
  heatmap_legend_param = list(title = "ssGSEA Score")
)

dev.off()



hall<-as.data.frame(t(hall_score))
row.names(result)<-result$Samples
hall_Succinylation<-cbind(hall,result)
colnames(hall_Succinylation)
hall_Succinylation$Samples<-NULL
hall_Succinylation$group<-NULL

library(ggplot2)
library(ggExtra)

# Identify the Hallmark pathway columns.
pathway_cols <- grep("^HALLMARK_", colnames(hall_Succinylation), value = TRUE)

# Correlate all pathway scores with Succinylation scores and adjust for multiple testing.
cor_result <- do.call(rbind, lapply(pathway_cols, function(yvar) {
  
  df <- data.frame(
    Succinylation = as.numeric(hall_Succinylation$Succinylation),
    Y = as.numeric(hall_Succinylation[[yvar]])
  )
  
  df <- df[complete.cases(df), ]
  
  # Skip the test if fewer than three samples remain or either variable is constant.
  if (nrow(df) < 3 || length(unique(df$Succinylation)) < 2 || length(unique(df$Y)) < 2) {
    return(data.frame(
      Pathway = yvar,
      Spearman_r = NA,
      P_value = NA
    ))
  }
  
  cor_test <- cor.test(df$Succinylation, df$Y, method = "spearman", exact = FALSE)
  
  data.frame(
    Pathway = yvar,
    Spearman_r = unname(cor_test$estimate),
    P_value = cor_test$p.value
  )
}))

# Adjust p-values using the Benjamini-Hochberg procedure.
cor_result$FDR <- p.adjust(cor_result$P_value, method = "BH")

# Sort by decreasing correlation coefficient.
cor_result <- cor_result[order(cor_result$Spearman_r, decreasing = TRUE), ]

# Display the results.
print(cor_result)

# Export the correlation statistics.
write.csv(
  cor_result,
  file = "Succinylation_Hallmark_correlation_results.csv",
  row.names = FALSE
)

library(ggplot2)
library(ggExtra)
library(grid)

# Select Hallmark pathways to plot.
selected_pathways <- c(
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_DNA_REPAIR",
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY")

# Check whether the selected pathways are present in the data.
missing_pathways <- setdiff(selected_pathways, colnames(hall_Succinylation))

if (length(missing_pathways) > 0) {
  warning(
    "以下通路不存在，已跳过：",
    paste(missing_pathways, collapse = ", ")
  )
}

selected_pathways <- intersect(selected_pathways, colnames(hall_Succinylation))

# Calculate Spearman correlations with Succinylation scores for the selected pathways.
cor_result <- do.call(rbind, lapply(selected_pathways, function(yvar) {
  
  df <- data.frame(
    Succinylation = as.numeric(hall_Succinylation$Succinylation),
    Y = as.numeric(hall_Succinylation[[yvar]])
  )
  
  df <- df[complete.cases(df), ]
  
  if (nrow(df) < 3 ||
      length(unique(df$Succinylation)) < 2 ||
      length(unique(df$Y)) < 2) {
    
    return(data.frame(
      Pathway = yvar,
      Spearman_r = NA_real_,
      P_value = NA_real_
    ))
  }
  
  cor_test <- cor.test(
    df$Succinylation,
    df$Y,
    method = "spearman",
    exact = FALSE
  )
  
  data.frame(
    Pathway = yvar,
    Spearman_r = unname(cor_test$estimate),
    P_value = cor_test$p.value
  )
}))

# Adjust p-values across the selected pathways only.
cor_result$FDR <- p.adjust(cor_result$P_value, method = "BH")

print(cor_result)

# Define the correlation plotting function.
plot_Succinylation_pathway_corr <- function(data, yvar, cor_result) {
  
  df <- data.frame(
    Succinylation = as.numeric(data$Succinylation),
    Y = as.numeric(data[[yvar]])
  )
  
  df <- df[complete.cases(df), ]
  
  if (nrow(df) < 3 ||
      length(unique(df$Succinylation)) < 2 ||
      length(unique(df$Y)) < 2) {
    return(NULL)
  }
  
  result_row <- cor_result[cor_result$Pathway == yvar, ]
  
  pathway_name <- gsub("^HALLMARK_", "", yvar)
  pathway_name <- gsub("_", " ", pathway_name)
  
  p <- ggplot(df, aes(x = Succinylation, y = Y)) +
    geom_point(color = "#E64B35", size = 2, alpha = 0.85) +
    geom_smooth(
      method = "lm",
      se = TRUE,
      color = "black",
      linewidth = 0.8
    ) +
    theme_classic(base_size = 14) +
    theme(
      panel.border = element_rect(
        color = "black",
        fill = NA,
        linewidth = 1
      ),
      plot.title = element_text(
        hjust = 0.5,
        face = "bold",
        size = 12
      )
    ) +
    labs(
      title = paste0("Succinylation vs ", pathway_name),
      x = "Succinylation",
      y = pathway_name
    ) +
    annotate(
      "text",
      x = Inf,
      y = Inf,
      label = paste0(
        "Spearman r = ", round(result_row$Spearman_r, 3),
        "\nP = ", signif(result_row$P_value, 3),
        "\nFDR = ", signif(result_row$FDR, 3)
      ),
      hjust = 1.1,
      vjust = 1.2,
      size = 4,
      fontface = "bold"
    )
  
  ggExtra::ggMarginal(
    p,
    type = "density",
    fill = "#2C7BB6",
    alpha = 0.6
  )
}

# Export each selected pathway on a separate PDF page.
pdf(
  file = "Succinylation_vs_selected_Hallmark_pathways.pdf",
  width = 6,
  height = 6,
  onefile = TRUE
)

for (pathway in selected_pathways) {
  
  p <- plot_Succinylation_pathway_corr(
    data = hall_Succinylation,
    yvar = pathway,
    cor_result = cor_result
  )
  
  if (!is.null(p)) {
    grid::grid.newpage()
    print(p)
  }
}

dev.off()


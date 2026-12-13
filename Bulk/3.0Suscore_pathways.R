rm(list = ls())

library(GSVA)
library(GSEABase)
library(limma)

# ============================================================
# 1. 读取表达矩阵
# ============================================================

load("LIHC_tumor_tpm.Rdata")

# 行名为基因名，列名为样本名
expr_mat <- as.matrix(lihc_tumor)
storage.mode(expr_mat) <- "numeric"

# 检查样本名是否重复
if (anyDuplicated(colnames(expr_mat))) {
  stop("表达矩阵中存在重复的样本名。")
}

# 如果输入是 TPM，推荐进行 log2(TPM + 1) 转换
# 如果 lihc_tumor 已经是 log2 转换后的数据，请删除这一行
expr_mat <- log2(expr_mat + 1)

# ============================================================
# 2. 计算 Succinylation ssGSEA 得分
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
# 3. 将每个基因集的得分归一化到 [0, 1]
# ============================================================

normalize_01 <- function(x) {
  x_range <- range(x, na.rm = TRUE)
  
  if (!all(is.finite(x_range)) || diff(x_range) == 0) {
    return(rep(0, length(x)))
  }
  
  (x - x_range[1]) / diff(x_range)
}

mcd_score_norm <- t(apply(mcd_score, 1, normalize_01))

# 写出：行为基因集，列为样本
write.table(
  mcd_score_norm,
  file = "Succinylation_ssGSEA_score.txt",
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

# ============================================================
# 4. 根据 Succinylation 得分的中位数分组
# ============================================================

# 检查 Succinylation 是否是基因集名称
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

# 等于中位数的样本划入 High 组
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
# 5. 使用 Hallmark 基因集进行 ssGSEA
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
# 6. 对齐 Hallmark 得分与 Succinylation 分组
# ============================================================

common_samples <- intersect(result$Samples, colnames(hall_score))

if (length(common_samples) == 0) {
  stop("Hallmark 得分矩阵与 Succinylation 分组表之间没有共同样本。")
}

# 以 Hallmark 得分矩阵中的样本顺序为准
hall_score <- hall_score[, common_samples, drop = FALSE]
sample_index <- match(common_samples, result$Samples)
group_aligned <- result$group[sample_index]

if (anyNA(group_aligned)) {
  stop("样本分组对齐失败，请检查样本名称。")
}

cat("用于差异分析的样本数：", length(common_samples), "\n")
print(table(group_aligned))

# ============================================================
# 7. 使用 limma 比较 High 与 Low 组的 Hallmark 通路得分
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

# 添加通路名称
Diff$Pathway <- rownames(Diff)
Diff <- Diff[, c("Pathway", setdiff(colnames(Diff), "Pathway"))]

write.table(
  Diff,
  file = "Hallmark_High_vs_Low_limma.txt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# 查看显著差异通路
significant_diff <- subset(Diff, adj.P.Val < 0.05)

cat("FDR < 0.05 的差异通路数量：", nrow(significant_diff), "\n")

library(ComplexHeatmap)
library(circlize)
library(grid)

# ============================================================
# 1. 准备差异结果
#    Diff: 你前面 limma 的结果，包含 Pathway / logFC / adj.P.Val
#    hall_score: ssGSEA 得分矩阵，行=通路，列=样本
#    result: 包含 Samples 和 group
# ============================================================

# 只保留显著通路
sig <- Diff[Diff$adj.P.Val < 1, ]

# 按 logFC 方向分组
sig$Direction <- ifelse(sig$logFC > 0, "High_up", "Low_up")

# 取前 20 个 High 上调 + 前 20 个 Low 上调
top_n <- 40
high_up <- sig[sig$Direction == "High_up", ]
low_up  <- sig[sig$Direction == "Low_up", ]

high_up <- high_up[order(-high_up$logFC), ]
low_up  <- low_up[order(low_up$logFC), ]   # 更负的排前面

high_use <- head(high_up$Pathway, top_n)
low_use  <- head(low_up$Pathway, top_n)

use_pathways <- c(high_use, low_use)

# 如果显著通路太少，就自动缩短
use_pathways <- use_pathways[use_pathways %in% rownames(hall_score)]

# ============================================================
# 2. 对齐样本，并按组排序
# ============================================================

common_samples <- intersect(result$Samples, colnames(hall_score))
mat <- hall_score[use_pathways, common_samples, drop = FALSE]

sample_index <- match(common_samples, result$Samples)
group2 <- result$group[sample_index]

# 样本按 Low -> High 排序
sample_order <- order(group2)
mat <- mat[, sample_order, drop = FALSE]
group2 <- group2[sample_order]

# ============================================================
# 3. 行标准化，让通路间更容易看出模式
# ============================================================

mat_z <- t(scale(t(mat)))
mat_z[is.na(mat_z)] <- 0
rownames(mat_z) <- gsub("^HALLMARK_", "", rownames(mat_z))
# ============================================================
# 4. 给行加方向注释，并按方向分块
# ============================================================

row_anno <- ifelse(rownames(mat_z) %in% high_use, "High_up", "Low_up")
row_anno <- factor(row_anno, levels = c("High_up", "Low_up"))

# ============================================================
# 5. 颜色设置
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
# 6. 画热图
#    row_split: 把 High 上调和 Low 上调分开
#    cluster_row_slices = TRUE: 每一块内部再聚类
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

# 需要分析的 Hallmark 通路列
pathway_cols <- grep("^HALLMARK_", colnames(hall_Succinylation), value = TRUE)

# 先计算所有通路与 Succinylation 的相关性，并进行多重检验校正
cor_result <- do.call(rbind, lapply(pathway_cols, function(yvar) {
  
  df <- data.frame(
    Succinylation = as.numeric(hall_Succinylation$Succinylation),
    Y = as.numeric(hall_Succinylation[[yvar]])
  )
  
  df <- df[complete.cases(df), ]
  
  # 样本数不足或变量没有变化时跳过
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

# FDR 校正
cor_result$FDR <- p.adjust(cor_result$P_value, method = "BH")

# 按相关系数排序
cor_result <- cor_result[order(cor_result$Spearman_r, decreasing = TRUE), ]

# 查看结果
print(cor_result)

# 导出相关性统计结果
write.csv(
  cor_result,
  file = "Succinylation_Hallmark_correlation_results.csv",
  row.names = FALSE
)

library(ggplot2)
library(ggExtra)
library(grid)

# 指定需要绘制的 Hallmark 通路
selected_pathways <- c(
  "HALLMARK_GLYCOLYSIS",
  "HALLMARK_DNA_REPAIR",
  "HALLMARK_UNFOLDED_PROTEIN_RESPONSE",
  "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY")

# 检查指定通路是否存在于数据中
missing_pathways <- setdiff(selected_pathways, colnames(hall_Succinylation))

if (length(missing_pathways) > 0) {
  warning(
    "以下通路不存在，已跳过：",
    paste(missing_pathways, collapse = ", ")
  )
}

selected_pathways <- intersect(selected_pathways, colnames(hall_Succinylation))

# 仅计算指定通路与 Succinylation 的 Spearman 相关性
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

# 仅在所选通路之间进行 FDR 校正
cor_result$FDR <- p.adjust(cor_result$P_value, method = "BH")

print(cor_result)

# 绘图函数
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

# 输出指定通路，每个通路单独一页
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


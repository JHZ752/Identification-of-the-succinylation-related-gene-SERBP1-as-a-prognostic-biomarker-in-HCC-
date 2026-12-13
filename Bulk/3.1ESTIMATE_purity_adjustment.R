# 本文件读取现有 Succinylation 分组，重算原 Hallmark 得分，
# 然后在同一批样本上并列输出校正前后的差异和相关性结果。
# 命令行也可按顺序指定项目目录、ESTIMATE RData 文件以及结果目录。

# 第 1 步. 设置输入与输出 ----
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
at_top_level <- sys.nframe() == 0L
invoked_directly <- at_top_level && !interactive()
args <- if (invoked_directly) commandArgs(trailingOnly = TRUE) else character()
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_path <- if (invoked_directly && length(script_arg)) {
  sub("^--file=", "", script_arg[[1L]])
} else if (!at_top_level) sys.frame(1L)$ofile else NULL

project_inputs <- c("LIHC_tumor_tpm.Rdata", "Succinylation_group.txt", "h.all.v2026.1.Hs.symbols.gmt")
find_project <- function(script_path) {
  project_name <- "5.单通路高低通路差异分析及相关性"
  script_dir <- if (length(script_path) && file.exists(script_path)) {
    dirname(normalizePath(script_path, winslash = "/", mustWork = TRUE))
  } else character()
  search_dirs <- unique(c(script_dir, getwd()))
  parent_dirs <- dirname(search_dirs)
  # RStudio Run can send the code to the console without a script path.
  known_project <- if (.Platform$OS.type == "windows") file.path("D:/桌面/HCC Succinylation", project_name)
  candidates <- unique(c(search_dirs, parent_dirs, file.path(c(search_dirs, parent_dirs), project_name), known_project))
  complete <- vapply(candidates, function(path) all(file.exists(file.path(path, project_inputs))), logical(1L))
  if (any(complete)) return(candidates[which(complete)[1L]])
  existing <- candidates[dir.exists(candidates)]
  # Report specific missing files when a recognizable project is incomplete.
  if (length(known_project) && known_project %in% existing) return(known_project)
  getwd()
}
project_dir <- if (length(args) >= 1L) args[[1L]] else find_project(script_path)
project_dir <- normalizePath(project_dir, winslash = "/", mustWork = TRUE)
estimate_file <- if (length(args) >= 2L) args[[2L]] else file.path(
  dirname(project_dir), "11.模型与TME", "构建模型用于免疫分析", "TME相关分析", "tcga.estimate.RData"
)
out_dir <- if (length(args) >= 3L) args[[3L]] else file.path(project_dir, "ESTIMATE_purity_adjusted")
inputs <- c(file.path(project_dir, project_inputs), estimate_file)
if (!all(file.exists(inputs))) stop("缺少输入文件：", paste(inputs[!file.exists(inputs)], collapse = ", "))
packages <- c("GSVA", "GSEABase", "limma", "ggplot2", "ComplexHeatmap", "circlize")
available <- vapply(packages, requireNamespace, logical(1), quietly = TRUE)
if (!all(available)) stop("缺少 R 包：", paste(packages[!available], collapse = ", "))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# 第 2 步. 按样本编号对齐表达、分组和项目已有的 IOBR/ESTIMATE 纯度 ----
expr_env <- new.env()
load(inputs[[1L]], envir = expr_env)
expr <- as.matrix(expr_env$lihc_tumor)
storage.mode(expr) <- "double"
groups <- read.delim(inputs[[2L]], check.names = FALSE, stringsAsFactors = FALSE)
purity_env <- new.env()
load(estimate_file, envir = purity_env)
purity <- as.data.frame(purity_env$tcga.estimate)
needed <- c("ID", "TumorPurity_estimate", "ESTIMATEScore_estimate",
            "ImmuneScore_estimate", "StromalScore_estimate")
if (!all(needed %in% names(purity))) stop("ESTIMATE 文件缺少所需列。")
if (!all(c("Samples", "Succinylation", "group") %in% names(groups))) {
  stop("原分组表需要 Samples、Succinylation、group 三列。")
}
if (is.null(rownames(expr)) || is.null(colnames(expr)) || anyDuplicated(rownames(expr)) ||
    anyDuplicated(colnames(expr)) || any(!is.finite(expr)) || any(expr < 0)) {
  stop("表达矩阵需要唯一的基因名和样本名，以及有限、非负的 TPM。")
}
if (anyDuplicated(groups$Samples) || !setequal(groups$Samples, colnames(expr))) {
  stop("分组表与 TPM 矩阵的样本无法一一对齐，请检查是否来自同一分析。")
}

samples <- groups[match(colnames(expr), groups$Samples), c("Samples", "Succinylation", "group")]
samples$group <- factor(samples$group, levels = c("Low", "High"))
if (anyNA(samples$group) || any(!is.finite(samples$Succinylation))) stop("原分组或评分含无效值。")
if (!all(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}[A-Z]$", samples$Samples))) {
  stop("预期输入为 TCGA 样本条形码，例如 TCGA-XX-XXXX-01A。")
}
samples$PatientID <- substr(samples$Samples, 1L, 12L)
samples$SampleType <- substr(samples$Samples, 14L, 15L)
primary <- samples$SampleType == "01"
if (anyDuplicated(samples$PatientID[primary]) || anyDuplicated(purity$ID)) {
  stop("原发肿瘤或纯度表中有重复患者编号，请先确认对应样本。")
}
idx <- match(samples$PatientID, purity$ID)
idx[!primary] <- NA_integer_
samples <- cbind(samples, purity[idx, setdiff(needed, "ID"), drop = FALSE])
samples$included <- primary & is.finite(samples$TumorPurity_estimate) &
  samples$TumorPurity_estimate >= 0 & samples$TumorPurity_estimate <= 1
samples$exclusion_reason <- ifelse(!primary, "Non-primary tumor sample",
                                   ifelse(samples$included, "", "No valid ESTIMATE purity match"))
write.csv(samples, file.path(out_dir, "ESTIMATE_sample_matching.csv"), row.names = FALSE)
meta <- samples[samples$included, , drop = FALSE]
cat("Matched", nrow(meta), "of", nrow(samples), "samples\n")
print(table(meta$group))
if (nrow(meta) < 4L || any(table(meta$group) < 2L) || sd(meta$TumorPurity_estimate) == 0 ||
    sd(meta$Succinylation) == 0) {
  stop("匹配后的样本数、纯度变异或 Succinylation 评分变异不足。")
}

# 第 3 步. 按原 prgTME26.ssGSEA.R 计算 Hallmark ssGSEA 得分 ----
hall <- GSEABase::getGmt(inputs[[3L]], geneIdType = GSEABase::SymbolIdentifier())
expr <- log2(expr + 1)
if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
  parameter <- GSVA::ssgseaParam(exprData = expr, geneSets = hall, minSize = 10L,
                                 maxSize = 500L, normalize = TRUE)
  hall_score <- GSVA::gsva(parameter, verbose = FALSE)
} else {
  hall_score <- GSVA::gsva(expr = expr, gset.idx.list = hall, method = "ssgsea",
                           min.sz = 10L, max.sz = 500L, ssgsea.norm = TRUE, verbose = FALSE)
}
scores <- hall_score[, meta$Samples, drop = FALSE]
stopifnot(identical(colnames(scores), meta$Samples), all(is.finite(scores)))

# 第 4 步. High vs Low 的 limma 模型，加连续纯度协变量 ----
design_raw <- model.matrix(~ group, data = meta)
design_adj <- model.matrix(~ group + TumorPurity_estimate, data = meta)
if (qr(design_adj)$rank < ncol(design_adj)) stop("纯度与分组完全共线，无法分开估计。")
fit_scores <- function(design) {
  fit <- limma::eBayes(limma::lmFit(scores, design))
  limma::topTable(fit, coef = "groupHigh", number = Inf, sort.by = "none", confint = TRUE)
}
raw <- fit_scores(design_raw)
adj <- fit_scores(design_adj)
stopifnot(identical(rownames(raw), rownames(adj)))
diff_results <- data.frame(
  Pathway = rownames(adj), N = nrow(meta),
  Unadjusted_difference = raw$logFC, Unadjusted_CI_L = raw$CI.L, Unadjusted_CI_R = raw$CI.R,
  Unadjusted_P = raw$P.Value, Unadjusted_FDR = raw$adj.P.Val,
  Adjusted_difference = adj$logFC, Adjusted_CI_L = adj$CI.L, Adjusted_CI_R = adj$CI.R,
  Adjusted_P = adj$P.Value, Adjusted_FDR = adj$adj.P.Val
)
diff_results <- diff_results[order(diff_results$Adjusted_FDR, diff_results$Adjusted_P), ]
write.csv(diff_results, file.path(out_dir, "Hallmark_High_vs_Low_ESTIMATE_comparison.csv"), row.names = FALSE)

# 第 5 步. Succinylation 与 Hallmark 的偏 Spearman，控制纯度 ----
# 使用平均秩处理并列值，再对两组秩分别去除纯度秩的线性影响。
rank_purity <- rank(meta$TumorPurity_estimate, ties.method = "average")
rank_design <- qr(cbind(1, rank_purity))
rank_succ <- rank(meta$Succinylation, ties.method = "average")
rank_pathway <- apply(scores, 1L, rank, ties.method = "average")
resid_succ <- qr.resid(rank_design, rank_succ)
resid_pathway <- qr.resid(rank_design, rank_pathway)
rho_adj <- drop(cor(resid_succ, resid_pathway))
df <- nrow(meta) - 3L  # 一个控制变量
partial_t <- rho_adj * sqrt(df / pmax(0, 1 - rho_adj^2))
raw_correlation <- vapply(seq_len(nrow(scores)), function(i) {
  if (sd(scores[i, ]) == 0) return(c(rho = NA_real_, p = NA_real_))
  fit <- suppressWarnings(cor.test(meta$Succinylation, scores[i, ], method = "spearman", exact = FALSE))
  c(rho = unname(fit$estimate), p = fit$p.value)
}, numeric(2))
cor_results <- data.frame(
  Pathway = rownames(scores), N = nrow(meta),
  Spearman_r = raw_correlation[1L, ], P_value = raw_correlation[2L, ],
  FDR = p.adjust(raw_correlation[2L, ], method = "BH"),
  Partial_Spearman_r = rho_adj, Partial_P_value = 2 * pt(abs(partial_t), df, lower.tail = FALSE)
)
cor_results$Partial_FDR <- p.adjust(cor_results$Partial_P_value, method = "BH")
cor_results <- cor_results[order(cor_results$Partial_FDR, cor_results$Partial_P_value), ]
write.csv(cor_results, file.path(out_dir, "Succinylation_Hallmark_ESTIMATE_partial_Spearman.csv"), row.names = FALSE)

purity_test <- cor.test(meta$Succinylation, meta$TumorPurity_estimate, method = "spearman", exact = FALSE)
purity_group_test <- wilcox.test(TumorPurity_estimate ~ group, data = meta, exact = FALSE)
# 图 A 与图 B 的两个纯度检验构成同一个 BH 校正组。
purity_q <- p.adjust(c(group = purity_group_test$p.value, score = purity_test$p.value), method = "BH")
analysis_summary <- data.frame(
  Input_samples = nrow(samples), Primary_tumor_samples = sum(primary), Matched_samples = nrow(meta),
  Nonprimary_samples_excluded = sum(!primary), Primary_samples_without_purity = sum(primary & !samples$included),
  Low = sum(meta$group == "Low"), High = sum(meta$group == "High"),
  Purity_median_Low = median(meta$TumorPurity_estimate[meta$group == "Low"]),
  Purity_median_High = median(meta$TumorPurity_estimate[meta$group == "High"]),
  Succinylation_purity_rho = unname(purity_test$estimate), Succinylation_purity_P = purity_test$p.value,
  Purity_group_Wilcoxon_P = purity_group_test$p.value, Purity_group_BH_P = unname(purity_q[["group"]]),
  Succinylation_purity_BH_P = unname(purity_q[["score"]]),
  Pathways_tested = nrow(scores), Differential_FDR_lt_0.05_before = sum(diff_results$Unadjusted_FDR < 0.05, na.rm = TRUE),
  Differential_FDR_lt_0.05_after = sum(diff_results$Adjusted_FDR < 0.05, na.rm = TRUE),
  Correlation_FDR_lt_0.05_before = sum(cor_results$FDR < 0.05, na.rm = TRUE),
  Correlation_FDR_lt_0.05_after = sum(cor_results$Partial_FDR < 0.05, na.rm = TRUE)
)
write.csv(analysis_summary, file.path(out_dir, "ESTIMATE_analysis_summary.csv"), row.names = FALSE)
print(analysis_summary, row.names = FALSE)

# 第 6 步. 每张图分别写入单页 PDF ----
library(ggplot2)
clean_labels <- function(x) gsub("_", " ", sub("^HALLMARK_", "", x))
fig_theme <- theme_classic(base_size = 11) + theme(plot.title = element_text(face = "bold"))
group_colours <- c(Low = "#40769F", High = "#B14C62")
purity_span <- diff(range(meta$TumorPurity_estimate))
bracket_y <- max(meta$TumorPurity_estimate) + 0.04 * purity_span
p_group <- ggplot(meta, aes(group, TumorPurity_estimate, fill = group)) +
  geom_boxplot(width = 0.5, alpha = 0.55, outlier.shape = NA) +
  geom_point(position = position_jitter(width = 0.14, height = 0, seed = 42),
             size = 0.75, alpha = 0.25, colour = "#2B3A46") +
  annotate("segment", x = 1, xend = 2, y = bracket_y, yend = bracket_y, linewidth = 0.4) +
  annotate("segment", x = c(1, 2), xend = c(1, 2), y = bracket_y,
           yend = bracket_y - 0.018 * purity_span, linewidth = 0.4) +
  annotate("text", x = 1.5, y = bracket_y + 0.025 * purity_span,
           label = paste("BH-adjusted P =", format.pval(purity_q[["group"]], digits = 3)),
           size = 3.5, vjust = 0) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.075))) +
  scale_fill_manual(values = group_colours, guide = "none") +
  labs(title = "A  Tumor purity by group", subtitle = sprintf("TCGA-LIHC (n = %d)", nrow(meta)),
       x = "Succinylation group", y = "ESTIMATE-inferred tumor purity") + fig_theme
p_purity <- ggplot(meta, aes(Succinylation, TumorPurity_estimate)) +
  geom_point(size = 0.9, alpha = 0.42, colour = "#40769F") +
  labs(title = "B  Succinylation score and purity",
       subtitle = sprintf("Spearman rho = %.3f, BH-adjusted P = %s", purity_test$estimate,
                          format.pval(purity_q[["score"]], digits = 3)),
       x = "Succinylation ssGSEA score", y = "ESTIMATE-inferred tumor purity") + fig_theme

figures_dir <- file.path(out_dir, "individual_figures")
dir.create(figures_dir, showWarnings = FALSE)
write_figure <- function(filename, width, height, draw_plot) {
  figure_file <- file.path(figures_dir, filename)
  if (capabilities("cairo")) {
    grDevices::cairo_pdf(figure_file, width = width, height = height, family = "sans")
  } else {
    grDevices::pdf(figure_file, width = width, height = height, useDingbats = FALSE)
  }
  on.exit(grDevices::dev.off(), add = TRUE)
  force(draw_plot)
  invisible(figure_file)
}
write_figure("Figure_A_Tumor_purity_by_group.pdf", width = 6, height = 5.5, draw_plot = print(p_group))
write_figure("Figure_B_Succinylation_score_and_purity.pdf", width = 6, height = 5.5, draw_plot = print(p_purity))

# 热图用于展示。去除纯度的模型分量，同时保留 High/Low 效应。
use_pathways <- head(diff_results$Pathway[which(diff_results$Adjusted_FDR < 0.05)], 50L)
if (length(use_pathways)) {
  plot_scores <- limma::removeBatchEffect(scores[use_pathways, , drop = FALSE],
                                          covariates = meta$TumorPurity_estimate, design = design_raw)
  mat <- t(scale(t(plot_scores)))[, order(meta$group), drop = FALSE]
  rownames(mat) <- clean_labels(rownames(mat))
  annotation <- ComplexHeatmap::HeatmapAnnotation(
    Group = meta$group[order(meta$group)], col = list(Group = group_colours)
  )
  ht <- ComplexHeatmap::Heatmap(
    mat, name = "Row Z-score", top_annotation = annotation,
    col = circlize::colorRamp2(c(-2, 0, 2), c("#40769F", "#F9F9F9", "#B14C62")),
    column_title = sprintf("Hallmark pathways after tumor purity adjustment (top %d, BH-adjusted P < 0.05)", nrow(mat)),
    show_column_names = FALSE, cluster_columns = FALSE, cluster_rows = nrow(mat) > 1L,
    row_names_gp = grid::gpar(fontsize = 8), show_row_dend = FALSE
  )
  write_figure("Hallmark_purity_adjusted_heatmap.pdf", 11.7, 15, ComplexHeatmap::draw(ht))
}

selected <- intersect(c("HALLMARK_DNA_REPAIR", 
                        "HALLMARK_UNFOLDED_PROTEIN_RESPONSE", 
                        "HALLMARK_REACTIVE_OXYGEN_SPECIES_PATHWAY",
                        "HALLMARK_GLYCOLYSIS"), rownames(scores))
for (pathway in selected) {
  stats <- cor_results[cor_results$Pathway == pathway, ]
  residual_data <- data.frame(Succinylation_rank_residual = resid_succ,
                              Hallmark_rank_residual = resid_pathway[, pathway])
  p_partial <- ggplot(residual_data, aes(Succinylation_rank_residual, Hallmark_rank_residual)) +
    geom_hline(yintercept = 0, colour = "grey90") + geom_vline(xintercept = 0, colour = "grey90") +
    geom_point(colour = "#40769F", alpha = 0.37, size = 0.9) +
    geom_smooth(method = "lm", formula = y ~ x, se = FALSE, colour = "#B14C62", linewidth = 0.6) +
    labs(title = clean_labels(pathway),
         subtitle = sprintf("Partial rho = %.2f, BH-adjusted P = %s", stats$Partial_Spearman_r,
                            formatC(stats$Partial_FDR, digits = 1L, format = "e")),
         x = "Succinylation rank residual", y = "Hallmark rank residual",
         caption = "Both ranks were adjusted for tumor purity rank.\nP values were BH-adjusted across all Hallmark pathways.") +
    fig_theme
  filename <- paste0("Partial_Spearman_", sub("^HALLMARK_", "", pathway), ".pdf")
  write_figure(filename, 6, 5.5, print(p_partial))
}
cat("Results:", out_dir, "\n")

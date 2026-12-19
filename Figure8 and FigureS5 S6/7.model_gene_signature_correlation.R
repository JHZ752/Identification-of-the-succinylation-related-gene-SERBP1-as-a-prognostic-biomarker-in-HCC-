# TCGA-LIHC: correlate each gene in intersectGenes.txt with two ssGSEA scores.
# Usage: Rscript model_gene_score_correlation.R [input_dir] [output_dir]
# Run from the TCGA input directory when sourcing the script interactively.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}

args <- if (interactive()) character() else commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
default_input_dir <- if (length(script_arg)) {
  dirname(sub("^--file=", "", script_arg[1L]))
} else {
  getwd()
}
input_dir <- if (length(args) >= 1L) args[1L] else default_input_dir
output_dir <- if (length(args) >= 2L) args[2L] else file.path(input_dir, "gene_score_correlation")

packages <- c("GSVA", "ggplot2", "limma")
installed <- vapply(packages, requireNamespace, logical(1L), quietly = TRUE)
if (!all(installed)) stop("Missing packages: ", paste(packages[!installed], collapse = ", "))

# The training export stores patient IDs in the first, unlabeled field.
risk <- utils::read.delim(file.path(input_dir, "risk.TCGA.txt"), row.names = 1L,
                          check.names = FALSE, fileEncoding = "UTF-8")
patient_ids <- toupper(trimws(rownames(risk)))
if (anyDuplicated(patient_ids) ||
    !all(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", patient_ids))) {
  stop("risk.train.txt must have unique TCGA participant IDs in its first field.")
}
if (nrow(risk) < 3L || !"riskScore" %in% names(risk) ||
    !is.numeric(risk$riskScore) || any(!is.finite(risk$riskScore)) ||
    stats::sd(risk$riskScore) == 0) {
  stop("risk.train.txt must have at least three participants with varying finite riskScore values.")
}

# The model export places the final model-gene columns between OS and riskScore.
column_names <- names(risk)
os_col <- match("OS", column_names)
risk_col <- match("riskScore", column_names)
if (anyDuplicated(column_names) || is.na(os_col) || risk_col <= os_col + 1L) {
  stop("Expected unique model-gene columns between OS and riskScore in risk.train.txt.")
}
model_genes <- column_names[seq.int(os_col + 1L, risk_col - 1L)]
if (!all(grepl("^[A-Za-z0-9][A-Za-z0-9.-]*$", model_genes))) {
  stop("Model-gene columns must have valid gene symbols.")
}

read_signature <- function(filename, name, has_description) {
  lines <- readLines(file.path(input_dir, filename), encoding = "UTF-8")
  lines <- trimws(lines[nzchar(trimws(lines))])
  if (length(lines) != 1L) stop(filename, " must contain exactly one gene set.")
  fields <- trimws(strsplit(lines, "\t", fixed = TRUE)[[1L]])
  if (fields[1L] != name) stop("Expected the ", name, " gene set in ", filename)
  first_gene <- if (has_description) 3L else 2L
  if (length(fields) < first_gene) stop("No genes found in ", filename)
  genes <- fields[seq.int(first_gene, length(fields))]
  unique(genes[nzchar(genes)])
}

signatures <- list(
  SUhighmc = read_signature("SUhighmc.gmt", "SUhighmc", has_description = TRUE),
  # This file has no GMT description field; the second field is the gene CDK1.
  Succinylation = read_signature(
    "Succinylation.gmt",
    "Succinylation",
    has_description = TRUE
  )
)

data_env <- new.env(parent = baseenv())
loaded <- load(file.path(input_dir, "lihc_NT_tpm.Rdata"), envir = data_env)
if (!"exp_lihc" %in% loaded) stop("lihc_NT_tpm.Rdata must contain exp_lihc.")
expression <- as.matrix(data_env$exp_lihc)
rm(data_env)
gene_ids <- rownames(expression)
sample_ids <- colnames(expression)
if (is.null(gene_ids) || is.null(sample_ids) ||
    anyNA(gene_ids) || any(!nzchar(gene_ids)) || anyDuplicated(sample_ids) ||
    !all(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-[0-9]{2}", sample_ids))) {
  stop("Expected gene symbols in rows and unique TCGA sample barcodes in columns.")
}
if (!is.numeric(expression) || any(!is.finite(expression)) || any(expression < 0)) {
  stop("Expression values must be numeric, finite, and nonnegative.")
}
expression <- limma::avereps(expression)
missing_targets <- setdiff(model_genes, rownames(expression))
if (length(missing_targets)) {
  stop("Target genes missing from the expression matrix: ", paste(missing_targets, collapse = ", "))
}

matched <- lapply(signatures, intersect, y = rownames(expression))
matched_counts <- lengths(matched)
for (name in names(signatures)) {
  missing <- setdiff(signatures[[name]], matched[[name]])
  message(name, ": ", matched_counts[[name]], "/", length(signatures[[name]]),
          " genes matched", if (length(missing)) paste0(" (missing: ", paste(missing, collapse = ", "), ")"))
}
if (any(matched_counts < 2L)) stop("Both gene sets must match at least two expression rows.")

# Score the full matrix to follow the existing TCGA scoring workflow.
if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
  param <- GSVA::ssgseaParam(exprData = expression, geneSets = matched, normalize = FALSE)
  raw_scores <- GSVA::gsva(param, verbose = FALSE)
} else {
  raw_scores <- GSVA::gsva(expression, matched, method = "ssgsea", kcdf = "Gaussian",
                          abs.ranking = TRUE, ssgsea.norm = FALSE, verbose = FALSE)
}

scale_score <- function(score, name) {
  endpoints <- range(score)
  if (!all(is.finite(endpoints)) || diff(endpoints) == 0) {
    stop("Nonfinite or constant scores for ", name)
  }
  (score - endpoints[1L]) / diff(endpoints)
}

primary <- sample_ids[substr(sample_ids, 14L, 15L) == "01"]
if (length(primary) < 3L || anyDuplicated(substr(primary, 1L, 12L))) {
  stop("Expected at least three primary-tumor samples and one sample per participant.")
}
score_names <- c("Succinylation", "SUhighmc")
primary_scores <- lapply(setNames(score_names, score_names), function(name) {
  scores <- scale_score(raw_scores[name, sample_ids], name)
  names(scores) <- sample_ids
  scores <- scores[primary]
  if (stats::sd(scores) == 0) stop(name, " scores do not vary among primary tumors.")
  scores
})
# exp_lihc already stores log2(TPM + 1), so use its original scale.
log_expression <- expression[model_genes, primary, drop = FALSE]

comparison <- expand.grid(score = score_names, gene = model_genes, stringsAsFactors = FALSE)
statistics <- lapply(seq_len(nrow(comparison)), function(i) {
  gene <- comparison$gene[i]
  score <- comparison$score[i]
  values <- log_expression[gene, ]
  if (stats::sd(values) == 0) stop(gene, " expression does not vary among primary tumors.")
  test <- stats::cor.test(values, primary_scores[[score]], method = "spearman", exact = FALSE)
  data.frame(gene = gene, score = score, n = length(primary),
             spearman_rho = unname(test$estimate), p_value = test$p.value,
             in_score_signature = gene %in% matched[[score]])
})
summary_table <- do.call(rbind, statistics)
summary_table$p_adjusted_bh <- stats::p.adjust(summary_table$p_value, method = "BH")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir)) stop("Cannot create output directory: ", output_dir)
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
for (gene in model_genes) {
  plot_data <- data.frame(
    expression = rep(log_expression[gene, ], times = length(score_names)),
    score = unlist(primary_scores, use.names = FALSE),
    signature = factor(rep(score_names, each = length(primary)), levels = score_names)
  )
  gene_stats <- summary_table[summary_table$gene == gene, ]
  included <- gene_stats$score[gene_stats$in_score_signature]
  caption <- if (length(included)) {
    suffix <- if (length(included) > 1L) "gene sets." else "gene set."
    paste0(gene, " is included in the ", paste(included, collapse = " and "), " ", suffix,
           "\nLines show linear fits.")
  } else {
    "Lines show linear fits."
  }
  labels <- setNames(
    sprintf("%s  |  Spearman rho = %.3f\nP = %.2e  |  BH-adjusted P = %.2e",
            gene_stats$score, gene_stats$spearman_rho, gene_stats$p_value, gene_stats$p_adjusted_bh),
    gene_stats$score
  )
  plot <- ggplot2::ggplot(plot_data, ggplot2::aes(expression, score, colour = signature)) +
    ggplot2::geom_point(ggplot2::aes(shape = signature), size = 1.7, alpha = 0.36) +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1.0) +
    ggplot2::scale_colour_manual(values = c(Succinylation = "#BF4A27", SUhighmc = "#17678D"),
                                 breaks = score_names, labels = labels) +
    ggplot2::scale_shape_manual(values = c(Succinylation = 16, SUhighmc = 17), guide = "none") +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(shape = c(16, 17)))) +
    ggplot2::coord_cartesian(ylim = c(0, 1)) +
    ggplot2::labs(
      title = paste(gene, "expression and signature scores"),
      subtitle = sprintf("TCGA-LIHC primary tumors (n = %d)", length(primary)),
      x = paste0(gene, " expression [log2(TPM + 1)]"), y = "ssGSEA score",
      colour = NULL, caption = caption
    ) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10),
      legend.position = "top",
      legend.justification = "left",
      legend.text = ggplot2::element_text(size = 9, lineheight = 1.1),
      legend.key.width = grid::unit(1.05, "cm"),
      legend.spacing.x = grid::unit(0.2, "cm"),
      legend.margin = ggplot2::margin(4, 0, 4, 0),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "#475569", size = 9),
      plot.margin = ggplot2::margin(16, 20, 14, 16)
    )
  ggplot2::ggsave(file.path(output_dir, paste0(gene, "_score_correlation.pdf")),
                  plot, width = 6, height = 5.7, device = pdf_device)
}
utils::write.csv(summary_table, file.path(output_dir, "model_gene_score_statistics.csv"),
                 row.names = FALSE)
message("Saved results to ", output_dir)

# TCGA-LIHC: correlate each training-model gene with the continuous riskScore.
# Usage: Rscript <this script> [input_dir] [output_dir]
# When sourcing interactively, set the working directory to the training data folder.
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
output_dir <- if (length(args) >= 2L) args[2L] else file.path(input_dir, "gene_risk_correlation")
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 before running.")

# The training export stores patient IDs in the first, unlabeled field.
risk <- utils::read.delim(file.path(input_dir, "risk.train.txt"), row.names = 1L,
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

statistics <- lapply(model_genes, function(gene) {
  values <- risk[[gene]]
  if (!is.numeric(values) || any(!is.finite(values)) || stats::sd(values) == 0) {
    stop(gene, " expression must be numeric, finite and nonconstant.")
  }
  test <- stats::cor.test(values, risk$riskScore, method = "spearman", exact = FALSE)
  data.frame(gene = gene, n = nrow(risk), spearman_rho = unname(test$estimate),
             p_value = test$p.value, included_in_risk_model = TRUE)
})
summary_table <- do.call(rbind, statistics)
summary_table$p_adjusted_bh <- stats::p.adjust(summary_table$p_value, method = "BH")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir)) stop("Cannot create output directory: ", output_dir)
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
for (i in seq_along(model_genes)) {
  gene <- model_genes[i]
  result <- summary_table[i, ]
  plot_data <- data.frame(expression = risk[[gene]], riskScore = risk$riskScore)
  plot <- ggplot2::ggplot(plot_data, ggplot2::aes(expression, riskScore)) +
    ggplot2::geom_point(size = 1.9, alpha = 0.48, colour = "#17678D") +
    ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
                         linewidth = 0.9, colour = "#16324A") +
    ggplot2::labs(
      title = paste(gene, "expression and risk score"),
      subtitle = sprintf(
        "TCGA-LIHC training cohort (n = %d) | Spearman rho = %.3f\nP = %.2e | BH-adjusted P = %.2e",
        result$n, result$spearman_rho, result$p_value, result$p_adjusted_bh
      ),
      x = paste0(gene, " expression [log2(TPM + 1)]"), y = "riskScore",
      caption = paste0(gene, " is a component of riskScore. The line shows a linear fit.")
    ) +
    ggplot2::theme_classic(base_size = 13) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      plot.subtitle = ggplot2::element_text(size = 10, margin = ggplot2::margin(b = 12)),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "#475569", size = 9),
      plot.margin = ggplot2::margin(16, 20, 14, 16)
    )
  ggplot2::ggsave(file.path(output_dir, paste0(gene, "_riskScore_correlation.pdf")),
                  plot, width = 6, height = 5.6, device = pdf_device)
}
utils::write.csv(summary_table, file.path(output_dir, "model_gene_riskScore_statistics.csv"),
                 row.names = FALSE)
message("Saved ", length(model_genes), " plots and statistics to ", output_dir)

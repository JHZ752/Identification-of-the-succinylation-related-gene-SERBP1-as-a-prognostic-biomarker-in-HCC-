# TCGA-LIHC: correlate the training-set risk score with two ssGSEA scores.
# Usage: Rscript risk_score_signature_correlation.R [input_dir] [output_dir]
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
output_dir <- if (length(args) >= 2L) args[2L] else file.path(input_dir, "risk_score_correlation")

packages <- c("GSVA", "ggplot2", "limma")
installed <- vapply(packages, requireNamespace, logical(1L), quietly = TRUE)
if (!all(installed)) stop("Missing packages: ", paste(packages[!installed], collapse = ", "))

# The training export stores TCGA participant IDs in the first, unlabeled field.
risk <- utils::read.delim(file.path(input_dir, "risk.train.txt"), row.names = 1L,
                          check.names = FALSE, fileEncoding = "UTF-8")
risk_ids <- toupper(trimws(rownames(risk)))
if (anyDuplicated(risk_ids) || !all(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", risk_ids))) {
  stop("risk.train.txt must have unique TCGA participant IDs in its first field.")
}
if (!"riskScore" %in% names(risk) || !is.numeric(risk$riskScore) ||
    any(!is.finite(risk$riskScore))) {
  stop("risk.train.txt must contain a finite numeric riskScore column.")
}
model_genes <- setdiff(names(risk), c("OS.time", "OS", "riskScore", "Risk"))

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
  Succinylation = read_signature("Succinylation.gmt", "Succinylation", has_description = FALSE)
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
primary_ids <- substr(primary, 1L, 12L)
if (anyDuplicated(primary_ids)) {
  stop("More than one primary-tumor sample per participant. Resolve duplicate profiles before pairing.")
}
sample_index <- match(risk_ids, primary_ids)
paired <- !is.na(sample_index)
if (sum(paired) < 3L) stop("Fewer than three training participants have a primary-tumor sample.")
if (any(!paired)) {
  warning("Training participants without a primary-tumor sample: ",
          paste(risk_ids[!paired], collapse = ", "))
}
data <- data.frame(
  patient = risk_ids[paired],
  sample = primary[sample_index[paired]],
  riskScore = risk$riskScore[paired]
)
if (stats::sd(data$riskScore) == 0) stop("Paired riskScore values are constant.")

score_names <- c("Succinylation", "SUhighmc")
score_columns <- paste0(score_names, "_score")
for (i in seq_along(score_names)) {
  name <- score_names[i]
  values <- scale_score(raw_scores[name, sample_ids], name)
  names(values) <- sample_ids
  data[[score_columns[i]]] <- unname(values[data$sample])
}
shared <- lapply(matched[score_names], intersect, y = model_genes)
statistics <- lapply(seq_along(score_names), function(i) {
  score <- score_names[i]
  values <- data[[score_columns[i]]]
  if (stats::sd(values) == 0) stop(score, " scores are constant among paired patients.")
  test <- stats::cor.test(data$riskScore, values, method = "spearman", exact = FALSE)
  data.frame(score = score, n = nrow(data), spearman_rho = unname(test$estimate),
             p_value = test$p.value,
             shared_model_genes = paste(shared[[score]], collapse = ","))
})
summary_table <- do.call(rbind, statistics)
summary_table$p_adjusted_bh <- stats::p.adjust(summary_table$p_value, method = "BH")
summary_table$training_n <- nrow(risk)
summary_table$unmatched_training_n <- sum(!paired)

plot_data <- data.frame(
  riskScore = rep(data$riskScore, times = length(score_names)),
  score = unlist(data[score_columns], use.names = FALSE),
  signature = factor(rep(score_names, each = nrow(data)), levels = score_names)
)
labels <- setNames(
  sprintf("%s  |  Spearman rho = %.3f\nP = %.2e  |  BH-adjusted P = %.2e",
          summary_table$score, summary_table$spearman_rho,
          summary_table$p_value, summary_table$p_adjusted_bh),
  summary_table$score
)
shared_labels <- vapply(shared, function(genes) {
  if (length(genes)) paste(genes, collapse = ", ") else "none"
}, character(1L))
caption <- paste0("Lines show linear fits. Genes shared with the risk model:\n",
                  "Succinylation: ", shared_labels[["Succinylation"]],
                  "  |  SUhighmc: ", shared_labels[["SUhighmc"]])
plot <- ggplot2::ggplot(plot_data, ggplot2::aes(riskScore, score, colour = signature)) +
  ggplot2::geom_point(ggplot2::aes(shape = signature), size = 1.7, alpha = 0.36) +
  ggplot2::geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 1.0) +
  ggplot2::scale_colour_manual(values = c(Succinylation = "#BF4A27", SUhighmc = "#17678D"),
                               breaks = score_names, labels = labels) +
  ggplot2::scale_shape_manual(values = c(Succinylation = 16, SUhighmc = 17), guide = "none") +
  ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(shape = c(16, 17)))) +
  ggplot2::coord_cartesian(ylim = c(0, 1)) +
  ggplot2::labs(title = "Risk score and signature scores",
                subtitle = sprintf("TCGA-LIHC training cohort (n = %d)", nrow(data)),
                x = "riskScore", y = "ssGSEA score", colour = NULL, caption = caption) +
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

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(output_dir)) stop("Cannot create output directory: ", output_dir)
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
ggplot2::ggsave(file.path(output_dir, "TCGA_LIHC_riskScore_correlation.pdf"),
                plot, width = 6, height = 5.7, device = pdf_device)
utils::write.csv(data, file.path(output_dir, "TCGA_LIHC_riskScore_paired_scores.csv"),
                 row.names = FALSE)
utils::write.csv(summary_table, file.path(output_dir, "TCGA_LIHC_riskScore_statistics.csv"),
                 row.names = FALSE)
# Compare the original Risk groups separately for each signature score.
if (!"Risk" %in% names(risk)) stop("risk.train.txt must contain a Risk column.")
risk_group <- factor(trimws(risk$Risk[paired]), levels = c("Low", "High"))
if (anyNA(risk_group)) stop("Matched patients must have Risk values of Low or High.")
group_sizes <- table(risk_group)
if (any(group_sizes == 0L)) stop("Both Risk groups must contain matched patients.")
group_labels <- setNames(sprintf("%s\n(n = %d)", names(group_sizes), as.integer(group_sizes)),
                         names(group_sizes))

# SUscore is the figure label for the Succinylation signature.
boxplot_columns <- c(SUhighmc = "SUhighmc_score", SUscore = "Succinylation_score")
risk_boxplot_data <- lapply(boxplot_columns, function(column) {
  data.frame(Risk = risk_group, score = data[[column]])
})
risk_p_values <- vapply(risk_boxplot_data, function(scores) {
  stats::wilcox.test(score ~ Risk, data = scores,
                     alternative = "two.sided", exact = FALSE)$p.value
}, numeric(1L))
# Adjust the Low vs High tests together across the two signatures.
risk_p_adjusted <- stats::p.adjust(risk_p_values, method = "BH")

bracket_y <- 1.06
for (signature in names(risk_boxplot_data)) {
  boxplot_data <- risk_boxplot_data[[signature]]
  p_label <- sprintf("BH-adjusted P = %.3g", risk_p_adjusted[[signature]])

  risk_plot <- ggplot2::ggplot(boxplot_data, ggplot2::aes(Risk, score)) +
    ggplot2::geom_boxplot(ggplot2::aes(fill = Risk), width = 0.44,
                           colour = "#263647", linewidth = 0.55, outlier.shape = NA) +
    ggplot2::geom_point(ggplot2::aes(colour = Risk), size = 1.1, alpha = 0.34,
                         position = ggplot2::position_jitter(width = 0.105, height = 0, seed = 2026)) +
    ggplot2::annotate("segment", x = 1, xend = 2, y = bracket_y, yend = bracket_y,
                       linewidth = 0.5) +
    ggplot2::annotate("segment", x = c(1, 2), xend = c(1, 2),
                       y = bracket_y, yend = bracket_y - 0.025, linewidth = 0.5) +
    ggplot2::annotate("text", x = 1.5, y = bracket_y + 0.025,
                       label = p_label, vjust = 0, size = 4.1) +
    ggplot2::scale_x_discrete(labels = group_labels) +
    ggplot2::scale_fill_manual(values = c(Low = "#C9E6F1", High = "#F5D8CA")) +
    ggplot2::scale_colour_manual(values = c(Low = "#17678D", High = "#BF4A27")) +
    ggplot2::scale_y_continuous(breaks = seq(0, 1, by = 0.2),
                                expand = ggplot2::expansion(add = c(0.015, 0))) +
    ggplot2::coord_cartesian(ylim = c(0, 1.16)) +
    ggplot2::labs(title = signature, subtitle = "TCGA-LIHC training cohort",
                  x = "Risk", y = "Min-max scaled ssGSEA score",
                  caption = "Two-sided Wilcoxon rank-sum test") +
    ggplot2::theme_classic(base_size = 12) +
    ggplot2::theme(
      legend.position = "none",
      plot.title = ggplot2::element_text(face = "bold"),
      plot.caption = ggplot2::element_text(hjust = 0, colour = "#475569", size = 9),
      plot.margin = ggplot2::margin(12, 16, 12, 12)
    )

  boxplot_file <- file.path(output_dir, paste0("TCGA_LIHC_", signature, "_by_Risk"))
  ggplot2::ggsave(paste0(boxplot_file, ".pdf"), risk_plot,
                  width = 4.5, height = 4.6, device = pdf_device)
  ggplot2::ggsave(paste0(boxplot_file, ".png"), risk_plot,
                  width = 4.5, height = 4.6, dpi = 300)
  message(signature, " by Risk (Low n = ", group_sizes[["Low"]],
          ", High n = ", group_sizes[["High"]], "): ", p_label)
}

message("Matched ", nrow(data), " of ", nrow(risk), " training patients.")
message("Saved results to ", output_dir)


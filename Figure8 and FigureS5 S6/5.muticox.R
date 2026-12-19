# Figure 8 | Multivariable Cox regression and external validation
# Run step 4 first. Keep its intersectGenes.txt next to this script.
# CLI: Rscript 5.muticox.R --fit [bulk_directory] [output_root]
# RStudio: set BULK_INPUT if needed, then source("5.muticox.R").
# The bulk directory contains processed/, ICGCtime.txt and OEP000321_cli.rds.
# TimeExp files use original time units. The model and risk files use years.

if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}
suppressPackageStartupMessages({
  library(survival)
  library(ggplot2)
  library(survminer)
})
required <- c("forestplot", "survivalROC", "timeROC", "pheatmap")
missing_pkgs <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing_pkgs)) stop("Missing packages: ", paste(missing_pkgs, collapse = ", "))

# 1. Resolve paths and read the five-method intersection.
cox_paths <- function(script_dir, args) {
  if (length(args) && (args[1] != "--fit" || length(args) > 3L))
    stop("Use --fit [bulk_directory] [output_root]. Gene overrides are disabled.")
  roots <- c(Sys.getenv("BULK_INPUT"), getwd(), script_dir,
             file.path(dirname(dirname(script_dir)), "0.\u6570\u636e\u9884\u5904\u7406"))
  roots <- roots[nzchar(roots) & dir.exists(file.path(roots, "processed", "TCGA_TPM"))]
  root <- if (length(args) >= 2L) args[2L] else roots[1L]
  if (is.na(root) || !dir.exists(root)) stop("Set BULK_INPUT to the bulk preprocessing directory.")
  list(script = script_dir, bulk = normalizePath(root, mustWork = TRUE),
       output = if (length(args) >= 3L) args[3L] else file.path(script_dir, "Cox_results"))
}

first_file <- function(paths, label) {
  paths <- unique(paths[nzchar(paths)])
  found <- paths[file.exists(paths) & !dir.exists(paths)]
  if (!length(found)) stop("Missing ", label, ". Checked: ", paste(paths, collapse = ", "))
  normalizePath(found[1L], mustWork = TRUE)
}

read_ml_intersection <- function(script_dir) {
  gene_file <- file.path(script_dir, "intersectGenes.txt")
  if (!file.exists(gene_file))
    stop("Run 4.machine learning.R to generate ", gene_file)
  selected <- read.delim(gene_file, check.names = FALSE, colClasses = "character", quote = "")
  if (!identical(names(selected), "Gene"))
    stop("Expected a single Gene column in intersectGenes.txt.")
  genes <- trimws(selected$Gene)
  if (!length(genes) || anyNA(genes) || any(!nzchar(genes)) || anyDuplicated(genes))
    stop("Empty or invalid intersection. Re-run step 4.")
  if (any(genes %in% c("OS", "OS.time", "riskScore", "riskGroup"))) stop("Invalid gene identifiers.")
  genes
}

# 2. Load the expression matrices and align clinical records by sample ID.
get_expr <- function(path, object, genes) {
  e <- new.env(parent = emptyenv())
  load(path, envir = e)
  x <- e[[object]]
  if (!is.matrix(x) || !is.numeric(x) || is.null(rownames(x)) || is.null(colnames(x)) || anyDuplicated(rownames(x)) ||
      anyNA(colnames(x)) || any(!nzchar(colnames(x))) || any(!is.finite(x)) || min(x) < 0)
    stop("Invalid expression matrix: ", path)
  absent <- setdiff(genes, rownames(x))
  if (length(absent)) stop("Missing genes in ", path, ": ", paste(absent, collapse = ", "))
  x
}

align_cohort <- function(x, id, days_or_months, status, label) {
  if (!length(id) || length(id) != length(days_or_months) || length(id) != length(status))
    stop("Check the clinical identifiers, follow-up and event columns for ", label)
  id <- trimws(as.character(id))
  if (anyDuplicated(id) || anyNA(id) || any(!nzchar(id)) || anyDuplicated(colnames(x)))
    stop("Resolve duplicate or missing identifiers for ", label)
  idx <- match(colnames(x), id)
  times <- as.numeric(as.character(days_or_months))[idx]
  events <- as.numeric(as.character(status))[idx]
  keep <- !is.na(idx) & is.finite(times) & times >= 0 & events %in% 0:1
  if (!any(keep)) stop("No eligible records for ", label)
  message(label, ": ", sum(keep), " matched, ", sum(!keep), " unmatched or missing OS.")
  data.frame(OS.time = times[keep], OS = events[keep], t(x[, keep, drop = FALSE]),
             row.names = colnames(x)[keep], check.names = FALSE)
}

prepare_cohorts <- function(input_dir, genes) {
  processed <- file.path(input_dir, "processed")
  pick <- function(x) x[genes, , drop = FALSE]

  # TCGA: the older matrix is linear TPM. The new preprocessing script marks its log scale.
  tcga_dir <- file.path(processed, "TCGA_TPM")
  tx <- get_expr(file.path(tcga_dir, "lihc_T_tpm.RData"), "exp_lihc_T", genes)
  scale_tag <- attr(tx, "expression_scale")
  if (identical(scale_tag, "log2(TPM + 1)")) {
    tx <- pick(tx)
  } else if (identical(scale_tag, "TPM") || (is.null(scale_tag) && max(tx) > 100 && max(colSums(tx)) <= 1000100)) {
    tx <- log2(pick(tx) + 1)
  } else stop("Cannot establish TCGA input scale. Check the expression_scale attribute.")
  tc <- read.delim(first_file(file.path(c(tcga_dir, input_dir, getwd()), "TCGA_LIHC_OS.txt"),
                              "TCGA survival data"), check.names = FALSE)
  tcga_input <- align_cohort(tx, tc[[1L]], tc$OS.time, tc$OS, "TCGA")
  if (nrow(tcga_input) != ncol(tx)) stop("Not all preselected TCGA tumors have matching OS data.")

  # ICGC: compare entire profiles before subsetting genes. Retain one copy of an exact
  # duplicate and exclude every sample of a donor with conflicting profiles.
  icgc_dir <- file.path(processed, "ICGC_LIRI_JP")
  ip <- first_file(file.path(icgc_dir, c("ICGC_T_log2TPM.RData", "ICGC_T.RData")), "ICGC expression")
  ix <- get_expr(ip, "exp_icgc_T", genes)
  donors <- colnames(ix)
  repeats <- unique(donors[duplicated(donors)])
  conflict <- vapply(repeats, function(id) {
    j <- which(donors == id)
    any(ix[, j, drop = FALSE] != ix[, j[1L]])
  }, logical(1))
  dup_log <- data.frame(Sample = repeats, columns = vapply(repeats, function(id) sum(donors == id), integer(1)),
                        decision = ifelse(conflict, "exclude_conflicting_profiles", "keep_one_identical_profile"))
  use <- !duplicated(donors) & !(donors %in% repeats[conflict])
  icgc_legacy <- basename(ip) == "ICGC_T.RData"
  if (icgc_legacy) {
    # Follow the ICGC preprocessing assumption: linear FPKM/RPKM in the supplied file.
    totals <- colSums(ix)
    if (any(totals <= 0) || max(ix) <= 50) stop("Check the ICGC linear input units.")
    ix <- log2(sweep(pick(ix), 2L, totals, "/") * 1e6 + 1)
  } else ix <- pick(ix)
  ic <- read.delim(file.path(input_dir, "ICGCtime.txt"), check.names = FALSE)
  icgc_input <- align_cohort(ix[, use, drop = FALSE], ic$Sample, ic$OS.time, ic$OS, "ICGC")

  # OEP000321: OS contains months, and OS_STATUS contains vital status.
  # With the older unverified matrix, isolate the entire run from formal validation.
  oep_dir <- file.path(processed, "OEP000321")
  op <- first_file(file.path(oep_dir, c("OEP000321_T_log2TPM.RData", "OEP000321_T.RData")), "OEP expression")
  ox <- pick(get_expr(op, "exp_oep_T", genes))
  oc <- readRDS(file.path(input_dir, "OEP000321_cli.rds"))
  status <- match(tolower(trimws(as.character(oc$OS_STATUS))), c("alive", "dead")) - 1L
  oep_input <- align_cohort(ox, rownames(oc), oc$OS, status, "OEP000321")
  check_only <- basename(op) == "OEP000321_T.RData"
  run_type <- if (check_only) "workflow_check_OEP_unverified" else "log2TPM_run"
  if (check_only) warning("OEP000321 uses the supplied, unverified scale. Workflow check only.")
  cohorts <- list(TCGA = tcga_input, ICGC = icgc_input, OEP000321 = oep_input)
  for (d in cohorts) stopifnot(identical(names(d), c("OS.time", "OS", genes)), !anyNA(d))
  list(data = cohorts, duplicates = dup_log, mode = run_type, notes = c(
    paste("Mode:", run_type), "Genes: intersectGenes.txt (five-method intersection from step 4).",
    "OS.time in TimeExp files: days for TCGA/ICGC and months for OEP000321.",
    "TCGA: log2(TPM + 1).",
    if (icgc_legacy) "ICGC: log2(TPM + 1) assuming linear FPKM/RPKM." else "ICGC: supplied log2TPM matrix.",
    if (check_only) "OEP000321: unverified expression scale. Do not report validation from this run."
    else "OEP000321: supplied log2TPM matrix."
  ))
}

# 3. Fit only in TCGA. Use bidirectional AIC selection from the full model.
fit_tcga <- function(tcga, genes) {
  cox_data <- tcga[, c("OS.time", "OS", genes), drop = FALSE]
  multiCox <- coxph(Surv(OS.time, OS) ~ ., data = cox_data)
  multiCox <- step(multiCox, direction = "both", trace = 0)
  beta <- coef(multiCox)
  if (!length(beta) || any(!is.finite(beta)))
    stop("No estimable genes remain after stepwise Cox selection.")
  info <- summary(multiCox)
  tab <- data.frame(
    gene = sub("^\x60(.*)\x60$", "\\1", names(beta)), coef = unname(beta),
    HR = info$conf.int[, "exp(coef)"], HR.95L = info$conf.int[, "lower .95"],
    HR.95H = info$conf.int[, "upper .95"], pvalue = info$coefficients[, "Pr(>|z|)"],
    row.names = NULL
  )
  stopifnot(all(tab$gene %in% genes), !anyDuplicated(tab$gene))
  list(model = multiCox, table = tab)
}

# Apply the uncentered TCGA linear predictor unchanged in every cohort.
score_cohort <- function(df, tab) {
  x <- as.matrix(df[, tab$gene, drop = FALSE])
  df$riskScore <- as.vector(x %*% tab$coef)
  cutoff <- median(df$riskScore)
  df$riskGroup <- factor(ifelse(df$riskScore >= cutoff, "High", "Low"), levels = c("Low", "High"))
  if (any(table(df$riskGroup) == 0L)) stop("The median split produced an empty risk group.")
  df
}

# 4. Use one device per plot, also when running from source() in RStudio.
save_pdf <- function(path, width, height, draw) {
  grDevices::pdf(path, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  force(draw)
  invisible(NULL)
}

plot_model <- function(tab) {
  labels <- cbind(
    c("Features", tab$gene),
    c("p-value", format.pval(tab$pvalue, digits = 2, eps = 0.001)),
    c("Hazard Ratio (95%CI)", sprintf("%.2f (%.2f-%.2f)", tab$HR, tab$HR.95L, tab$HR.95H))
  )
  rule <- grid::gpar(lwd = 1.5, col = "gray40")
  rules <- list("2" = rule)
  rules[[as.character(nrow(tab) + 2L)]] <- rule
  save_pdf("multiCOX_forest.pdf", 7, 4.5, {
    fp <- forestplot::forestplot(
      labeltext = labels, mean = c(NA, log2(tab$HR)), lower = c(NA, log2(tab$HR.95L)),
      upper = c(NA, log2(tab$HR.95H)), graph.pos = 3, zero = 0, xlog = FALSE,
      xlab = "log2(Hazard Ratio (95% CI))", new_page = FALSE,
      graphwidth = grid::unit(0.40, "npc"), boxsize = 0.18, lineheight = "auto",
      colgap = grid::unit(4, "mm"), mar = grid::unit(c(8, 5, 8, 5), "mm"),
      is.summary = c(TRUE, rep(FALSE, nrow(tab))), align = c("l", "l", "r"),
      txt_gp = forestplot::fpTxtGp(
        label = grid::gpar(cex = 1), ticks = grid::gpar(cex = 0.9),
        xlab = grid::gpar(cex = 1), summary = grid::gpar(fontface = "bold", cex = 1)
      ),
      col = forestplot::fpColors(box = "red", line = "gray40", zero = "gray50"),
      hrzl_lines = rules, lty.ci = 2, lwd.ci = 1.5, ci.vertices = TRUE, ci.vertices.height = 0.10
    )
    print(fp)
  })
  p <- ggplot(tab, aes(coef, reorder(gene, coef), fill = coef < 0)) +
    geom_col(width = 0.8) + scale_fill_manual(values = c("TRUE" = "#1874CD", "FALSE" = "#CD3333")) +
    theme_bw() + theme(panel.grid = element_blank(), legend.position = "none") +
    labs(x = "Coefficient", y = "Gene")
  ggsave("coefficient.pdf", plot = p, width = 6, height = 5)
}

plot_km <- function(df, tag) {
  fit <- survfit(Surv(OS.time, OS) ~ riskGroup, data = df)
  title <- if (tag == "train") "Training Set" else tag
  p <- ggsurvplot(
    fit, data = df, pval = TRUE, risk.table = TRUE, risk.table.height = 0.25,
    risk.table.y.text.col = TRUE, risk.table.y.text = FALSE, conf.int = TRUE,
    title = title, xlab = "Time (years)", legend.title = "Risk Group",
    legend.labs = c("Low", "High"), font.title = c(16, "bold"), font.x = 14,
    font.y = 14, font.tickslab = 12, palette = c("#1874CD", "#CD3333"),
    ggtheme = theme_bw(base_size = 14)
  )
  save_pdf(paste0("KM_", tag, ".pdf"), 4.5, 5.5, print(p))
}

# Compute AUCs from the original estimators. Smoothing is for display only.
plot_roc <- function(df, tag) {
  km <- survivalROC::survivalROC(Stime = df$OS.time, status = df$OS, marker = df$riskScore,
                                 predict.time = 1, method = "KM")
  save_pdf(paste0("ROC_", tag, "_1year.pdf"), 6, 6, {
    par(oma = c(0.5, 1, 0, 1), font.lab = 1.5, font.axis = 1.5)
    plot(km$FP, km$TP, type = "l", xlim = c(0, 1), ylim = c(0, 1), col = "red",
         xlab = "False positive rate", ylab = "True positive rate",
         main = paste0("ROC curve (AUC = ", round(km$AUC, 3), ")"),
         lwd = 2, cex.main = 1.3, cex.lab = 1.2, cex.axis = 1.2, font = 1.2)
    abline(0, 1, lty = 2)
  })
  times <- 1:3
  roc <- timeROC::timeROC(T = df$OS.time, delta = df$OS, marker = df$riskScore,
                          cause = 1, times = times, iid = TRUE)
  curves <- data.frame(fpr = as.vector(roc$FP), tpr = as.vector(roc$TP),
                       time = factor(rep(times, each = nrow(roc$FP))))
  labels <- paste0(times, "-year (AUC=", round(roc$AUC, 3), ")")
  legend_style <- if (utils::packageVersion("ggplot2") >= "3.5.0") {
    theme(legend.position = "inside", legend.position.inside = c(0.72, 0.18))
  } else theme(legend.position = c(0.72, 0.18))
  p <- ggplot(curves, aes(fpr, tpr, color = time)) +
    geom_smooth(se = FALSE, linewidth = 1.2, method = "loess", formula = y ~ x, span = 0.25) +
    geom_abline(intercept = 0, slope = 1, color = "grey50", linetype = 2) +
    scale_color_manual(values = c("#E41A1C", "#377EB8", "#4DAF4A"), labels = labels, name = NULL) +
    theme_bw(base_size = 14) +
    theme(panel.grid = element_blank(), legend.background = element_rect(
            fill = "white", colour = "black", linewidth = 0.3),
          axis.text = element_text(color = "black"), axis.title = element_text(face = "bold")) +
    legend_style +
    scale_x_continuous(expand = expansion(mult = 0.005)) +
    scale_y_continuous(expand = expansion(mult = 0.005)) +
    labs(x = "1 - Specificity", y = "Sensitivity") + coord_fixed(xlim = c(0, 1), ylim = c(0, 1))
  save_pdf(paste0("timeROC_", tag, ".pdf"), 6, 6, print(p))
  data.frame(KM_1y = unname(km$AUC), IPCW_1y = unname(roc$AUC[1]),
             IPCW_2y = unname(roc$AUC[2]), IPCW_3y = unname(roc$AUC[3]))
}

plot_risk <- function(df, genes, tag) {
  d <- df[order(df$riskScore), , drop = FALSE]
  low <- d$riskGroup == "Low"
  cols <- c("#1874CD", "#CD3333")
  save_pdf(paste0(tag, ".riskScore.pdf"), 7, 4, {
    # Preserve the previous display cap. All calculations use the uncapped score.
    plot(d$riskScore, pch = 20, xlab = "Patients (increasing risk score)",
         ylab = "Risk score", col = ifelse(low, cols[1], cols[2]))
    abline(h = max(d$riskScore[low]), v = sum(low), lty = 2)
    legend("topleft", c("High risk", "Low risk"), bty = "n", pch = 19, col = rev(cols), cex = 1.2)
  })
  save_pdf(paste0(tag, ".survStat.pdf"), 7, 4, {
    plot(d$OS.time, pch = 19, xlab = "Patients (increasing risk score)",
         ylab = "Survival time (years)", col = cols[1L + d$OS])
    legend("topleft", c("Dead", "Alive"), bty = "n", pch = 19, col = rev(cols), cex = 1.2)
    abline(v = sum(low), lty = 2)
  })
  annotation <- data.frame(Risk = factor(tolower(d$riskGroup), levels = c("low", "high")),
                           row.names = rownames(d))
  expr <- t(as.matrix(d[, genes, drop = FALSE]))
  save_pdf(paste0(tag, ".heatmap.pdf"), 7, 4, {
    pheatmap::pheatmap(expr, annotation_col = annotation,
      annotation_colors = list(Risk = c(low = "#03BCBF", high = "#FE9289")),
      cluster_cols = FALSE, cluster_rows = FALSE, show_colnames = FALSE, scale = "row",
      color = colorRampPalette(c(rep(cols[1], 3), "white", rep(cols[2], 3)))(50),
      fontsize_col = 3, fontsize = 7, fontsize_row = 8)
  })
}

# 5. Export each risk table once. Pass the same in-memory data to every plot.
report_cohort <- function(df, cohort, genes) {
  tag <- if (cohort == "TCGA") "TCGA" else cohort
  risk <- df[, c("OS.time", "OS", genes, "riskScore", "riskGroup"), drop = FALSE]
  names(risk)[ncol(risk)] <- "Risk"
  
  # Convert TCGA sample barcodes to 12-character patient IDs.
  if (cohort == "TCGA") {
    patient_ids <- substr(rownames(risk), 1, 12)
    
    stopifnot(
      !anyDuplicated(patient_ids),
      all(nchar(patient_ids) == 12)
    )
    
    rownames(risk) <- patient_ids
  }
  
  write.table(risk, paste0("risk.", tag, ".txt"),
              sep = "\t", quote = FALSE, row.names = TRUE)
  plot_km(df, tag)
  auc <- plot_roc(df, tag)
  plot_risk(df, genes, tag)
  data.frame(cohort = cohort, n = nrow(df), auc)
}

run_cox <- function(script_dir, args = character()) {
  paths <- cox_paths(script_dir, args)
  genes <- read_ml_intersection(paths$script)
  message("Step 4 intersection: ", paste(genes, collapse = ", "))
  inputs <- prepare_cohorts(paths$bulk, genes)
  out <- file.path(paths$output, inputs$mode)
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  out <- normalizePath(out, mustWork = TRUE)
  previous <- setwd(out)
  on.exit(setwd(previous), add = TRUE)

  write.table(data.frame(Gene = genes), "intersectGenes.txt", sep = "\t", quote = FALSE, row.names = FALSE)
  write.csv(inputs$duplicates, "ICGC_duplicate_decisions.csv", row.names = FALSE)
  writeLines(inputs$notes, "input_notes.txt")
  cohorts <- inputs$data
  units_per_year <- c(TCGA = 365, ICGC = 365, OEP000321 = 12)
  for (name in names(cohorts)) {
    write.csv(cohorts[[name]], paste0(name, "TimeExp.csv"))
    cohorts[[name]]$OS.time <- cohorts[[name]]$OS.time / units_per_year[[name]]
  }

  fit <- fit_tcga(cohorts$TCGA, genes)
  write.table(fit$table, "MultiCox_result.txt", sep = "\t", row.names = FALSE, quote = FALSE)
  plot_model(fit$table)
  scored <- lapply(cohorts, score_cohort, tab = fit$table)
  auc <- do.call(rbind, lapply(names(scored), function(name)
    report_cohort(scored[[name]], name, fit$table$gene)))
  write.csv(auc, "selected_model_cohort_ROC.csv", row.names = FALSE)
  message("Results saved to ", out)
  invisible(list(model = fit$model, coefficients = fit$table, cohorts = scored, auc = auc, output_dir = out))
}

# Entry point for Rscript and source().
direct <- sys.nframe() == 0L
this_file <- if (direct) {
  sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
} else sys.frame(1L)$ofile
script_dir <- if (length(this_file)) dirname(normalizePath(this_file[1L])) else getwd()
cox_results <- run_cox(script_dir, if (direct) commandArgs(trailingOnly = TRUE) else character())

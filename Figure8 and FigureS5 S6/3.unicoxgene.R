# Figure 8, step 3. Run from the same working directory as step 2.
# The High/Low labels were assigned from the SUhighmc score in step 2.
# This step uses TCGA OS for univariable candidate prescreening.
# The classifier input contains expression only. It retains the label suffixes.
local({
  library(survival)
  cli_file <- Sys.getenv("TCGA_OS_FILE", unset = "TCGA_LIHC_OS.txt")
  env <- new.env(parent = emptyenv())
  load("LIHC_tumor_HL.RData", envir = env)
  x <- env$exp2
  if (!is.matrix(x) || !is.numeric(x) || !ncol(x) || is.null(colnames(x)) ||
      !all(grepl("_(High|Low)$", colnames(x)))) stop("Check the labeled exp2 matrix from step 2.")

  # Preserve the original order of candidate genes and the positive-mean filter.
  deg <- read.csv("SUhighmc_vs_SUlowmc_pseudobulk_sig.csv", check.names = FALSE)
  genes <- intersect(as.character(deg$gene), rownames(x))
  if (!length(genes)) stop("No pseudobulk gene symbols matched the expression matrix.")
  if (length(genes) != 39L) warning("Matched ", length(genes), " pseudobulk genes. Check against the manuscript.")
  gene_exp <- x[genes, , drop = FALSE]
  if (anyDuplicated(rownames(x)) || any(!is.finite(gene_exp)))
    stop("Check for duplicate gene symbols or non-finite expression values.")
  expr <- t(gene_exp[rowMeans(gene_exp) > 0, , drop = FALSE])
  if (!ncol(expr)) stop("No expressed candidates.")
  if (any(colnames(expr) %in% c("OS", "OS.time"))) stop("Unexpected outcome column in expression data.")

  # Use the same clinical file as step 2. The first column contains original sample IDs.
  # Keep OS.time in days for the downstream export. Convert only the Cox input to years.
  clinical <- read.delim(cli_file, check.names = FALSE, stringsAsFactors = FALSE)
  if (!all(c("OS.time", "OS") %in% names(clinical))) stop("Expected OS.time and OS.")
  ids <- sub("_(High|Low)$", "", rownames(expr))
  clinical_ids <- trimws(as.character(clinical[[1L]]))
  if (anyNA(clinical_ids) || anyDuplicated(clinical_ids) || anyDuplicated(ids))
    stop("Resolve missing or duplicated sample IDs before fitting.")
  idx <- match(ids, clinical_ids)
  if (anyNA(idx)) stop(sum(is.na(idx)), " unmatched IDs. Check the sample ID format in steps 2 and 3.")
  cli <- clinical[idx, c("OS.time", "OS"), drop = FALSE]
  rownames(cli) <- rownames(expr)
  if (!is.numeric(cli$OS.time) || any(!is.finite(cli$OS.time)) || any(cli$OS.time < 0) ||
      !is.numeric(cli$OS) || !all(cli$OS %in% c(0, 1)) || !any(cli$OS == 1))
    stop("Expected nonnegative follow-up in days and binary OS status with events.")

  # Screen the genes at the original nominal P < 0.05 threshold.
  outcome <- Surv(cli$OS.time / 365, cli$OS)
  results <- do.call(rbind, lapply(colnames(expr), function(g) {
    value <- expr[, g]
    fit <- summary(coxph(outcome ~ value))
    data.frame(id = g, HR = fit$conf.int[1, "exp(coef)"],
               HR.95L = fit$conf.int[1, "lower .95"], HR.95H = fit$conf.int[1, "upper .95"],
               pvalue = fit$coefficients[1, "Pr(>|z|)"], row.names = NULL)
  }))
  if (any(!is.finite(results$pvalue))) stop("Undefined Cox P values. Check candidate expression and model fits.")
  selected <- results[results$pvalue < 0.05, , drop = FALSE]
  if (!nrow(selected)) stop("No genes passed the prespecified threshold.")
  features <- expr[, selected$id, drop = FALSE]
  if (ncol(features) != 34L) warning("Selected ", ncol(features), " genes. Verify the reported candidate count.")
  stopifnot(identical(rownames(features), rownames(cli)), identical(rownames(features), colnames(x)))

  # Reuse the aligned rows for both exports. Never rematch suffixed IDs to the clinical file.
  write.table(rbind(ID = colnames(gene_exp), gene_exp), "GeneExp.txt",
              sep = "\t", quote = FALSE, col.names = FALSE)
  write.table(selected, "uniCox.txt", sep = "\t", row.names = FALSE, quote = FALSE)
  write.csv(selected, "unicox_gene.csv")
  write.csv(data.frame(cli, features, check.names = FALSE), "cli_uniexp.csv")
  write.csv(features, "unigene_exp.csv")
  message("Exported ", nrow(features), " labeled samples and ", ncol(features), " candidate genes.")
})

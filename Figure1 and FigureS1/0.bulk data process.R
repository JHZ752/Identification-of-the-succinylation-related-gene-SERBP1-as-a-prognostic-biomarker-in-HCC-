# TCGA-LIHC, step 1: prepare two gene-by-sample matrices in log2(TPM + 1).
local({
  input_dir <- getwd()
  out <- Sys.getenv("BULK_OUT", unset = file.path(input_dir, "processed", "TCGA_TPM"))
  expr_file <- Sys.getenv("TCGA_EXPR_FILE", file.path(input_dir, "TCGA-LIHC-EXP.csv"))
  cdr_file <- Sys.getenv("TCGA_CDR_FILE", file.path(input_dir, "TCGA-CDR-SupplementalTableS1.xlsx"))
  
  # 1. Read the original STAR table or a lossless Ensembl-level RDS copy.
  if (!file.exists(expr_file)) stop("Missing expression file: ", expr_file)
  if (endsWith(tolower(expr_file), ".rds")) {
    x <- readRDS(expr_file)
  } else {
    d <- data.table::fread(expr_file, sep = "auto", header = TRUE, data.table = FALSE,
                           check.names = FALSE, showProgress = FALSE)
    x <- as.matrix(d[, -1, drop = FALSE])
    rownames(x) <- trimws(as.character(d[[1]]))
    rm(d)
  }
  if (!is.matrix(x) || !is.numeric(x) || is.null(rownames(x)) || is.null(colnames(x)) ||
      !all(grepl("^ENSG[0-9]+", rownames(x))) || anyDuplicated(colnames(x)))
    stop("Expected numeric Ensembl rows and unique TCGA sample columns.")
  
  # 2. Use TCGA-CDR Table S1 only to identify tumors with available OS data.
  if (!file.exists(cdr_file)) {
    cdr_file <- tempfile(fileext = ".xlsx")
    download_cdr <- function() {
      old <- options(timeout = max(600, getOption("timeout")))
      on.exit(options(old))
      download.file("https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81",
                    cdr_file, mode = "wb", quiet = TRUE)
    }
    download_cdr()
  }
  if (unname(tools::md5sum(cdr_file)) != "a4591b2dcee39591f59e5e25a6ce75fa")
    stop("Check the TCGA-CDR Table S1 version.")
  cdr <- readxl::read_excel(cdr_file, sheet = 1, col_types = "text",
                            na = c("", "NA", "#N/A"), .name_repair = "minimal")
  valid <- cdr$type == "LIHC" & cdr$OS %in% c("0", "1") & is.finite(as.numeric(cdr$OS.time))
  participants <- cdr$bcr_patient_barcode[which(valid)]
  ids <- colnames(x)
  tumor <- ids[endsWith(ids, "-01A") & substr(ids, 1, 12) %in% participants]
  normal <- ids[substr(ids, 14, 15) == "11"]
  if (length(tumor) != 368L || length(normal) != 50L || anyDuplicated(substr(tumor, 1, 12)))
    stop("Check sample selection. Found ", length(tumor), " tumors and ", length(normal), " normals.")
  x <- x[, c(tumor, normal), drop = FALSE]
  
  # 3. Check the full gene set before mapping or filtering any rows.
  # This check assumes the source is a complete TPM matrix or its log2(TPM + 1) transform.
  if (!all(is.finite(x)) || any(x < 0)) stop("Invalid expression values.")
  target <- 1e6
  tolerance <- 100
  is_tpm <- all(abs(colSums(x) - target) <= tolerance)
  is_log_tpm <- max(x) <= log2(target + tolerance + 1) &&
    all(abs(colSums(expm1(x * log(2))) - target) <= tolerance)

  if (is_tpm == is_log_tpm) {
    stop("Cannot distinguish TPM from log2(TPM + 1) across all samples. ",
         "Check the Xena units, gene coverage and sample columns.")
  }
  if (is_log_tpm) {
    message("Input is consistent with log2(TPM + 1). Skipping the global log transformation.")
  } else {
    message("Input is consistent with linear TPM. Applying log2(TPM + 1) after gene aggregation.")
  }

  # 4. Map Ensembl IDs and sum duplicate gene symbols in linear TPM units.
  ensembl <- sub("\\.[0-9]+$", "", rownames(x))
  mapping <- AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, keys = unique(ensembl),
                                   keytype = "ENSEMBL", column = "SYMBOL", multiVals = "asNA")
  symbols <- unname(mapping[ensembl])
  keep <- !is.na(symbols) & nzchar(symbols)
  symbols <- symbols[keep]
  x <- x[keep, , drop = FALSE]

  if (is_log_tpm) {
    # Preserve the original Xena values for all uniquely mapped symbols.
    first <- !duplicated(symbols)
    exp_lihc <- x[first, , drop = FALSE]
    rownames(exp_lihc) <- symbols[first]

    # Only repeated symbols need to be back-transformed, summed and logged again.
    repeated <- !first | duplicated(symbols, fromLast = TRUE)
    if (any(repeated)) {
      linear <- expm1(x[repeated, , drop = FALSE] * log(2))
      summed <- rowsum(linear, group = symbols[repeated], reorder = FALSE)
      exp_lihc[rownames(summed), ] <- log2(summed + 1)
    }
  } else {
    exp_lihc <- log2(rowsum(x, group = symbols, reorder = FALSE) + 1)
  }

  # Record the scale on both outputs so downstream scripts can avoid a second log.
  exp_lihc_T <- exp_lihc[, tumor, drop = FALSE]
  attr(exp_lihc, "expression_scale") <- "log2(TPM + 1)"
  attr(exp_lihc_T, "expression_scale") <- "log2(TPM + 1)"
  stopifnot(nrow(exp_lihc) > 0, !anyDuplicated(rownames(exp_lihc)),
            identical(colnames(exp_lihc), c(tumor, normal)))
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save(exp_lihc_T, file = file.path(out, "lihc_T_tpm.RData"), compress = "gzip")
  save(exp_lihc, file = file.path(out, "lihc_NT_tpm.RData"), compress = "gzip")
  message("Saved ", nrow(exp_lihc), " gene symbols in log2(TPM + 1) for 368 tumors and 50 normals in ", out)
})


# ICGC-LIRI-JP: convert linear FPKM/RPKM to log2(TPM + 1).
local({
  input_dir <- getwd()
  out <- Sys.getenv("BULK_OUT", file.path(input_dir, "processed", "ICGC_LIRI_JP"))
  
  dat <- read.delim(file.path(input_dir, "ICGCExp.txt"), row.names = 1,
                    check.names = FALSE, quote = "", comment.char = "")
  x <- as.matrix(dat)
  stopifnot(is.numeric(x), all(is.finite(x)), all(x >= 0), all(colSums(x) > 0))
  
  tpm <- sweep(x, 2, colSums(x), "/") * 1e6
  stopifnot(max(abs(colSums(tpm) - 1e6)) < 0.01)
  exp_icgc_T <- log2(tpm + 1)
  
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save(exp_icgc_T, file = file.path(out, "ICGC_T_log2TPM.RData"))
})

# OEP000321: convert log2(counts + 1) to log2(TPM + 1).
local({
  input_dir <- getwd()
  out <- Sys.getenv("BULK_OUT", file.path(input_dir, "processed", "OEP000321"))
  length_file <- file.path(input_dir, "OEP000321_gene_length.tsv")
  if (!file.exists(length_file)) {
    stop("Missing OEP000321_gene_length.tsv. Supply gene and length_bp from the matching annotation.")
  }
  dat <- readRDS(file.path(input_dir, "OEP000321_exp_T.rds"))
  x <- t(as.matrix(dat))
  stopifnot(is.numeric(x), all(is.finite(x)), all(x >= 0), !is.null(rownames(x)))
  if (max(x) > 50) stop("Verify that the input is log2(counts + 1).")
  
  ref <- read.delim(length_file, check.names = FALSE, quote = "", comment.char = "",
                    colClasses = "character")
  if (!all(c("gene", "length_bp") %in% names(ref))) stop("Expected columns gene and length_bp.")
  genes <- trimws(ref$gene)
  if (anyNA(genes) || any(!nzchar(genes)) || anyDuplicated(genes))
    stop("Gene symbols in the length table must be nonempty and unique.")
  bp <- as.numeric(ref$length_bp[match(rownames(x), genes)])
  invalid <- !is.finite(bp) | bp <= 0
  if (any(invalid))
    stop("Missing or invalid lengths for ", sum(invalid), " genes, including ",
         paste(head(rownames(x)[invalid], 5), collapse = ", "))
  counts <- expm1(x * log(2))
  rpk <- sweep(counts, 1, bp / 1000, "/")
  totals <- colSums(rpk)
  stopifnot(all(is.finite(totals)), all(totals > 0))

  tpm <- sweep(rpk, 2, totals, "/") * 1e6
  stopifnot(max(abs(colSums(tpm) - 1e6)) < 0.01)
  exp_oep_T <- log2(tpm + 1)
  
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  save(exp_oep_T, file = file.path(out, "OEP000321_T_log2TPM.RData"))
})




library(survival)
library(rms)
if (!requireNamespace("regplot", quietly = TRUE)) stop("Install the regplot package.")

risk_file <- "risk.TCGA.txt"
clinical_file <- "clinical.txt"
clinical_encoding <- "GBK"  # Use "UTF-8" if that is the actual file encoding.
output_dir <- "Figure9_nomogram_results"
age_col <- "Age"
sex_col <- "Gender"          
stage_col <- "Stage"
stage_mode <- "auto"         
time_unit <- "years"        
horizons <- c(1, 3, 5)
B <- 1000L
seed <- 20261219L

run_figure9 <- function() {
  old <- options(na.action = "na.fail", datadist = NULL)
  on.exit(options(old), add = TRUE)
  risk <- read.delim(risk_file, row.names = 1, check.names = FALSE,
                     stringsAsFactors = FALSE, quote = "", comment.char = "")
  cli <- read.delim(clinical_file, row.names = 1, check.names = FALSE,
                    stringsAsFactors = FALSE, fileEncoding = clinical_encoding,
                    quote = "", comment.char = "")
  if (!all(c("OS.time", "OS", "riskScore") %in% names(risk))) {
    stop("risk.TCGA.txt must contain OS.time, OS and riskScore.")
  }
  select_col <- function(candidates) {
    hit <- which(tolower(trimws(names(cli))) %in% tolower(candidates))
    if (length(hit) != 1L) stop("Check the clinical column for ",
                                paste(candidates, collapse = "/"),
                                ". Available columns: ", paste(names(cli), collapse = ", "))
    cli[[hit]]
  }
  clean <- function(x) {
    x <- trimws(as.character(x))
    x[tolower(x) %in% c("", "na", "n/a", "unknown", "unknow", "not reported",
                        "not available", "not applicable", "--")] <- NA_character_
    x
  }
  number <- function(x, variable) {
    s <- clean(x)
    z <- suppressWarnings(as.numeric(s))
    if (any(!is.na(s) & !is.finite(z))) stop("Invalid numeric values in ", variable)
    z
  }
  # Accept patient or sample barcodes, but never silently select duplicate patients.
  patient_id <- function(x) {
    x <- toupper(gsub(".", "-", trimws(x), fixed = TRUE))
    if (anyNA(x) || any(!grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}(-|$)", x))) {
      stop("Expected TCGA participant or sample barcodes in the first column.")
    }
    id <- substr(x, 1, 12)
    if (anyDuplicated(id)) stop("Resolve duplicate patient IDs before merging: ",
                                paste(head(unique(id[duplicated(id)])), collapse = ", "))
    id
  }
  rid <- patient_id(rownames(risk))
  cid <- patient_id(rownames(cli))
  idx <- match(rid, cid)
  if (all(is.na(idx))) stop("No matched TCGA patient IDs.")
  
  # Figure 9J uses <65 vs >=65. Do not guess the meaning of binary numeric codes.
  a <- gsub("[[:space:]]", "", clean(select_col(age_col)[idx]))
  a <- gsub("\u2265", ">=", a, fixed = TRUE)
  if (!all(is.na(a) | a %in% c("<65", ">=65"))) {
    years <- number(a, "Age (expected years or <65/>=65)")
    if (any(years < 0 | years > 120, na.rm = TRUE) ||
        all(is.na(years) | years %in% c(0, 1, 2))) {
      stop("Supply age in years or verified <65 and >=65 labels.")
    }
    a <- ifelse(years < 65, "<65", ">=65")
  }
  age <- factor(a, levels = c("<65", ">=65"))
  gender <- factor(tolower(clean(select_col(unique(c(sex_col, "Sex")))[idx])))
  st <- clean(select_col(stage_col)[idx])
  # Preserve numeric stages 1-4 as one ordinal predictor in auto mode.
  # Text labels are treated as categories. Set stage_mode to match the original model.
  if (!stage_mode %in% c("auto", "numeric", "factor")) stop("Invalid stage_mode.")
  numeric_stage <- stage_mode == "numeric" ||
    (stage_mode == "auto" && all(is.na(st) | st %in% as.character(1:4)))
  if (numeric_stage) {
    if (!all(is.na(st) | st %in% as.character(1:4))) {
      stop("Numeric stage must be coded 1, 2, 3, 4. Verify the original clinical coding.")
    }
    stage <- as.numeric(st)
  } else {
    stage <- factor(st)
  }
  
  scale_time <- switch(time_unit, years = 1, days = 365, months = 12,
                       stop("time_unit must be years, days or months."))
  dat <- data.frame(futime = number(risk$OS.time, "OS.time") / scale_time,
                    fustat = number(risk$OS, "OS"),
                    riskScore = number(risk$riskScore, "riskScore"),
                    Age = age, Gender = gender, Stage = stage, row.names = rid)
  if (!all(is.na(dat$fustat) | dat$fustat %in% c(0, 1)) ||
      any(dat$futime < 0, na.rm = TRUE)) stop("Check OS (0 = censored, 1 = death) and follow-up.")
  keep <- !is.na(idx) & complete.cases(dat)
  rt <- droplevels(dat[keep, , drop = FALSE])
  if (nlevels(rt$Age) != 2L || nlevels(rt$Gender) != 2L ||
      length(unique(rt$Stage)) < 2L || length(unique(rt$riskScore)) < 2L) {
    stop("Check the clinical coding and availability of all four predictors.")
  }
  if (!any(rt$fustat == 1) || max(rt$futime) < max(horizons)) {
    stop("Insufficient follow-up or events. Check the survival time units.")
  }
  message("Risk records: ", nrow(risk), ", matched: ", sum(!is.na(idx)),
          ", complete cases: ", nrow(rt), ", deaths: ", sum(rt$fustat))
  print(table(rt$Age))
  print(table(rt$Gender))
  print(table(rt$Stage))
  message("Stage coding: ", if (numeric_stage) "numeric" else "factor")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  out <- function(name) file.path(output_dir, name)
  write.csv(data.frame(input_n = nrow(risk), unmatched_n = sum(is.na(idx)),
                       incomplete_matched_n = sum(!is.na(idx) & !keep),
                       analysis_n = nrow(rt), deaths = sum(rt$fustat),
                       stage_coding = if (numeric_stage) "numeric" else "factor",
                       time_unit = time_unit, bootstrap_B = B, seed = seed),
            out("analysis_summary.csv"), row.names = FALSE)
  
  # Figure 9J. Use the same complete cases, formula and tie handling in both engines.
  model_formula <- Surv(futime, fustat) ~ Age + Gender + Stage + riskScore
  fit <- survival::coxph(model_formula, data = rt, ties = "efron",
                         model = TRUE, x = TRUE, y = TRUE, singular.ok = FALSE)
  lp <- as.numeric(fit$linear.predictors)
  if (any(!is.finite(lp))) stop("Non-finite fitted values in the nomogram model.")
  write.csv(data.frame(term = names(coef(fit)), coefficient = unname(coef(fit)),
                       HR = unname(exp(coef(fit)))),
            out("nomogram_coefficients.csv"), row.names = FALSE)
  
  set.seed(seed)
  m <- max(1L, floor(nrow(rt) / 3L))
  models <- vector("list", length(horizons))
  curves <- vector("list", length(horizons))
  names(models) <- names(curves) <- paste0(horizons, "y")
  for (i in seq_along(horizons)) {
    u <- horizons[i]
    f <- rms::cph(model_formula, data = rt, method = "efron", x = TRUE, y = TRUE,
                  surv = TRUE, time.inc = u, singular.ok = FALSE)
    if (isTRUE(f$fail)) stop("cph failed at ", u, " years.")
    lp2 <- as.numeric(f$linear.predictors)
    # cph and coxph can use different reference points for centering.
    if (length(lp2) != length(lp) || any(!is.finite(lp2)) ||
        max(abs((lp2 - mean(lp2)) - (lp - mean(lp)))) > 1e-5) {
      stop("The nomogram and calibration models disagree. Check predictor coding and fit.")
    }
    models[[i]] <- f
    message("Calibrating at ", u, " year(s), B = ", B)
    cal <- rms::calibrate(f, cmethod = "KM", method = "boot", u = u, m = m, B = B)
    saveRDS(cal, out(paste0("calibration_", u, "y.rds")))
    if (!all(c("mean.predicted", "KM", "KM.corrected") %in% colnames(cal))) {
      stop("Inspect the saved calibration object. Returned columns: ",
           paste(colnames(cal), collapse = ", "))
    }
    curves[[i]] <- data.frame(years = u, predicted = cal[, "mean.predicted"],
                              apparent_KM = cal[, "KM"],
                              corrected_KM = cal[, "KM.corrected"],
                              at_risk = sum(rt$futime >= u))
  }
  points_table <- do.call(rbind, curves)
  write.csv(points_table, out("calibration_points.csv"), row.names = FALSE)
  if (any(!is.finite(points_table$corrected_KM)) ||
      any(!is.finite(points_table$predicted))) {
    stop("Missing calibration estimates. Review group sizes and follow-up before plotting.")
  }
  
  # The exported relative risk is descriptive only. It is never a calibration input.
  risk_out <- data.frame(patient_id = rownames(rt), rt,
                         relative_risk = as.numeric(predict(fit, type = "risk")),
                         check.names = FALSE)
  write.table(risk_out, out("nomoRisk.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
  
  pdf(out("nomogram.pdf"), width = 10, height = 7)
  tryCatch({
    regplot::regplot(fit, plots = c("density", "boxes"), clickable = FALSE,
                     title = "", points = TRUE, droplines = TRUE,
                     observation = rt[1, , drop = FALSE], rank = "sd",
                     failtime = horizons, prfail = FALSE)
  }, finally = dev.off())
  
  # Plot only bootstrap optimism-corrected estimates, on a probability scale.
  cols <- c("#00468B", "#EC0000", "#E69F00")
  pdf(out("calibration.pdf"), width = 5.5, height = 5.5)
  tryCatch({
    par(mar = c(4.5, 4.7, 1, 1), pty = "s", las = 1)
    plot(NA_real_, NA_real_, type = "n", xlim = c(0, 1),
         ylim = range(c(0, 1, points_table$corrected_KM)),
         xlab = "Nomogram-predicted OS probability",
         ylab = "Bootstrap-corrected OS probability", xaxs = "i", yaxs = "i")
    abline(0, 1, col = "grey55", lty = 2, lwd = 1.4)
    for (i in seq_along(curves)) {
      tab <- curves[[i]]
      tab <- tab[order(tab$predicted), , drop = FALSE]
      lines(tab$predicted, tab$corrected_KM, type = "b", pch = 15 + i,
            col = cols[i], lwd = 1.8)
    }
    legend("bottomright", legend = paste0(horizons, "-year"), col = cols,
           pch = 16:18, lty = 1, lwd = 1.8, bty = "n")
  }, finally = dev.off())
  writeLines(capture.output(sessionInfo()), out("sessionInfo.txt"))
  message("Results saved to ", normalizePath(output_dir))
  invisible(list(nomogram = fit, calibration_models = models, points = points_table))
}

figure9 <- run_figure9()

# Clinical characteristics in high- and low-risk groups
# Inputs: risk.train.txt and TCGA-LIHC.GDC_phenotype.tsv
# Usage: Rscript clinical_pie.R [input_directory] [output_directory]

recoverPathEncoding <- function(paths) {
  if (.Platform$OS.type == "windows") {
    # Rscript can supply UTF-8 paths marked as unknown under the Windows C locale.
    fallback <- !file.exists(paths) & validUTF8(paths) & Encoding(paths) == "unknown"
    Encoding(paths[fallback]) <- "UTF-8"
  }
  paths
}
args <- recoverPathEncoding(commandArgs(trailingOnly = TRUE))
scriptFiles <- recoverPathEncoding(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)))
sourceFiles <- rev(unlist(lapply(sys.frames(), function(frame) {
  get0("ofile", envir = frame, inherits = FALSE)
})))
sourceFiles <- recoverPathEncoding(as.character(sourceFiles))
inputFiles <- c("risk.TCGA.txt", "TCGA-LIHC.GDC_phenotype.tsv")
candidateDirs <- if (length(args)) args[1L] else {
  unique(c(dirname(c(sourceFiles, scriptFiles)), getwd()))
}
hasInputs <- vapply(candidateDirs, function(dir) {
  all(file.exists(file.path(dir, inputFiles)))
}, logical(1))
if (!any(hasInputs)) stop("Cannot find both input files in: ", paste(candidateDirs, collapse = ", "))
inputDir <- candidateDirs[which(hasInputs)[1L]]
outputDir <- if (length(args) >= 2L) args[2L] else inputDir
if (!dir.exists(outputDir) && !dir.create(outputDir, recursive = TRUE)) {
  stop("Cannot create output directory: ", outputDir)
}
outputPdf <- file.path(outputDir, "pieTable.pdf")
outputStats <- file.path(outputDir, "clinical_group_statistics.txt")

risk <- read.delim(file.path(inputDir, inputFiles[1L]), row.names = 1L,
                   check.names = FALSE, stringsAsFactors = FALSE)
clinical <- read.delim(file.path(inputDir, inputFiles[2L]), check.names = FALSE,
                       stringsAsFactors = FALSE, quote = "", comment.char = "")

clinicalVars <- c("Event", "Gender", "Age", "AFP", "Grade", "Vascular.invasion",
                  "T", "TNM.stage")
required <- c("submitter_id.samples", "vital_status.demographic", "gender.demographic",
              "age_at_initial_pathologic_diagnosis", "age_at_index.demographic",
              "fetoprotein_outcome_value", "neoplasm_histologic_grade",
              "vascular_tumor_cell_type", "pathologic_T", "tumor_stage.diagnoses")
missingCols <- setdiff(required, names(clinical))
if (length(missingCols)) stop("Clinical table lacks: ", paste(missingCols, collapse = ", "))
if (!"Risk" %in% names(risk)) stop("risk.train.txt lacks the Risk column.")

cleanValue <- function(x) {
  x <- trimws(as.character(x))
  missing <- c("", "na", "n/a", "unknown", "unknow", "not reported", "not available",
               "[not available]", "[not reported]", "not applicable", "--", "[discrepancy]")
  x[tolower(x) %in% missing] <- NA_character_
  x
}

# Match TCGA primary tumor samples to the 12-character patient barcodes in the risk file.
sampleIDs <- toupper(trimws(clinical[["submitter_id.samples"]]))
isPrimary <- !is.na(sampleIDs) & substr(sampleIDs, 14L, 15L) == "01"
if ("sample_type.samples" %in% names(clinical)) {
  isPrimary <- isPrimary |
    (!is.na(clinical[["sample_type.samples"]]) & trimws(clinical[["sample_type.samples"]]) == "Primary Tumor")
}
patientIDs <- substr(sampleIDs, 1L, 12L)
riskIDs <- substr(toupper(trimws(rownames(risk))), 1L, 12L)
if (anyDuplicated(riskIDs)) stop("The risk file has more than one record per patient.")
selected <- which(isPrimary & patientIDs %in% riskIDs)
if (anyDuplicated(patientIDs[selected])) {
  stop("The clinical file has more than one primary tumor record for a matched patient.")
}
matched <- match(riskIDs, patientIDs[selected])
keep <- !is.na(matched)
if (!any(keep)) stop("No risk-group patients matched the primary tumor clinical records.")
clinical <- clinical[selected[matched[keep]], , drop = FALSE]
riskGroup <- factor(tolower(cleanValue(risk$Risk[keep])), c("high", "low"), c("High", "Low"))
if (anyNA(riskGroup)) stop("Matched risk-group labels must be High or Low.")
if (any(table(riskGroup) == 0L)) stop("Both High and Low risk groups must contain samples.")
if (any(!keep)) message("Risk-group patients without matched primary tumor records: ", sum(!keep))

age <- suppressWarnings(as.numeric(cleanValue(clinical[["age_at_initial_pathologic_diagnosis"]])))
ageFallback <- suppressWarnings(as.numeric(cleanValue(clinical[["age_at_index.demographic"]])))
age[is.na(age)] <- ageFallback[is.na(age)]
afp <- suppressWarnings(as.numeric(cleanValue(clinical[["fetoprotein_outcome_value"]])))
grade <- toupper(cleanValue(clinical[["neoplasm_histologic_grade"]]))
vascular <- tolower(cleanValue(clinical[["vascular_tumor_cell_type"]]))
vascular[vascular %in% c("micro", "macro")] <- "yes"
vascular[vascular %in% "none"] <- "no"
tStage <- sub("^(T[1-4])[A-Z]$", "\\1", toupper(cleanValue(clinical[["pathologic_T"]])))
tnmStage <- sub("^STAGE[[:space:]]+(IV|III|II|I)[ABC]?$", "\\1",
                toupper(cleanValue(clinical[["tumor_stage.diagnoses"]])))

# Use the same age and AFP cutoffs as the adjacent clinical analysis in this project.
dat <- data.frame(
  Risk = riskGroup,
  Event = factor(tolower(cleanValue(clinical[["vital_status.demographic"]])),
                 levels = c("alive", "dead"), labels = c("Alive", "Dead")),
  Gender = factor(tolower(cleanValue(clinical[["gender.demographic"]])),
                  levels = c("female", "male"), labels = c("Female", "Male")),
  Age = factor(ifelse(age < 65, "<65", ">=65"), levels = c("<65", ">=65")),
  AFP = factor(ifelse(afp <= 20, "<=20 ng/mL", ">20 ng/mL"),
               levels = c("<=20 ng/mL", ">20 ng/mL")),
  Grade = factor(grade, levels = paste0("G", 1:4)),
  Vascular.invasion = factor(vascular, levels = c("no", "yes"), labels = c("No", "Yes")),
  T = factor(tStage, levels = paste0("T", 1:4)),
  TNM.stage = factor(tnmStage, levels = c("I", "II", "III", "IV"))
)

colorList <- list(
  Event = c("#D9D9D9", "#1E1E1B"),
  Gender = c("#D9EAF7", "#2C7FB8"),
  Age = c("#F2B6A8", "#C0392B"),
  AFP = c("#B7E1C1", "#1B8A4B"),
  Grade = c("#F2EBE5", "#E9C6AD", "#D99A72", "#A66039"),
  Vascular.invasion = c("#C5C2E8", "#6C6BB0"),
  T = c("#EEF0D8", "#D5D7A8", "#A4AC68", "#697735"),
  TNM.stage = c("#E7D9E8", "#C6A5C8", "#A16AA4", "#71366F")
)
displayNames <- c(Event = "Event", Gender = "Gender", Age = "Age", AFP = "AFP", Grade = "Grade",
                  Vascular.invasion = "Vascular\ninvasion", T = "T stage", TNM.stage = "TNM stage")

# Each clinical feature uses its available cases. The risk-group headers show full cohort sizes.
groupLevels <- levels(dat$Risk)
groupTotals <- table(dat$Risk)
countTables <- setNames(lapply(clinicalVars, function(v) table(dat$Risk, dat[[v]])),
                        clinicalVars)
stats <- do.call(rbind, lapply(clinicalVars, function(v) {
  counts <- countTables[[v]]
  available <- rowSums(counts)
  tab <- counts[available > 0L, colSums(counts) > 0L, drop = FALSE]
  p <- NA_real_
  method <- "Not testable"
  if (all(dim(tab) >= 2L)) {
    chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
    if (any(chi$expected < 5)) {
      p <- fisher.test(tab)$p.value
      method <- "Fisher's exact test"
    } else {
      p <- chi$p.value
      method <- "Pearson chi-square test"
    }
  }
  data.frame(
    Variable = v, Method = method, P.value = p,
    N.High = unname(available["High"]), N.Low = unname(available["Low"]),
    Missing.High = unname(groupTotals["High"] - available["High"]),
    Missing.Low = unname(groupTotals["Low"] - available["Low"])
  )
}))

formatP <- function(p) {
  if (is.na(p)) return("NA")
  if (p < 0.001) return("<0.001")
  sprintf("%.3f", p)
}
stats$P.display <- vapply(stats$P.value, formatP, character(1))
write.table(stats, outputStats, sep = "\t", row.names = FALSE, quote = FALSE)

blankPanel <- function(label = "", cex = 1.2, font = 1) {
  par(mar = c(0, 0, 0, 0), xaxs = "i", yaxs = "i")
  plot.new()
  plot.window(xlim = c(0, 1), ylim = c(0, 1))
  rect(0, 0, 1, 1, col = "white", border = NA)
  text(0.5, 0.5, label, cex = cex, font = font)
}

donutPanel <- function(counts, colors) {
  par(mar = c(0.05, 0.05, 0.05, 0.05))
  if (sum(counts) == 0) {
    plot.new()
    return(invisible(NULL))
  }
  pie(counts, col = colors, border = "white", labels = NA,
      radius = 0.95, init.angle = 90)
  symbols(0, 0, circles = 0.52, inches = FALSE,
          fg = "white", bg = "white", add = TRUE)
}

makePieTable <- function() {
  pdf(outputPdf, width = 16, height = 7, onefile = TRUE)
  on.exit(dev.off(), add = TRUE)

  nClinical <- length(clinicalVars)
  nColumns <- nClinical + 1
  layoutMatrix <- rbind(
    seq_len(nColumns),
    nColumns + seq_len(nColumns),
    2 * nColumns + seq_len(nColumns),
    3 * nColumns + seq_len(nColumns),
    4 * nColumns + seq_len(nColumns)
  )
  layout(
    layoutMatrix,
    widths = c(1.25, rep(1, nClinical)),
    heights = c(0.65, 1.8, 1.8, 0.65, 0.9)
  )

  blankPanel("Group", cex = 1.25, font = 2)
  for (v in clinicalVars) {
    blankPanel(displayNames[[v]], cex = 1.0, font = 2)
  }

  for (g in groupLevels) {
    blankPanel(paste0(g, "\n(n = ", groupTotals[[g]], ")"), cex = 1.15, font = 2)
    for (v in clinicalVars) {
      donutPanel(countTables[[v]][g, ], colorList[[v]])
    }
  }

  blankPanel("P value", cex = 1.05, font = 2)
  for (v in clinicalVars) {
    pText <- stats$P.display[stats$Variable == v]
    pLabel <- if (startsWith(pText, "<")) {
      paste0("p ", pText)
    } else {
      paste0("p = ", pText)
    }
    blankPanel(pLabel, cex = 0.95)
  }

  blankPanel("")
  for (v in clinicalVars) {
    par(mar = c(0, 0, 0, 0))
    plot.new()
    legend(
      "center",
      legend = levels(dat[[v]]),
      fill = colorList[[v]],
      border = NA,
      bty = "n",
      cex = 0.72,
      x.intersp = 0.35,
      y.intersp = 0.85
    )
  }
}

makePieTable()
message("Saved: ", normalizePath(outputPdf))
message("Saved: ", normalizePath(outputStats))

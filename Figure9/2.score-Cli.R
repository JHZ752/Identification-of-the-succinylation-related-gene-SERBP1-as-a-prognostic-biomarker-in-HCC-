# Plot risk composition and risk-score distributions for every clinical feature.
library(plyr)
library(ggplot2)
library(ggpubr)

cliFile <- "TCGA-LIHC.GDC_phenotype.tsv"
scoreFile <- "risk.TCGA.txt"
outDir <- "all_clinical_plots"
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)

rawCli <- read.delim(cliFile, header = TRUE, check.names = FALSE,
                     stringsAsFactors = FALSE, quote = "", comment.char = "")
score <- read.table(scoreFile, header = TRUE, sep = "\t", check.names = FALSE,
                    row.names = 1, stringsAsFactors = FALSE)

# GDC phenotype uses sample-level barcodes (for example TCGA-XX-XXXX-01A),
# whereas risk.train.txt uses 12-character patient barcodes.
idCol <- "submitter_id.samples"
if (!idCol %in% colnames(rawCli)) stop("Clinical file lacks: ", idCol)
rawCli$.patient_id <- substr(rawCli[[idCol]], 1, 12)
if ("sample_type.samples" %in% colnames(rawCli)) {
  isTumor <- rawCli$sample_type.samples == "Primary Tumor" |
    grepl("-01[A-Z]$", rawCli[[idCol]])
  rawCli <- rawCli[!is.na(isTumor) & isTumor, , drop = FALSE]
}
rawCli <- rawCli[!duplicated(rawCli$.patient_id) & rawCli$.patient_id != "", , drop = FALSE]
rownames(rawCli) <- rawCli$.patient_id

clean_value <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("", "na", "n/a", "unknown", "unknow", "not reported",
                      "not available", "[not available]", "[not reported]")] <- NA
  x
}
pick_first <- function(candidates) {
  hit <- candidates[candidates %in% colnames(rawCli)]
  if (length(hit) == 0) return(rep(NA_character_, nrow(rawCli)))
  rawCli[[hit[1]]]
}

age <- suppressWarnings(as.numeric(clean_value(pick_first(c(
  "age_at_initial_pathologic_diagnosis", "age_at_index.demographic"
)))))
tumor_stage <- tolower(clean_value(pick_first("tumor_stage.diagnoses")))
pathologic_T <- toupper(clean_value(pick_first("pathologic_T")))
grade_raw <- toupper(clean_value(pick_first(c("neoplasm_histologic_grade", "tumor_grade.diagnoses"))))
AFP <- suppressWarnings(as.numeric(clean_value(pick_first("fetoprotein_outcome_value"))))
BMI <- suppressWarnings(as.numeric(clean_value(pick_first("bmi.exposures"))))

Stage <- ifelse(grepl("stage iv", tumor_stage), "Stage IV",
         ifelse(grepl("stage iii", tumor_stage), "Stage III",
         ifelse(grepl("stage ii", tumor_stage), "Stage II",
         ifelse(grepl("stage i", tumor_stage), "Stage I", NA_character_))))
T_stage <- ifelse(grepl("^T1", pathologic_T), "T1",
           ifelse(grepl("^T2", pathologic_T), "T2",
           ifelse(grepl("^T3", pathologic_T), "T3",
           ifelse(grepl("^T4", pathologic_T), "T4", NA_character_))))
Grade <- ifelse(grepl("G1", grade_raw), "G1",
         ifelse(grepl("G2", grade_raw), "G2",
         ifelse(grepl("G3", grade_raw), "G3",
         ifelse(grepl("G4", grade_raw), "G4", NA_character_))))

cli <- data.frame(
  Gender = tools::toTitleCase(tolower(clean_value(pick_first("gender.demographic")))),
  Age = ifelse(is.na(age), NA, ifelse(age < 60, "<60", ">=60")),
  Stage = Stage,
  Stage_group = ifelse(Stage %in% c("Stage I", "Stage II"), "Stage I-II",
                       ifelse(Stage %in% c("Stage III", "Stage IV"), "Stage III-IV", NA)),
  T_stage = T_stage,
  T_group = ifelse(T_stage %in% c("T1", "T2"), "T1-2",
                   ifelse(T_stage %in% c("T3", "T4"), "T3-4", NA)),
  Grade = Grade,
  Vascular_invasion = clean_value(pick_first("vascular_tumor_cell_type")),
  Vascular_invasion_group = ifelse(
    clean_value(pick_first("vascular_tumor_cell_type")) == "None", "No", "Yes"
  ),
  Child_Pugh = clean_value(pick_first("child_pugh_classification_grade")),
  Cancer_status = tools::toTitleCase(tolower(clean_value(pick_first("person_neoplasm_cancer_status")))),
  AFP_group = ifelse(is.na(AFP), NA, ifelse(AFP <= 20, "<=20 ng/mL", ">20 ng/mL")),
  BMI_group = ifelse(is.na(BMI), NA, ifelse(BMI < 24, "<24", ">=24")),
  row.names = rawCli$.patient_id,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cli$Stage <- factor(cli$Stage, levels = c("Stage I", "Stage II", "Stage III", "Stage IV"))
cli$T_stage <- factor(cli$T_stage, levels = c("T1", "T2", "T3", "T4"))
cli$Grade <- factor(cli$Grade, levels = c("G1", "G2", "G3", "G4"))
cli$Stage_group <- factor(cli$Stage_group, levels = c("Stage I-II", "Stage III-IV"))
cli$T_group <- factor(cli$T_group, levels = c("T1-2", "T3-4"))
cli$Age <- factor(cli$Age, levels = c("<60", ">=60"))
cli$AFP_group <- factor(cli$AFP_group, levels = c("<=20 ng/mL", ">20 ng/mL"))
cli$BMI_group <- factor(cli$BMI_group, levels = c("<24", ">=24"))
cli$Gender <- factor(cli$Gender, levels = c("Female", "Male"))
cli$Vascular_invasion <- factor(cli$Vascular_invasion, levels = c("None", "Micro", "Macro"))
cli$Vascular_invasion_group <- factor(cli$Vascular_invasion_group, levels = c("No", "Yes"))
cli$Child_Pugh <- factor(cli$Child_Pugh, levels = c("A", "B", "C"))
cli$Cancer_status <- factor(cli$Cancer_status, levels = c("Tumor Free", "With Tumor"))

if (!all(c("Risk", "riskScore") %in% colnames(score))) {
  stop("risk.train.txt must contain columns: Risk and riskScore")
}
sameSample <- intersect(rownames(score), rownames(cli))
if (length(sameSample) == 0) stop("No matching sample IDs were found.")
rt <- cbind(score[sameSample, , drop = FALSE], cli[sameSample, , drop = FALSE])

clinicalTraits <- colnames(cli)
if (length(clinicalTraits) == 0) stop("No clinical features are available.")
writeLines(clinicalTraits, file.path(outDir, "included_clinical_features.txt"))

baseCols <- c("#3474B5", "#EF766D", "#FFB000", "#6E568C", "#7CC767",
              "#00A087", "#3C5488", "#F39B7F", "#8491B4", "#91D1C2")
make_cols <- function(n) {
  if (n <= length(baseCols)) baseCols[seq_len(n)] else colorRampPalette(baseCols)(n)
}
safe_name <- function(x) {
  x <- gsub("[\\\\/:*?\"<>|]", "_", x)
  gsub("[[:space:]]+", "_", x)
}
format_p <- function(p) {
  if (is.na(p)) "p=NA" else if (p < 0.001) "p<0.001" else paste0("p=", sprintf("%.03f", p))
}

for (trait in clinicalTraits) {
  message("Plotting clinical feature: ", trait)
  traitSource <- rt[[trait]]
  orderedTraitLevels <- if (is.factor(traitSource)) levels(traitSource) else unique(as.character(traitSource))
  plotData <- data.frame(
    trait = trimws(as.character(rt[[trait]])),
    Risk = as.character(rt$Risk),
    riskScore = suppressWarnings(as.numeric(rt$riskScore)),
    stringsAsFactors = FALSE
  )
  invalid <- is.na(plotData$trait) | plotData$trait == "" |
    tolower(plotData$trait) %in% c("unknown", "unknow", "na", "n/a", "not available")
  plotData <- plotData[!invalid & !is.na(plotData$Risk), , drop = FALSE]

  traitLevels <- orderedTraitLevels[orderedTraitLevels %in% plotData$trait]
  riskLevels <- intersect(c("Low", "High"), unique(plotData$Risk))
  riskLevels <- c(riskLevels, setdiff(unique(plotData$Risk), riskLevels))
  if (nrow(plotData) == 0 || length(traitLevels) < 2 || length(riskLevels) < 2) {
    message("  Skipped: fewer than two valid clinical groups or risk groups.")
    next
  }
  plotData$trait <- factor(plotData$trait, levels = traitLevels)
  plotData$Risk <- factor(plotData$Risk, levels = riskLevels)
  traitCols <- make_cols(length(traitLevels)); names(traitCols) <- traitLevels

  pRaw <- tryCatch(suppressWarnings(chisq.test(table(plotData$trait, plotData$Risk))$p.value),
                   error = function(e) NA_real_)
  df <- as.data.frame(table(plotData$trait, plotData$Risk))
  colnames(df) <- c("trait", "Risk", "Freq")
  df <- ddply(df, .(Risk), transform,
              percent = if (sum(Freq) == 0) 0 else Freq / sum(Freq) * 100)
  df$label <- ifelse(df$Freq == 0, "", paste0(sprintf("%.0f", df$percent), "%"))

  pBar <- ggplot(df, aes(Risk, percent, fill = trait)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 5) +
    scale_fill_manual(values = traitCols, drop = FALSE) +
    labs(x = "Risk", y = "Percent", title = paste0(trait, " (", format_p(pRaw), ")"), fill = trait) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5, size = 14),
          axis.text = element_text(size = 12), axis.title = element_text(size = 14))
  ggsave(file.path(outDir, paste0(safe_name(trait), "_barplot.pdf")),
         pBar, width = 4.5, height = 5.5)

  boxData <- plotData[!is.na(plotData$riskScore), , drop = FALSE]
  presentLevels <- levels(droplevels(boxData$trait))
  if (length(presentLevels) >= 2) {
    pBox <- ggboxplot(boxData, x = "trait", y = "riskScore", fill = "trait",
                      xlab = trait, ylab = "Risk score", legend.title = trait,
                      palette = unname(traitCols[presentLevels])) +
      stat_compare_means(comparisons = combn(presentLevels, 2, simplify = FALSE)) +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
    ggsave(file.path(outDir, paste0(safe_name(trait), "_boxplot.pdf")),
           pBox, width = max(4.5, 0.8 * length(presentLevels) + 2), height = 5.5)
  }
}

message("Finished. Plots were saved in: ", normalizePath(outDir))

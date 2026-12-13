# ============================================================
# TCGA-LIHC Succinylation score vs clinical characteristics
# Uses only files already present in this directory:
#   Succinylation.gmt
#   TCGA-LIHC.htseq_fpkm.tsv
#   TCGA-LIHC.GDC_phenotype.tsv
# Only Primary Tumor samples are retained for clinical boxplots.
# ============================================================

rm(list = ls())
gc()

options(stringsAsFactors = FALSE)

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(GSVA)
})

# ---------- 1. Paths ----------
script_dir <- tryCatch({
  normalizePath(dirname(sys.frame(1)$ofile), winslash = "/", mustWork = TRUE)
}, error = function(e) normalizePath(getwd(), winslash = "/", mustWork = TRUE))
setwd(script_dir)

expr_file <- "TCGA-LIHC.htseq_fpkm.tsv"
clinical_file <- "TCGA-LIHC.GDC_phenotype.tsv"
gmt_file <- "Succinylation.gmt"
output_dir <- file.path(script_dir, "Succinylation_clinical_boxplots")
dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

required_files <- c(expr_file, clinical_file, gmt_file)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0) {
  stop("Missing required files: ", paste(missing_files, collapse = ", "))
}

# ---------- 2. Read the gene set ----------
gmt_fields <- strsplit(readLines(gmt_file, warn = FALSE)[1], "\t", fixed = FALSE)[[1]]
if (length(gmt_fields) < 3) stop("The GMT file contains no usable genes.")
signature_name <- gmt_fields[1]
signature_genes <- unique(toupper(trimws(gmt_fields[-c(1, 2)])))
# The supplied GMT has no description field: if the second field is a gene, retain it.
if (toupper(gmt_fields[2]) %in% keys(org.Hs.eg.db, keytype = "SYMBOL")) {
  signature_genes <- unique(c(toupper(gmt_fields[2]), signature_genes))
}
signature_genes <- signature_genes[nzchar(signature_genes)]
message("Signature: ", signature_name, "; genes in GMT: ", length(signature_genes))

# ---------- 3. Read expression and map Ensembl IDs to symbols ----------
message("Reading TCGA-LIHC FPKM matrix (this may take several minutes)...")
expr_dt <- data.table::fread(expr_file, data.table = FALSE, check.names = FALSE)
if (ncol(expr_dt) < 2) stop("Expression file has fewer than two columns.")

ensembl_raw <- as.character(expr_dt[[1]])
ensembl_id <- sub("\\..*$", "", ensembl_raw)
gene_map <- AnnotationDbi::mapIds(
  org.Hs.eg.db,
  keys = unique(ensembl_id),
  keytype = "ENSEMBL",
  column = "SYMBOL",
  multiVals = "first"
)
gene_symbol <- unname(gene_map[ensembl_id])

expr_mat <- as.matrix(expr_dt[, -1, drop = FALSE])
storage.mode(expr_mat) <- "numeric"
rm(expr_dt)
gc()

keep_gene <- !is.na(gene_symbol) & nzchar(gene_symbol)
expr_mat <- expr_mat[keep_gene, , drop = FALSE]
rownames(expr_mat) <- toupper(gene_symbol[keep_gene])

# Collapse duplicated symbols by mean expression.
expr_mat <- limma::avereps(expr_mat, ID = rownames(expr_mat))
matched_genes <- intersect(signature_genes, rownames(expr_mat))
writeLines(matched_genes, file.path(output_dir, "01_matched_signature_genes.txt"))
writeLines(setdiff(signature_genes, matched_genes),
           file.path(output_dir, "02_unmatched_signature_genes.txt"))
message("Signature genes matched to expression matrix: ", length(matched_genes),
        "/", length(signature_genes))
if (length(matched_genes) < 5) {
  stop("Fewer than five signature genes matched. Please check gene identifiers.")
}

# ---------- 4. ssGSEA score ----------
gene_sets <- setNames(list(matched_genes), signature_name)
message("Calculating ssGSEA score...")
if ("ssgseaParam" %in% getNamespaceExports("GSVA")) {
  ssgsea_par <- GSVA::ssgseaParam(
    exprData = expr_mat,
    geneSets = gene_sets,
    minSize = 5,
    maxSize = 500,
    normalize = TRUE
  )
  score_mat <- GSVA::gsva(ssgsea_par, verbose = TRUE)
} else {
  score_mat <- GSVA::gsva(
    expr = expr_mat,
    gset.idx.list = gene_sets,
    method = "ssgsea",
    kcdf = "Gaussian",
    min.sz = 5,
    max.sz = 500,
    abs.ranking = TRUE,
    verbose = TRUE
  )
}
rm(expr_mat)
gc()

score_raw <- as.numeric(score_mat[1, ])
names(score_raw) <- colnames(score_mat)
score_scaled <- if (diff(range(score_raw, na.rm = TRUE)) == 0) {
  rep(0, length(score_raw))
} else {
  (score_raw - min(score_raw, na.rm = TRUE)) /
    diff(range(score_raw, na.rm = TRUE))
}

score_df <- data.frame(
  sample_id = names(score_raw),
  patient_id = substr(names(score_raw), 1, 12),
  sample_code = suppressWarnings(as.integer(substr(names(score_raw), 14, 15))),
  Succinylation_score_raw = score_raw,
  Succinylation_score = score_scaled,
  stringsAsFactors = FALSE,
  check.names = FALSE
)
write.csv(score_df, file.path(output_dir, "03_all_samples_Succinylation_scores.csv"),
          row.names = FALSE)

# ---------- 5. Read phenotype and retain tumor samples ----------
clinical <- data.table::fread(clinical_file, data.table = FALSE,
                              check.names = FALSE, na.strings = c("", "NA", "not reported", "Not Reported"))

pick_first <- function(df, candidates, default = NA_character_) {
  hit <- candidates[candidates %in% colnames(df)]
  if (length(hit) == 0) return(rep(default, nrow(df)))
  as.character(df[[hit[1]]])
}

clinical_clean <- data.frame(
  sample_id = pick_first(clinical, c("submitter_id.samples")),
  patient_id = pick_first(clinical, c("submitter_id")),
  sample_type = pick_first(clinical, c("sample_type.samples")),
  age = suppressWarnings(as.numeric(pick_first(clinical, c(
    "age_at_initial_pathologic_diagnosis", "age_at_index.demographic"
  )))),
  gender = pick_first(clinical, c("gender.demographic")),
  tumor_stage = pick_first(clinical, c("tumor_stage.diagnoses")),
  pathologic_T = pick_first(clinical, c("pathologic_T")),
  pathologic_N = pick_first(clinical, c("pathologic_N")),
  pathologic_M = pick_first(clinical, c("pathologic_M")),
  histologic_grade = pick_first(clinical, c("neoplasm_histologic_grade", "tumor_grade.diagnoses")),
  vascular_invasion = pick_first(clinical, c("vascular_tumor_cell_type")),
  child_pugh = pick_first(clinical, c("child_pugh_classification_grade")),
  fibrosis_ishak = pick_first(clinical, c("fibrosis_ishak_score")),
  inflammation = pick_first(clinical, c("adjacent_hepatic_tissue_inflammation_extent_type")),
  cancer_status = pick_first(clinical, c("person_neoplasm_cancer_status")),
  AFP = suppressWarnings(as.numeric(pick_first(clinical, c("fetoprotein_outcome_value")))),
  BMI = suppressWarnings(as.numeric(pick_first(clinical, c("bmi.exposures")))),
  alcohol_history = pick_first(clinical, c("alcohol_history.exposures")),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

# The expression matrix and phenotype table are sample-level. Keep sample type 01/Primary Tumor only.
tumor_score <- score_df %>%
  filter(!is.na(sample_code), sample_code >= 1, sample_code <= 9)

clinical_tumor <- clinical_clean %>%
  filter(sample_type == "Primary Tumor" | str_detect(sample_id, "-01[A-Z]$")) %>%
  distinct(sample_id, .keep_all = TRUE)

dat <- inner_join(tumor_score, clinical_tumor, by = c("sample_id", "patient_id"))
if (nrow(dat) == 0) {
  # Fallback to patient-level matching if vial suffixes differ.
  clinical_patient <- clinical_tumor %>% distinct(patient_id, .keep_all = TRUE)
  dat <- inner_join(tumor_score, clinical_patient, by = "patient_id", suffix = c("", ".clinical"))
}
if (nrow(dat) == 0) stop("No tumor expression samples matched the phenotype table.")

# ---------- 6. Clean and group clinical characteristics ----------
clean_unknown <- function(x) {
  x <- trimws(as.character(x))
  x[tolower(x) %in% c("", "na", "n/a", "unknown", "not reported", "not available", "[not available]")] <- NA
  x
}

dat <- dat %>%
  mutate(
    Gender = str_to_title(clean_unknown(gender)),
    Age = case_when(
      is.na(age) ~ NA_character_,
      age < 60 ~ "<60",
      age >= 60 ~ "≥60"
    ),
    Stage = case_when(
      str_detect(str_to_lower(tumor_stage), "stage iv") ~ "Stage IV",
      str_detect(str_to_lower(tumor_stage), "stage iii") ~ "Stage III",
      str_detect(str_to_lower(tumor_stage), "stage ii") ~ "Stage II",
      str_detect(str_to_lower(tumor_stage), "stage i") ~ "Stage I",
      TRUE ~ NA_character_
    ),
    T_stage = case_when(
      str_detect(str_to_upper(pathologic_T), "^T1") ~ "T1",
      str_detect(str_to_upper(pathologic_T), "^T2") ~ "T2",
      str_detect(str_to_upper(pathologic_T), "^T3") ~ "T3",
      str_detect(str_to_upper(pathologic_T), "^T4") ~ "T4",
      TRUE ~ NA_character_
    ),
    Grade = case_when(
      str_detect(str_to_upper(histologic_grade), "G1") ~ "G1",
      str_detect(str_to_upper(histologic_grade), "G2") ~ "G2",
      str_detect(str_to_upper(histologic_grade), "G3") ~ "G3",
      str_detect(str_to_upper(histologic_grade), "G4") ~ "G4",
      TRUE ~ NA_character_
    ),
    Vascular_invasion = clean_unknown(vascular_invasion),
    Child_Pugh = clean_unknown(child_pugh),
    Cancer_status = str_to_title(clean_unknown(cancer_status)),
    AFP_group = case_when(
      is.na(AFP) ~ NA_character_,
      AFP <= 20 ~ "≤20 ng/mL",
      AFP > 20 ~ ">20 ng/mL"
    ),
    BMI_group = case_when(
      is.na(BMI) ~ NA_character_,
      BMI < 24 ~ "<24",
      BMI >= 24 ~ "≥24"
    ),
    Stage_group = case_when(
      Stage %in% c("Stage I", "Stage II") ~ "Stage I-II",
      Stage %in% c("Stage III", "Stage IV") ~ "Stage III-IV",
      TRUE ~ NA_character_
    ),
    T_group = case_when(
      T_stage %in% c("T1", "T2") ~ "T1-2",
      T_stage %in% c("T3", "T4") ~ "T3-4",
      TRUE ~ NA_character_
    )
  )

dat$Stage <- factor(dat$Stage, levels = c("Stage I", "Stage II", "Stage III", "Stage IV"))
dat$T_stage <- factor(dat$T_stage, levels = c("T1", "T2", "T3", "T4"))
dat$Grade <- factor(dat$Grade, levels = c("G1", "G2", "G3", "G4"))
dat$Stage_group <- factor(dat$Stage_group, levels = c("Stage I-II", "Stage III-IV"))
dat$T_group <- factor(dat$T_group, levels = c("T1-2", "T3-4"))
dat$Age <- factor(dat$Age, levels = c("<60", "≥60"))
dat$AFP_group <- factor(dat$AFP_group, levels = c("≤20 ng/mL", ">20 ng/mL"))
dat$BMI_group <- factor(dat$BMI_group, levels = c("<24", "≥24"))

write.csv(dat, file.path(output_dir, "04_tumor_score_with_clinical_features.csv"),
          row.names = FALSE, na = "")

# ---------- 7. Boxplot function ----------
# Colors matched to the reference figure:
# muted brick red, blue-grey, and soft orange for the first three groups.
palette_main <- c(
  "#ea6652",
  "#7fb8da",
  "#F4A261",
  "#8A79AF",
  "#72AD8A",
  "#C994B5"
)

format_p <- function(p) {
  if (is.na(p)) return("p = NA")
  if (p < 0.001) return("p < 0.001")
  paste0("p = ", format.pval(p, digits = 3, eps = 0.001))
}

make_clinical_boxplot <- function(data, variable, title) {
  plot_df <- data %>%
    transmute(score = Succinylation_score, group = .data[[variable]]) %>%
    filter(!is.na(score), !is.na(group), as.character(group) != "") %>%
    droplevels()

  group_count <- dplyr::n_distinct(plot_df$group)
  if (group_count < 2 || nrow(plot_df) < 4) {
    message("Skip ", variable, ": fewer than two usable groups.")
    return(NULL)
  }

  counts <- plot_df %>% count(group, name = "n")
  labels <- setNames(paste0(as.character(counts$group), "\n(n=", counts$n, ")"),
                     as.character(counts$group))

  # All pairwise comparisons. With two groups, this produces one bracket.
  group_levels <- if (is.factor(plot_df$group)) {
    levels(droplevels(plot_df$group))
  } else {
    unique(as.character(plot_df$group))
  }
  pairwise_comparisons <- combn(group_levels, 2, simplify = FALSE)

  y_span <- diff(range(plot_df$score, na.rm = TRUE))
  if (!is.finite(y_span) || y_span == 0) y_span <- 1

  ggplot(plot_df, aes(x = group, y = score, color = group, fill = group)) +
    geom_boxplot(
      width = 0.42,
      outlier.shape = NA,
      alpha = 0.16,
      linewidth = 1.05
    ) +
    geom_jitter(
      width = 0.13,
      height = 0,
      size = 2.0,
      alpha = 0.78
    ) +
    ggpubr::stat_compare_means(
      comparisons = pairwise_comparisons,
      method = "wilcox.test",
      label = "p.signif",
      hide.ns = FALSE,
      step.increase = 0.10,
      tip.length = 0.015,
      bracket.size = 0.55,
      size = 5,
      color = "black"
    ) +
    scale_color_manual(values = rep(palette_main, length.out = group_count), guide = "none") +
    scale_fill_manual(values = rep(palette_main, length.out = group_count), guide = "none") +
    scale_x_discrete(labels = labels, drop = TRUE) +
    scale_y_continuous(expand = expansion(mult = c(0.06, 0.18 + 0.08 * length(pairwise_comparisons)))) +
    labs(
      title = title,
      x = NULL,
      y = "Succinylation ssGSEA score"
    ) +
    theme_classic(base_size = 14) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "plain", size = 17),
      axis.text.x = element_text(angle = ifelse(group_count > 3, 25, 0), hjust = 1),
      axis.line = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.85),
      axis.ticks = element_line(color = "black", linewidth = 0.65),
      plot.margin = margin(8, 10, 8, 8)
    )
}

clinical_features <- c(
  Gender = "Gender",
  Age = "Age",
  Stage = "AJCC stage",
  Stage_group = "AJCC stage: I-II vs III-IV",
  T_stage = "Pathologic T stage",
  T_group = "Pathologic T stage: T1-2 vs T3-4",
  Grade = "Histologic grade",
  Vascular_invasion = "Vascular invasion",
  Child_Pugh = "Child-Pugh class",
  Cancer_status = "Cancer status",
  AFP_group = "Serum AFP",
  BMI_group = "BMI"
)

plots <- list()
summary_list <- list()
for (variable in names(clinical_features)) {
  plot_obj <- make_clinical_boxplot(dat, variable, clinical_features[[variable]])
  if (is.null(plot_obj)) next
  plots[[variable]] <- plot_obj
  ggsave(
    filename = file.path(output_dir, paste0("boxplot_", variable, ".pdf")),
    plot = plot_obj, width = 5.2, height = 5.2, device = cairo_pdf
  )
  ggsave(
    filename = file.path(output_dir, paste0("boxplot_", variable, ".png")),
    plot = plot_obj, width = 5.2, height = 5.2, dpi = 400, bg = "white"
  )
  summary_list[[variable]] <- dat %>%
    filter(!is.na(.data[[variable]]), !is.na(Succinylation_score)) %>%
    group_by(group = .data[[variable]]) %>%
    summarise(
      clinical_feature = clinical_features[[variable]],
      n = n(),
      median_score = median(Succinylation_score),
      mean_score = mean(Succinylation_score),
      sd_score = sd(Succinylation_score),
      .groups = "drop"
    )
}

if (length(summary_list) > 0) {
  write.csv(bind_rows(summary_list),
            file.path(output_dir, "05_clinical_group_score_summary.csv"),
            row.names = FALSE)
}

# Multipage PDF: one clinical characteristic per page.
if (length(plots) > 0) {
  pdf(file.path(output_dir, "ALL_clinical_boxplots_multipage.pdf"),
      width = 5.2, height = 5.2, onefile = TRUE)
  for (p in plots) print(p)
  dev.off()
}

writeLines(capture.output(sessionInfo()), file.path(output_dir, "sessionInfo.txt"))
message("Finished. Tumor samples matched: ", nrow(dat))
message("Results: ", output_dir)

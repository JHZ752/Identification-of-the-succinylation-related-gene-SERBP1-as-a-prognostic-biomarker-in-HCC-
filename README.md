# Succinylation-related gene expression and SERBP1 in hepatocellular carcinoma

Analysis code for *Integrative transcriptomic analyses reveal heterogeneity in succinylation-related gene expression and identify SERBP1 as a candidate prognostic biomarker in hepatocellular carcinoma*.

[Data access](#data-access) · [Software](#software) · [Run order](#run-order) · [Model development and validation](#model-development-and-validation) · [Downstream analyses](#downstream-analyses) · [Verification](#verification)

This guide covers all 29 R scripts and three Jupyter notebooks in the figure folders. Figures 12–13 and S7 have no separate scripts here. See [Data access](#data-access) for local inputs, archived results and required conversions.

## Run order

Use the table from top to bottom for a full analysis. Independent branches can run separately. Step IDs link the scripts below to their required inputs.

| Stage | Execution order | Main output |
| --- | --- | --- |
| 1. [Bulk RNA-seq](#a-bulk-rna-seq) | A0 → A1 → A2 and A3 independently → A4 after A3 | Three expression matrices, bulk SUscore, clinical and purity analyses |
| 2. [Single cells](#b-single-cell-analysis) | B1 → B2 → B3 → [C](#c-adjusted-scores). B1 can start alongside A0. | Annotated cells, CopyKAT calls and adjusted SUhighmc/SUlowmc labels |
| 3. [Cellular analyses](#cellular-analysis-branches) | After C, run the Figure 3 notebook and Figures 4, 5 and 6 as separate branches. | Regulons, trajectories, flux estimates and communication networks |
| 4. [Spatial analysis](#spatial-analysis) | Run Cottrazm separately. For HCC-2T, use the annotated single-cell reference → RCTD → MISTy and stLearn independently. | Region labels, spot weights and spatial interactions |
| 5. [Prognostic model](#model-development-and-validation) | A0 + C → M1 → M2 → M3 → M4 → M5. To start from the published 39 genes, use A0 + Table S8 → M2–M5. | TCGA-LIHC model and two external validation cohorts |
| 6. [Downstream analyses](#downstream-analyses) | M5 → [prepare the risk table](#risk-table-handoff) → M6–M8 and Figures 9, 10 and 11 as separate branches. | Correlations, clinical models, immune and drug results |
| 7. [Verify](#verification) | Check outputs against Tables S7–S11 and Figure 8. | Gene lists, coefficients, patient counts and AUCs |

**Working directories.** Use a clean directory for each branch. Copy the scripts and inputs together, preserving required subfolders. Replace local paths, set interpreter paths and run notebooks in cell order. The model can run without Figures 4–7. Keep patient-level files outside version control.

## Data access

Search the indicated source by project or accession. Obtain the expression data, clinical endpoints and metadata from the same release used for each analysis. Record the release, source filenames, access date and any ID mapping. Follow the source repository's access conditions. Filenames below are the local names read by the scripts. Source exports may require conversion.

| Source | What to obtain | Local input required |
| --- | --- | --- |
| **TCGA-LIHC** via [GDC](https://portal.gdc.cancer.gov/projects/TCGA-LIHC) and [TCGAbiolinks](https://doi.org/10.1093/nar/gkv1507) | Gene-level RNA-seq TPM for primary tumors and adjacent tissue, sample barcodes and clinical records. A0 can download [TCGA-CDR Table S1](https://api.gdc.cancer.gov/data/1b5f413e-a8d1-4d10-92eb-7c4ae739ed81). | `TCGA-LIHC-EXP.csv`, `TCGA_LIHC_OS.txt` and optionally `TCGA-CDR-SupplementalTableS1.xlsx`. Also obtain `TCGA-LIHC.survival.tsv` for A1 and `TCGA-LIHC.GDC_phenotype.tsv` for A2 and Figure 9. |
| **ICGC-LIRI-JP** · Search for project `LIRI-JP` in ICGC ([portal reference](https://doi.org/10.1038/s41587-019-0055-9)) | Tumor expression and donor survival data. Match specimen columns to donor IDs. | `ICGCExp.txt` and `ICGCtime.txt` |
| **OEP000321** · Search by accession and consult [Gao et al., Cell, 2019](https://doi.org/10.1016/j.cell.2019.08.052) | Tumor transcriptomes, matched clinical data and the gene annotation used for expression quantification. | `OEP000321_exp_T.rds`, `OEP000321_cli.rds`, `OEP000321_gene_length.tsv` |
| **GSE149614** in [GEO](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE149614) | Raw RNA counts and cell/sample annotations. Select 10 primary tumors and eight matched adjacent specimens from 10 patients. | Build a Seurat object with RNA counts, unique barcodes and metadata `orig.ident` (capture), `patients`, `stage` and `tissue` (T/N). Save with `qs::qsave(sce, "GSE149614_NT.qs")`. |
| **HRA000437** at the [China National Center for Bioinformation](https://ngdc.cncb.ac.cn/) (Wu et al., manuscript ref. 22) | Visium sections HCC-1L and HCC-4L for regional comparisons, HCC-2T for deconvolution and signaling. | Keep each section's `filtered_feature_bc_matrix.h5`, image, scale factors and `spatial/tissue_positions_list.csv` together. Preserve spot barcodes. |

<details>
<summary><strong>Bulk input formats and survival coding</strong></summary>

Use headers and tab delimiters for TXT and TSV files. A0 expects the complete expression profiles before any gene selection.

- **TCGA.** Put Ensembl IDs in column 1 and full sample barcodes in the remaining headers, including the sample suffix used by the script (e.g. `-01A`). A0 accepts TPM or log2(TPM + 1) and checks the scale. Export survival data separately with those same sample IDs in column 1, `OS.time` in days and `OS` coded 0 for censored and 1 for death. If starting from participant-level records, match the first 12 barcode characters and retain one eligible primary tumor per participant. The A1 survival file also requires the event indicator `PFI` and follow-up `PFI.time` in days. Preserve the original GDC phenotype field names for clinical analyses.
- **ICGC.** Put gene symbols in column 1 and donor IDs across columns. A0 assumes linear FPKM/RPKM. The clinical file requires `Sample`, `OS.time` in days and binary `OS`. M5 retains one identical donor profile and excludes conflicting duplicate profiles. Review the exported decisions.
- **OEP000321.** The expression RDS must have samples in rows, genes in columns and log2(counts + 1) values. The clinical RDS uses sample IDs as row names, `OS` in months and `OS_STATUS` as Alive/Dead. Supply one row per gene in the length file with `gene` and positive `length_bp`. Verify the annotation and length definition against the original quantification before converting to TPM.
- The downloads do not automatically create all these local files. Confirm units and ID mappings before conversion. A0 writes the three tumor matrices on the log2(TPM + 1) scale. Avoid a second log transformation.

</details>

<details>
<summary><strong>Gene lists, annotations and other resources</strong></summary>

- The initial 565 genes are in Table S2, based on [Chen and Hu](https://doi.org/10.1007/s00726-026-03535-z). Table S5 contains 158 differentially expressed genes. Use the 71 genes from Table S6 for the SUscore and for Metascape. The supplied bulk scoring script starts with the selected list. The 39-gene SUhighmc signature in Table S8 is generated separately by M1.
- For A3 and C, obtain the human MSigDB Hallmark file `h.all.v2026.1.Hs.symbols.gmt`. For C, use `GeneSet/` with that file, `c5.go.v7.5.1.symbols.gmt`, `c2.cp.kegg_legacy.v2026.1.Hs.symbols.gmt`, `c2.cp.reactome.v2026.1.Hs.symbols.gmt`, `c2.cp.wikipathways.v2026.1.Hs.symbols.gmt` and the CancerSEA collection `25geneset.gmt`. Obtain the GENCODE v49 attributes file `wgEncodeGencodeAttrsV49.txt.gz` for protein-coding filters in C and M1.
- Figure 10 also refers to immunophenoscores from [TCIA](https://tcia.at/home), [IMvigor210](https://doi.org/10.1038/nature25501) and [TIGER](https://doi.org/10.1016/j.gpb.2022.08.004) cohorts GSE78220, PRJEB23709 and RCC-Braun. For those panels obtain expression, response and survival records. The immune script covers the TCGA analyses only.
- Figure 11 uses archived predictions from pRRophetic, CTRP v2.0 and PRISM Repurposing 19Q4 secondary screening. The modeling template refers to CCLE RNA-seq. The required prediction files are listed under Figure 11.

</details>

<details>
<summary><strong>Prepare the two gene lists from the supplementary workbooks</strong></summary>

Run in a new directory with the two workbooks. The first two rows contain the title and headers. Copy the generated files into the indicated analysis directories.

```r
symbols <- function(file, n) {
  x <- readxl::read_excel(file, sheet = 1, skip = 2, col_names = FALSE)[[1]]
  x <- trimws(as.character(x))
  x <- x[!is.na(x) & nzchar(x)]
  stopifnot(length(x) == n, !anyDuplicated(x))
  x
}
s6 <- symbols("Supplementary Table 6.xlsx", 71)
s8 <- symbols("Supplementary Table 8.xlsx", 39)
openxlsx::write.xlsx(data.frame(gene = s6), "Succinylation.xlsx")  # A1
write.table(data.frame(SRGs = s6), "71SRGs.txt", sep = "\t",
            quote = FALSE, row.names = FALSE)                     # B2
writeLines(s6, "SRGs.txt")                                         # C
# Only for starting at M2 without running M1
write.csv(data.frame(gene = s8), "SUhighmc_vs_SUlowmc_pseudobulk_sig.csv",
          row.names = FALSE)
```

</details>

## Software

Use Supplementary Table S13 for the recorded R sessions and Python environments. Install the packages loaded by each script, including its plotting dependencies. These analyses use multiple environments. Record `sessionInfo()` and the Python package versions for each run.

<details>
<summary><strong>Packages by analysis branch</strong></summary>

| Branch | Main dependencies |
| --- | --- |
| Bulk and clinical | R, data.table, readxl, AnnotationDbi, org.Hs.eg.db, limma, GSEABase, GSVA, survival, survminer, ggplot2, ggpubr, dplyr, ComplexHeatmap, circlize, rms, regplot |
| Single-cell and enrichment | Seurat, SeuratObject, qs, DoubletFinder, harmony, clustree, SingleR, AUCell, irGSEA, UCell, singscore, GSVA, BiocParallel, SCP, copykat, edgeR, fgsea, clusterProfiler, DESeq2 |
| Trajectory, communication and spatial | monocle (Monocle 2), CytoTRACE, CellChat, future, Cottrazm, infercnv, reticulate, Rcpp with a C++ compiler, spacexr, mistyR, SPOTlight |
| Model development | survival, survminer, glmnet, gbm, rpart, rpart.plot, randomForest, e1071, caret, Rtsne, reshape2, plotly, cowplot, viridis, ggrepel, RColorBrewer, openxlsx, VennDiagram, forestplot, pheatmap, survivalROC, timeROC |
| Immune and drug analyses | GSVA, limma, pheatmap, vioplot, reshape2, ISOpureR, impute, pRRophetic, SimDesign, tidyverse, cowplot |
| Python notebooks | Jupyter, NumPy, pandas, SciPy, matplotlib, Scanpy and branch-specific packages below. Table S13 lists Python 3.10.12 for RegDiffusion and pySCENIC, 3.10.22 for scFEA GPU and 3.8.20 for stLearn. |

</details>

**Version checks.** The archived bulk environment includes R 4.2.3 and GSVA 1.46.0. A1, M2 and the immune script use the older `gsva(..., method = "ssgsea")` interface. B2 calls `GSVA::ssgseaParam` and `SeuratObject::LayerData`. Use a compatible environment for B2 and check the RNA assay layout before accessing counts or normalized data. Adjust core counts to the available hardware.

## A. Bulk RNA-seq

**Figure 1 and Figure S1.** Use the Figure 1 folder as the working directory. Leave `BULK_OUT` unset so each cohort has a separate output directory.

| Step | Script | Inputs and outputs |
| --- | --- | --- |
| A0 | [0.bulk data process.R](./Figure1%20and%20FigureS1/0.bulk%20data%20process.R) | Stage all three cohorts together. Writes `processed/TCGA_TPM/lihc_T_tpm.RData` and `lihc_NT_tpm.RData` in the same directory, `processed/ICGC_LIRI_JP/ICGC_T_log2TPM.RData` and `processed/OEP000321/OEP000321_T_log2TPM.RData`. |
| A1 | [1.Bulk Suscore.R](./Figure1%20and%20FigureS1/1.Bulk%20Suscore.R) | Use `Succinylation.xlsx` from S6 and a local copy of `lihc_NT_tpm.RData`. Put `TCGA-LIHC.survival.tsv` in `processed/TCGA_TPM/` and define `tcga_dir <- file.path(getwd(), "processed", "TCGA_TPM")` in the script before the survival block. Produces `Succinylation.gmt`, `ssGSEA.result.txt`, tissue comparisons and survival plots. |
| A2 | [2.Suscore_clinical_boxplot.R](./Figure1%20and%20FigureS1/2.Suscore_clinical_boxplot.R) | A1 GMT + GDC phenotype TSV + A0 tumor/adjacent matrix → sample scores, clinical summaries and boxplots under `Succinylation_clinical_boxplots/`. |
| A3 | [3.0Suscore_pathways.R](./Figure1%20and%20FigureS1/3.0Suscore_pathways.R) | A1 GMT + tumor matrix + Hallmark GMT → `Succinylation_group.txt`, pathway heatmap and correlations. A2 and A3 are independent. |
| A4 | [3.1ESTIMATE_purity_adjustment.R](./Figure1%20and%20FigureS1/3.1ESTIMATE_purity_adjustment.R) | A3 + `tcga.estimate.RData` → `ESTIMATE_purity_adjusted/`. Pass the project directory and ESTIMATE file as the first two arguments. The object `tcga.estimate` needs `ID`, `TumorPurity_estimate`, `ESTIMATEScore_estimate`, `ImmuneScore_estimate` and `StromalScore_estimate`. |

**Check the GMT format before scoring.** A1 writes the set name followed directly by genes. Standard GMT readers treat the second field as a description. For A1 and A3, include a description field such as `NA` after the name when using `getGmt()` and verify that all 71 symbols, including the first, are present in the parsed set. Keep a separate version (name followed by all genes) for the custom M6–M7 readers.

<details>
<summary>Example of the two GMT layouts using the S6 symbols</summary>

In A1, use the following after reading the gene list and before the first call to `getGmt()`. Keep the second file for downstream analysis.

```r
stopifnot(length(genes) == 71L, !anyDuplicated(genes))
writeLines(paste(c("Succinylation", "NA", genes), collapse = "\t"),
           "Succinylation.gmt")
writeLines(paste(c("Succinylation", genes), collapse = "\t"),
           "Succinylation_for_M6_M7.gmt")
sets <- GSEABase::getGmt("Succinylation.gmt")
stopifnot(setequal(GSEABase::geneIds(sets[[1]]), genes))
```

</details>

## B. Single-cell analysis

**Figure 2 and Figures S2–S3.** Start from the GSE149614 Seurat object and the S6 list. Keep barcode, capture and patient IDs unchanged.

| Step | Script | Inputs and outputs |
| --- | --- | --- |
| B1 | [1.single-cell pre-analysis.R](./Figure2%20and%20FigureS2%20S3/1.single-cell%20pre-analysis.R) | Run quality control, capture-specific doublet removal, Harmony integration, clustering and annotation. Review cluster labels against marker plots. Optional SingleR references go under `3-cell/`. The main handoff is `sce.celltype.qs`. |
| B2 | [2.single-cell scoring.R](./Figure2%20and%20FigureS2%20S3/2.single-cell%20scoring.R) | Read B1 and `71SRGs.txt`. Combine AUCell, UCell, singscore, ssGSEA and AddModuleScore. Save `GSE149614score_NT.Rdata` and `GSE149614.celltype_NT_scoring.qs`. |
| B3 | [3.copyKAT.R](./Figure2%20and%20FigureS2%20S3/3.copyKAT.R) | Use `GSE149614.celltype_NT_scoring.qs` from B2 to infer copy-number profiles in tumor epithelial cells. Pass `sce_epi_NT_with_CopyKAT.qs` to step C. |

**CopyKAT inputs and reference.** B3 separates tumor (`tissue == "T"`) and adjacent non-tumor (`tissue == "N"`) cells before selecting cell types. It uses raw RNA counts from tumor epithelial cells (`celltype == "Epithelial"`) and supplies adjacent non-tumor T/NK cells (`celltype == "T/NK cell"`) as the diploid reference through `norm.cell.names`.

**Running B3.** The script clears its workspace at startup. In the parameter block, load Seurat and define `work_dir` before `setwd(work_dir)`. For example, if you start R in the directory containing the B2 output, insert `library(Seurat)` and `work_dir <- getwd()` there. Adjust `n_cores` to the available hardware.

**Outputs.** The script saves the original CopyKAT results in `copykat.test.rds` and matches predictions to the original cell barcodes. It groups `not.defined` calls with diploid cells for the plots and the exported tumor epithelial object. Inspect `CopyKAT_celltype.pdf` and `Scoring_CopyKAT_boxdensity.pdf`. Step C retains only tumor epithelial cells classified as aneuploid.

## C. Adjusted scores

**Figure 3 and Figure S3.** Run [enrichment and CancerSEA.R](./Figure3/enrichment%20and%20CancerSEA.R) with `sce_epi_NT_with_CopyKAT.qs` from B3, headerless `SRGs.txt`, gene sets and annotation listed above. The script adjusts SUscore for cell-cycle and detection covariates and splits residuals at their median.

**Use `sce.epi.adjust.qs` for M1 and downstream cell-state analyses.** Its `Group` field contains SUhighmc and SUlowmc. The earlier `sce_epi_T_aneuploid.qs` contains preliminary labels. The enrichment plots can be prepared separately after saving the adjusted object.

<details>
<summary>Figure 3 plot inputs</summary>

Before the CSV plotting block, export the GSEA results as data frames with their original fields. The script reads `GSEA_GO.csv`, `GSEA_Hallmark.csv`, `GSEA_Reactome.csv`, `GSEA_Wikipathway.csv` and `GSEA_KEGG.csv` from the objects `gsea_go`, `gsea_hallmark`, `gsea_reactome`, `gsea_wiki` and `gsea_kegg`, respectively. For example, run `write.csv(as.data.frame(gsea_go), "GSEA_GO.csv", row.names = FALSE)`. Save the freshly computed `go_plot` table as `go_plot.csv` before its read-back. The CancerSEA block writes `CancerSEAresult.csv`. Keep Figure 3 and M1 outputs in separate folders because both use `SUhighmc_deg.csv`.

</details>

## Cellular analysis branches

<details>
<summary><strong>Figures 3–6 · Regulator activity, trajectories, metabolism and cell communication</strong></summary>

| Figure | Entry point | Preparation and expected results |
| --- | --- | --- |
| 3 | [pyscenic.ipynb](./Figure3/pyscenic.ipynb) | Export the annotated epithelial cells as `sce.epi.h5ad` with counts in `X`, cell metadata and `umap`/`tsne` embeddings. The subtype block expects `celltype` labels matching `Epi_1`, etc. Set `work_dir` and `pyscenic_cmd`. Supply the hg38 TF list, two cisTarget v10 ranking databases and motif annotations under `01.input/`. RegDiffusion, PyTorch, pyarrow, loompy and pySCENIC produce regulons and `02.output/pyscenic_AUC_matrix.csv`. |
| 4 | [monocle.R](./Figure4/monocle.R) | Use `sce.epi.adjust.qs` for CytoTRACE and Monocle 2. Replace the later absolute path. Review the interactive `trace(..., edit = TRUE)` step. The script saves `Mono.cds.hepato_adj.Rdata` and later loads `Mono.cds.hepato_T.Rdata`. Confirm the intended trajectory object before continuing to pseudotime plots. |
| 5 | [scFEA_GPU.ipynb](./Figure5/scFEA_GPU.ipynb) | Export raw counts with gene symbols in rows and cell barcodes in columns as `counts_scFea.csv`. Configure the local scFEA repository, interpreter and CUDA-compatible PyTorch environment. Review the installation cell before enabling it. Set `RUN_GPU = True`, test with `SMOKE_ONLY = True`, then set it to `False` for the full run. Inspect `scFEA_flux.csv`, `scFEA_balance.csv` and `loss_values.csv` under `output/`. |
| 6 | [cellchat.R](./Figure6/cellchat.R) | Point the initial `qread` to the B2 object. The first block filters tumor cells before taking the median. Check the scoring population against the pooled split described in the Methods. For the combined network, reload the annotated cells into `sce.all` after workspace clearing and align C labels by barcode. Outputs include `cellchat_High.RDS`, `cellchat_Low.RDS`, `HLepicellchat.RDS`, `df.net.csv` and `sce.all.HLepi.rds`. |

</details>

## Spatial analysis

**Figures 2, 7 and S2.** Keep the three Visium sections in separate directories.

1. **HCC-1L and HCC-4L.** Run [0.Cottrazm.R](./Figure7%20and%20FigureS2/0.Cottrazm.R) separately for each section. Update the example `ICC-1L` paths, sample name and Python interpreter. Check `MalLabel` for each section. The study used archived region labels. The original CNV seed clusters could not be verified for both sections.
2. **HCC-2T deconvolution.** Run [1.pre-python.R](./Figure7%20and%20FigureS2/1.pre-python.R) with `HCC-2T/filtered_feature_bc_matrix.h5`, its spatial files and `sce.allhlmc.qs`. The reference needs RNA counts and `celltype` labels distinguishing SUhighmc and SUlowmc. If using Figure 6's `sce.all.HLepi.rds`, verify these fields before converting with `qs::qsave()`. RCTD runs in doublet mode and writes `stRNA_HCC2T.RDS`, `RCTD_HCC2T.Rdata` and `RCTD_decon_mat_HCC2T.csv`.
3. **MISTy.** In [2.mistyR.R](./Figure7%20and%20FigureS2/2.mistyR.R), replace `stRNA_ICC1L.RDS` with `stRNA_HCC2T.RDS` and `ICC1LTCRDresults/` with `HCC2TTCRDresults/`. Load `RCTD_HCC2T.Rdata` to restore `myRCTD`, set `slide_id <- "HCC2T"` and provide `run_misty_seurat()`. Match weight rows to spot barcodes. Outputs include `misty_cell.Rdata` and interaction plots.
4. **stLearn.** Run [stlearn的细胞通讯.ipynb](./Figure7%20and%20FigureS2/stlearn%E7%9A%84%E7%BB%86%E8%83%9E%E9%80%9A%E8%AE%AF.ipynb) independently after step 2. Update the local paths to HCC-2T and `RCTD_decon_mat_HCC2T.csv`. Verify spot IDs, cell-type weights and the `celltype` column. The notebook writes `data_after_cci.h5ad` and ligand–receptor summaries. The sender–receiver block requires `run_cci` from the separate `hcc2t_fast_cci` module.

## Model development and validation

**Figure 8.** M1–M5 cover model development and external validation from adjusted malignant cells and the three prepared bulk cohorts. The extraction formerly handled by `cox_gene_screen.R` is implemented directly in M5. No separate helper or manually entered four-gene list is needed for this step.

| Step | Script | Required inputs → main outputs |
| --- | --- | --- |
| M1 | [1.pseudobulk.R](./Figure8%20and%20FigureS5%20S6/1.pseudobulk.R) | C object + GENCODE v49 → patient-paired DESeq2 results and `SUhighmc_vs_SUlowmc_pseudobulk_sig.csv` (39 genes). Skip only if starting with Table S8. |
| M2 | [2.suhighmc-bulk-score.R](./Figure8%20and%20FigureS5%20S6/2.suhighmc-bulk-score.R) | M1 CSV + `lihc_T_tpm.RData` + `TCGA_LIHC_OS.txt` → `Suhighmc.gmt`, `SUhighmc_sample_labels.csv` and `LIHC_tumor_HL.RData`. High enrichment means above the TCGA median. OS does not define these labels. |
| M3 | [3.unicoxgene.R](./Figure8%20and%20FigureS5%20S6/3.unicoxgene.R) | Screen the 39 genes by univariable Cox regression in TCGA-LIHC at nominal P < 0.05. Exports `uniCox.txt` and `unigene_exp.csv` with 34 expression features and label suffixes in the sample IDs. |
| M4 | [4.machine learning.R](./Figure8%20and%20FigureS5%20S6/4.machine%20learning.R) | Classify enrichment states using M3 expression features. Exports `Table_Five_models_gene_membership.csv`, the Venn diagram and `intersectGenes.txt`. |
| M5 | [5.muticox.R](./Figure8%20and%20FigureS5%20S6/5.muticox.R) | Read the M4 intersection, extract expression from A0 matrices, match clinical IDs and fit a bidirectional AIC-selected Cox model in TCGA-LIHC. Apply the same coefficients to ICGC-LIRI-JP and OEP000321 without refitting. |

<details open>
<summary><strong>Commands for A0 and M1–M5</strong></summary>

Copy A0 and M1–M5 into one empty working directory with the three cohorts' local files listed above. For M1, also copy `sce.epi.adjust.qs` and `wgEncodeGencodeAttrsV49.txt.gz`. Leave `BULK_OUT`, `TCGA_EXPR_FILE`, `TCGA_CDR_FILE` and `TCGA_OS_FILE` unset. Run each command in order from that directory and stop on an error.

```sh
Rscript --vanilla "0.bulk data process.R"
Rscript --vanilla -e "stopifnot(file.copy('processed/TCGA_TPM/lihc_T_tpm.RData', 'lihc_T_tpm.RData'))"
# Skip the next command only when using the prepared Table S8 CSV.
Rscript --vanilla "1.pseudobulk.R"
Rscript --vanilla "2.suhighmc-bulk-score.R"
Rscript --vanilla "3.unicoxgene.R"
Rscript --vanilla "4.machine learning.R"
Rscript --vanilla "5.muticox.R" --fit . Cox_results
```

The copy exposes the same tumor matrix to M2 and M5. If A0 has already run, reuse its complete `processed/` tree and the original survival files. M4 and M5 must share a directory because M5 looks for `intersectGenes.txt` beside its script.

</details>

### Risk table handoff

M5 writes `risk.train.txt` with sample IDs. M6–M8 require a `risk.TCGA.txt` table with unique 12-character participant IDs. Prepare a separate downstream copy. The code below preserves M5 outputs and supplies both filenames because Figure 9 and Figure 11 use both.

```r
out <- "Cox_results/log2TPM_run"
risk <- read.delim(file.path(out, "risk.train.txt"), row.names = 1,
                   check.names = FALSE)
ids <- substr(toupper(rownames(risk)), 1, 12)
stopifnot(nrow(risk) == 368, !anyDuplicated(ids),
          all(grepl("^TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}$", ids)),
          all(c("OS.time", "OS", "riskScore", "Risk") %in% names(risk)))
rownames(risk) <- ids
stopifnot(dir.create("downstream"))
for (f in c("risk.TCGA.txt", "risk.train.txt")) {
  write.table(risk, file.path("downstream", f), sep = "\t",
              quote = FALSE, col.names = NA)
}
```

Use the same participant IDs for each clinical, immune or drug table before joining. Check sample counts after every join. Leave full sample barcodes intact in the A0 expression matrices for M6–M7.

## Downstream analyses

### Figures S5–S6

Run M6–M8 independently after M5. Place `risk.TCGA.txt` in the input directory. For M6 and M7, copy A0's `lihc_NT_tpm.RData` as `lihc_NT_tpm.Rdata` and copy `Succinylation_for_M6_M7.gmt` as `Succinylation.gmt` (set name, then 71 genes). M2 writes `Suhighmc.gmt` with the internal name `Suhighmc`. M6 and M7 expect **both** the filename `SUhighmc.gmt` and the first field `SUhighmc`. Regenerate this record in the downstream directory with the exact case.

```r
g <- read.csv("SUhighmc_vs_SUlowmc_pseudobulk_sig.csv")$gene
stopifnot(length(g) == 39, !anyDuplicated(g))
writeLines(paste(c("SUhighmc", "NA", g), collapse = "\t"),
           "downstream/SUhighmc.gmt")
```

| Step | Script | Main result |
| --- | --- | --- |
| M6 | [6.SRS_signature_correlation.R](./Figure8%20and%20FigureS5%20S6/6.SRS_signature_correlation.R) | SRS versus both bulk signatures → `risk_score_correlation/` |
| M7 | [7.model_gene_signature_correlation.R](./Figure8%20and%20FigureS5%20S6/7.model_gene_signature_correlation.R) | Individual model genes versus both signatures → `gene_score_correlation/` |
| M8 | [8.model_gene_SRS_correlation.R](./Figure8%20and%20FigureS5%20S6/8.model_gene_SRS_correlation.R) | Model genes versus SRS → `gene_risk_correlation/` |

These scripts target TCGA-LIHC. M5 evaluates the prognostic model in both external cohorts. Additional cohort-specific analyses are required for the external panels of Figures S4–S6.

### Figure 9

1. [1.clinical_pie.R](./Figure9/1.clinical_pie.R) and [2.score-Cli.R](./Figure9/2.score-Cli.R) independently combine `risk.TCGA.txt` with `TCGA-LIHC.GDC_phenotype.tsv` to produce clinical distributions, comparisons and plots.
2. [3.unicox.R](./Figure9/3.unicox.R) reads both risk filenames and a separately prepared participant-level `clinical.txt`. Use tab-delimited covariates with participant IDs in column 1. Inspect `all.uniCox.txt` before fitting. The multivariable block selects rows 4–5 by position. Confirm the selected variables are stage and SRS as reported in Figure 9I. Output is `all_multiCox.txt`.
3. [4.28.Nomo.R](./Figure9/4.28.Nomo.R) uses `risk.TCGA.txt` and `clinical.txt` for a nomogram with age, sex, stage and SRS. Supply only the intended clinical covariates for this block and check the file encoding. It produces `nomogram.pdf`, `nomoRisk.txt` and `calibration.pdf` at 1, 3 and 5 years in TCGA-LIHC.

### Figure 10

Run [immnu.R](./Figure10/immnu.R) after M5 with the risk table, tumor expression, `tcga.estimate.RData`, `results/tcga.cibersort.RData`, `immnue_pathway/*.gmt` and `PMID_28052254.txt.txt`. The ESTIMATE and CIBERSORT results must be prepared separately. Align the ID formats before merging.

The script expects `lihc_tumor` in `lihc_T_tpm.Rdata`. A0 saves `exp_lihc_T` in `lihc_T_tpm.RData`. Adjust the load path and object name in the working copy. The final correlation block also references `lihc_N_tpm.Rdata` and `tcga.gene.exp`. Confirm those inputs independently. Outputs include immune score comparisons, pathway plots and `results/tcga.28.score.risk.txt`.

### Figure 11

Run the two scripts independently after M5. Keep the archived prediction matrices in `results/` and match sample IDs to the risk table.

| Script | Inputs | Outputs |
| --- | --- | --- |
| [pRRophetic.R](./Figure11/pRRophetic.R) | `risk.TCGA.txt` and `results/predicted.drugs.score.txt` with samples in rows | Group comparisons, drug plots and `tcga.drug.socre1.csv` |
| [drugtarget.R](./Figure11/drugtarget.R) | `risk.train.txt`, `results/ctrp.pred.auc.rds` and `results/prism.pred.auc.rds` with compounds in rows | `results/drugtarget_BH_statistics.csv` and `drug target.pdf` |


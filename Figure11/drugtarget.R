



#Load packages.
library(tidyverse) # Read MAF files.
library(ISOpureR) # Purify expression profiles.
library(impute) # Impute missing drug sensitivity values using KNN.
library(pRRophetic) # Predict drug sensitivity.
library(SimDesign) # Suppress messages during drug sensitivity prediction.
library(ggplot2) # Create plots.
library(cowplot) # Combine the plots.

Sys.setenv(LANGUAGE = "en") #Display error messages in English.
options(stringsAsFactors = FALSE) #Prevent character columns from being converted to factors.

#Define a custom progress reporting function.
display.progress = function (index, totalN, breakN=20) {
  if ( index %% ceiling(totalN/breakN)  ==0  ) {
    cat(paste(round(index*100/totalN), "% ", sep=""))
  }
}  

# # 1. Read the TPM expression profiles.
# load("LIHC_T_tpm.Rdata")
# # # Replace the trailing "A" in column names.
# # colnames(exp) <- gsub("A$", "", colnames(exp))
# # # Replace periods in column names with hyphens.
# # colnames(exp) <- gsub("\\.", "-", colnames(exp))
# tumoexpr<-as.matrix(exp)
# pure.tumoexpr <- tumoexpr
# 
# # Prepare and preprocess drug sensitivity data.
# # 1. Build the CTRP AUC matrix and save it to CTRP_AUC.txt.
# auc <- read.table("./source_data/CTRP_AUC_raw.txt",sep = "\t",row.names = NULL,check.names = F,stringsAsFactors = F,header = T)  # Supplementary Data Set 3
# auc$comb <- paste(auc$master_cpd_id,auc$master_ccl_id,sep = "-")
# auc <- apply(auc[,"area_under_curve",drop = F], 2, function(x) tapply(x, INDEX=factor(auc$comb), FUN=max, na.rm=TRUE)) # Use the maximum AUC for duplicate entries.
# auc <- as.data.frame(auc)
# auc$master_cpd_id <- sapply(strsplit(rownames(auc),"-",fixed = T),"[",1)
# auc$master_ccl_id <- sapply(strsplit(rownames(auc),"-",fixed = T),"[",2)
# auc <- reshape(auc,
#                direction = "wide",
#                timevar = "master_cpd_id",
#                idvar = "master_ccl_id")
# colnames(auc) <- gsub("area_under_curve.","",colnames(auc),fixed = T)
# 
# ctrp.ccl.anno <- read.table("./source_data/CTRP_ccl_anno.txt",sep = "\t",row.names = NULL,check.names = F,stringsAsFactors = F,header = T) # Supplementary Data Set 1
# ctrp.cpd.anno <- read.table("./source_data/CTRP_cpd_anno.txt",sep = "\t",row.names = NULL,check.names = F,stringsAsFactors = F,header = T) # Supplementary Data Set 2
# # Save to a file.
# write.table(auc,"./results/CTRP_AUC.txt",sep = "\t",row.names = F,col.names = T,quote = F)
# 
# # 2. Load and process the drug sensitivity AUC matrices.
# ctrp.auc <- read.table("./results/CTRP_AUC.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
# prism.auc <- read.delim("./source_data/PRISM_AUC.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T) # Source: https://depmap.org/portal/download/ Drug sensitivity AUC (PRISM Repurposing Secondary Screen) 19Q4
# prism.ccl.anno <- prism.auc[,1:5] # The first five columns contain cell line annotations.
# prism.auc <- prism.auc[,-c(1:5)]
# 
# ## a. Remove compounds with more than 20% missing values.
# ctrp.auc <- ctrp.auc[,apply(ctrp.auc,2,function(x) sum(is.na(x))) < 0.2*nrow(ctrp.auc)]
# prism.auc <- prism.auc[,apply(prism.auc,2,function(x) sum(is.na(x))) < 0.2*nrow(prism.auc)]
# 
# ## b. Remove cell lines derived from haematopoietic_and_lymphoid_tissue from the CTRP data.
# rmccl <- paste0("CCL",na.omit(ctrp.ccl.anno[which(ctrp.ccl.anno$ccle_primary_site == "haematopoietic_and_lymphoid_tissue"),"master_ccl_id"]))
# rownames(ctrp.auc) <- paste0("CCL",rownames(ctrp.auc))
# ctrp.auc <- ctrp.auc[setdiff(rownames(ctrp.auc),rmccl),]
# 
# ## c. Impute missing values using KNN.
# ctrp.auc.knn <- impute.knn(as.matrix(ctrp.auc))$data
# prism.auc.knn <- impute.knn(as.matrix(prism.auc))$data
# 
# ## d. Rescale the data as advised by the authors.
# ctrp.auc.knn <- ctrp.auc.knn/ceiling(max(ctrp.auc.knn)) # See Expression Levels of Therapeutic Targets as Indicators of Sensitivity to Targeted Therapeutics (2019, Molecular Cancer Therapeutics).
# prism.auc.knn <- prism.auc.knn/ceiling(max(prism.auc.knn))
# 
# 
# # Predict drug sensitivity.
# # Load the CCLE cell line expression profiles as the training set.
# ccl.expr <- read.table("./source_data/CCLE_RNAseq_rsem_genes_tpm_20180929.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
# 
# # Load the gene annotation file for ID conversion.
# Ginfo <- read.table("./source_data/overlapTable27.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T) # Gene annotation file prepared using FigureYa34count2FPKMv2 as a guide.
# 
# # Convert Ensembl gene IDs to gene symbols.
# ccl.expr <- ccl.expr[,-1]; rownames(ccl.expr) <- sapply(strsplit(rownames(ccl.expr),".",fixed = T),"[",1)
# comgene <- intersect(rownames(ccl.expr),rownames(Ginfo))
# ccl.expr <- ccl.expr[comgene,]
# ccl.expr$gene <- Ginfo[comgene,"genename"]; ccl.expr <- ccl.expr[!duplicated(ccl.expr$gene),]; rownames(ccl.expr) <- ccl.expr$gene; ccl.expr <- ccl.expr[,-ncol(ccl.expr)]
# 
# 
# #Use calcPhenotype from pRRophetic to estimate drug responses for each sample separately with CTRP and PRISM data.
# 
# ################################################################################
# ## CTRP
# ################################################################################
# #Prepare the data.
# keepgene <- apply(ccl.expr, 1, mad) > 0.5 # Keep genes with usable expression values.
# trainExpr <- log2(ccl.expr[keepgene,] + 1)
# colnames(trainExpr) <- sapply(strsplit(colnames(trainExpr),"_",fixed = T),"[",1) # Reset the cell line names.
# trainPtype <- as.data.frame(ctrp.auc.knn)
# ccl.name <- ccl.miss <- c() # Replace cell line names.
# for (i in rownames(trainPtype)) {
#   if(!is.element(gsub("CCL","",i),ctrp.ccl.anno$master_ccl_id)) {
#     cat(i,"\n")
#     ccl.miss <- c(ccl.miss, i) # Unmatched cell lines
#     ccl.name <- c(ccl.name, i) # Insert the unmatched cell line.
#   } else {
#     ccl.name <- c(ccl.name,  ctrp.ccl.anno[which(ctrp.ccl.anno$master_ccl_id == gsub("CCL","",i)),"ccl_name"]) # Insert the matched cell line.
#   }
# }
# 
# cpd.name <- cpd.miss <- c() # Replace compound names.
# for (i in colnames(trainPtype)) {
#   if(!is.element(i,ctrp.cpd.anno$master_cpd_id)) {
#     cat(i,"\n")
#     cpd.miss <- c(cpd.miss, i) # Unmatched compounds
#     cpd.name <- c(cpd.name, i) # Insert the unmatched compound.
#   } else {
#     cpd.name <- c(cpd.name,  ctrp.cpd.anno[which(ctrp.cpd.anno$master_cpd_id == i),"cpd_name"]) # Insert the matched compound.
#   }
# }
# 
# rownames(trainPtype) <- ccl.name
# trainPtype <- trainPtype[setdiff(rownames(trainPtype),ccl.miss),] # Remove unmatched cell lines.
# colnames(trainPtype) <- cpd.name
# trainPtype <- trainPtype[,setdiff(colnames(trainPtype),cpd.miss)] # Remove unmatched compounds.
# comccl <- intersect(rownames(trainPtype),colnames(trainExpr)) # Select cell lines with both expression and drug sensitivity data.
# trainExpr <- trainExpr[,comccl]
# trainPtype <- trainPtype[comccl,]
# 
# # Test set   #Load the expression profiles here.
# keepgene <- apply(pure.tumoexpr, 1, mad) > 0.5 # Select genes with stable expression in the purified test set.
# testExpr <- log2(pure.tumoexpr[keepgene,] + 1) # Log-transform the expression profiles.
# # Find the genes shared by the training and test sets.
# comgene <- intersect(rownames(trainExpr),rownames(testExpr))
# trainExpr <- as.matrix(trainExpr[comgene,])
# testExpr <- testExpr[comgene,]
# 
# #Predict drug sensitivity using ridge regression.
# outTab <- NULL
# # This loop may take a long time.
# for (i in 1:ncol(trainPtype)) {
#   display.progress(index = i,totalN = ncol(trainPtype))
#   d <- colnames(trainPtype)[i]
#   tmp <- log2(as.vector(trainPtype[,d]) + 0.00001) # Add a small constant before taking logs because CTRP AUC values may be zero.
# # Predict drug sensitivity using ridge regression.
#   ptypeOut <- quiet(calcPhenotype(trainingExprData = trainExpr,
#                                   trainingPtype = tmp,
#                                   testExprData = testExpr,
#                                   powerTransformPhenotype = F,
#                                   selection = 1))
#   ptypeOut <- 2^ptypeOut - 0.00001 # Reverse the log transformation.
#   outTab <- rbind.data.frame(outTab,ptypeOut)
# }
# dimnames(outTab) <- list(colnames(trainPtype),colnames(testExpr))
# ctrp.pred.auc <- outTab
# saveRDS(ctrp.pred.auc, "./results/ctrp.pred.auc.rds")
# 
# 
# ################################################################################
# ## PRISM
# #Prepare the data.
# keepgene <- apply(ccl.expr, 1, mad) > 0.5
# trainExpr <- log2(ccl.expr[keepgene,] + 1)
# colnames(trainExpr) <- sapply(strsplit(colnames(trainExpr),"_",fixed = T),"[",1)
# trainPtype <- as.data.frame(prism.auc.knn)
# rownames(trainPtype) <- prism.ccl.anno[rownames(trainPtype),"cell_line_display_name"]
# #colnames(trainPtype) <- sapply(strsplit(colnames(trainPtype)," (",fixed = T), "[",1)
# comccl <- intersect(rownames(trainPtype),colnames(trainExpr))
# trainExpr <- trainExpr[,comccl]
# trainPtype <- trainPtype[comccl,]
# # Test set
# keepgene <- apply(pure.tumoexpr, 1, mad) > 0.5
# testExpr <- log2(pure.tumoexpr[keepgene,] + 1)
# comgene <- intersect(rownames(trainExpr),rownames(testExpr))
# trainExpr <- as.matrix(trainExpr[comgene,])
# testExpr <- testExpr[comgene,]
# #Predict drug sensitivity using ridge regression.
# outTab <- NULL
# # This loop may take a long time.
# for (i in 1:ncol(trainPtype)) {
#   display.progress(index = i,totalN = ncol(trainPtype))
#   d <- colnames(trainPtype)[i]
#   tmp <- log2(as.vector(trainPtype[,d]) + 0.00001) # Add a small constant before taking logs because PRISM AUC values may be zero.
#   ptypeOut <- quiet(calcPhenotype(trainingExprData = trainExpr,
#                                   trainingPtype = tmp,
#                                   testExprData = testExpr,
#                                   powerTransformPhenotype = F,
#                                   selection = 1))
#   ptypeOut <- 2^ptypeOut - 0.00001 # Reverse the log transformation.
#   outTab <- rbind.data.frame(outTab,ptypeOut)
# }
# dimnames(outTab) <- list(colnames(trainPtype),colnames(testExpr))
# prism.pred.auc <- outTab
# saveRDS(prism.pred.auc, "./results/prism.pred.auc.rds")




#Load packages.
library(tidyverse) # Read MAF files.
library(ISOpureR) # Purify expression profiles.
library(impute) # Impute missing drug sensitivity values using KNN.
library(pRRophetic) # Predict drug sensitivity.
library(SimDesign) # Suppress messages during drug sensitivity prediction.
library(ggplot2) # Create plots.
library(cowplot) # Combine the plots.

Sys.setenv(LANGUAGE = "en") #Display error messages in English.
options(stringsAsFactors = FALSE) #Prevent character columns from being converted to factors.

#Define a custom progress reporting function.
display.progress = function (index, totalN, breakN=20) {
  if ( index %% ceiling(totalN/breakN)  ==0  ) {
    cat(paste(round(index*100/totalN), "% ", sep=""))
  }
}  
#Read the previously computed drug sensitivity results.
ctrp.pred.auc<-readRDS("./results/ctrp.pred.auc.rds")
colnames(ctrp.pred.auc) <- gsub("-01$", "", colnames(ctrp.pred.auc))
prism.pred.auc<-readRDS("./results/prism.pred.auc.rds")
colnames(prism.pred.auc) <- gsub("-01$", "", colnames(prism.pred.auc))

#############################################################################
#Read the risk scores.
#############################################################################
score<-read.table("risk.train.txt",header = T,row.names = 1)
# Replace the trailing "A" in column names.

# Scale riskScore to the range [0, 1].
score$riskScore<-score$riskScore
score$riskScore_scaled <- (score$riskScore - min(score$riskScore)) / (max(score$riskScore) - min(score$riskScore))
score$riskScore<-NULL


sameSample=intersect(colnames(ctrp.pred.auc), row.names(score))
ctrp.pred.auc=ctrp.pred.auc[,sameSample,drop=F]
score=score[sameSample,,drop=F]

sameSample=intersect(colnames(prism.pred.auc), row.names(score))
prism.pred.auc=prism.pred.auc[,sameSample,drop=F]
score=score[sameSample,,drop=F]

# Identify potential drug targets.
#Use quantile() to calculate percentiles of score$riskScore.
#probs = seq(0, 1, 0.1) generates probabilities from 0 to 1 in steps of 0.1 for the deciles.
#[10] selects the 90th percentile, the cutoff for the top decile.
top.pps <- score[score$riskScore_scaled >= quantile(score$riskScore_scaled,probs = seq(0,1,0.1))[10],] # Identify samples in the top decile.
bot.pps <- score[score$riskScore_scaled <= quantile(score$riskScore_scaled,probs = seq(0,1,0.1))[2],] # Identify samples in the bottom decile.



## Calculate P values for all testable drugs on each platform and apply the BH correction separately by platform.
summarize_drugs <- function(auc) {
  high_ids <- rownames(top.pps)
  low_ids <- rownames(bot.pps)
  sample_ids <- rownames(score)
  result <- lapply(rownames(auc), function(drug) {
    high <- as.numeric(auc[drug, high_ids])
    low <- as.numeric(auc[drug, low_ids])
    high <- high[is.finite(high)]
    low <- low[is.finite(low)]
    values <- as.numeric(auc[drug, sample_ids])
    valid <- is.finite(values) & is.finite(score$riskScore_scaled)
    x <- values[valid]
    y <- score$riskScore_scaled[valid]

    log2fc <- if (length(high) && length(low) && mean(high) > 0 && mean(low) > 0) {
      log2(mean(low) / mean(high))
    } else NA_real_
    wilcoxon_p <- if (length(high) && length(low) && length(unique(c(high, low))) > 1L) {
      stats::wilcox.test(high, low, exact = FALSE)$p.value
    } else NA_real_

    rho <- spearman_p <- NA_real_
    if (length(x) >= 3L && length(unique(x)) > 1L && length(unique(y)) > 1L) {
      correlation <- stats::cor.test(x, y, method = "spearman", exact = FALSE)
      rho <- unname(correlation$estimate)
      spearman_p <- correlation$p.value
    }

    data.frame(compound_id = drug, n_high_decile = length(high), n_low_decile = length(low),
               log2FC_low_over_high = log2fc, wilcoxon_p = wilcoxon_p, n_spearman = length(x),
               spearman_rho = rho, spearman_p = spearman_p)
  })

  result <- do.call(rbind, result)
  result$wilcoxon_p_bh <- stats::p.adjust(result$wilcoxon_p, method = "BH")
  result$spearman_p_bh <- stats::p.adjust(result$spearman_p, method = "BH")
  result
}

ctrp.stats <- summarize_drugs(ctrp.pred.auc)
prism.stats <- summarize_drugs(prism.pred.auc)

# Keep the original log2FC and rho thresholds for displaying drugs.
ctrp.stats$displayed <- with(ctrp.stats, log2FC_low_over_high > 0.001 & spearman_rho < -0.63)
prism.stats$displayed <- with(prism.stats, log2FC_low_over_high > 0.001 & spearman_rho < -0.63)
statistics <- rbind(data.frame(dataset = "CTRP", ctrp.stats), data.frame(dataset = "PRISM", prism.stats))
utils::write.csv(statistics, "./results/drugtarget_BH_statistics.csv", row.names = FALSE, na = "")

ctrp.selected <- ctrp.stats[which(ctrp.stats$displayed), , drop = FALSE]
prism.selected <- prism.stats[which(prism.stats$displayed), , drop = FALSE]
if (!nrow(ctrp.selected) || !nrow(prism.selected)) {
  stop("No compounds meet the original display criteria in one or both screens.")
}

darkblue <- "#0772B9"
lightblue <- "#48C8EF"
display_name <- function(ids) sub(" \\(BRD:[^)]*\\)$", "", ids)

## 1. Left correlation plot. Point size represents the BH-adjusted P value.
plot_correlation <- function(results, line_color) {
  plot_data <- data.frame(drug = display_name(results$compound_id),
                          rho = results$spearman_rho,
                          log_p_bh = -log10(pmax(results$spearman_p_bh, .Machine$double.xmin)))
  plot_data$drug <- forcats::fct_reorder(plot_data$drug, plot_data$rho, .desc = TRUE)

  ggplot(plot_data, aes(rho, drug)) +
    geom_segment(aes(x = 0, xend = rho, yend = drug), linetype = 2, colour = line_color) +
    geom_point(aes(size = log_p_bh), colour = darkblue) +
    scale_size_continuous(range = c(2, 8), name = "-log10(BH-adjusted P)",
                          breaks = scales::breaks_pretty(n = 3),
                          guide = guide_legend(nrow = 2, byrow = TRUE)) +
    scale_x_reverse(breaks = c(0, -0.3, -0.5), expand = expansion(mult = c(0.01, 0.10))) +
    labs(x = "Correlation coefficient", y = NULL) +
    theme_classic() +
    theme(legend.position = "bottom", axis.line.y = element_blank())
}

p1 <- plot_correlation(ctrp.selected, "grey40")
p2 <- plot_correlation(prism.selected, "black")

## 2. Right AUC box plot. Stars indicate group comparison P values after BH correction across all drugs.
plot_deciles <- function(auc, results) {
  high_ids <- rownames(top.pps)
  low_ids <- rownames(bot.pps)
  ids <- results$compound_id
  labels <- display_name(ids)
  plot_data <- do.call(rbind, lapply(seq_along(ids), function(i) {
    data.frame(drug = labels[i],
               auc = as.numeric(auc[ids[i], c(high_ids, low_ids)]),
               group = rep(c("High score", "Low score"), c(length(high_ids), length(low_ids))))
  }))
  plot_data$group <- factor(plot_data$group, levels = c("High score", "Low score"))
  annotations <- data.frame(
    drug = labels,
    y = max(plot_data$auc, na.rm = TRUE),
    stars = cut(results$wilcoxon_p_bh, c(0, 0.001, 0.01, 0.05, 1),
                labels = c("***", "**", "*", ""), include.lowest = TRUE)
  )

  p <- ggplot(plot_data, aes(drug, auc, fill = group)) +
    geom_boxplot(aes(colour = group), outlier.shape = NA) +
    geom_text(data = annotations, aes(drug, y, label = stars), inherit.aes = FALSE) +
    scale_fill_manual(values = c(darkblue, lightblue)) +
    scale_colour_manual(values = c(darkblue, lightblue)) +
    labs(x = NULL, y = "Estimated AUC value", caption = "Stars denote BH-adjusted P") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 0.5, vjust = 0.5, size = 10),
          legend.position = "bottom", legend.title = element_blank(),
          plot.caption = element_text(size = 8))

  boxes <- ggplot_build(p)$data[[1]]
  p + geom_segment(data = boxes, aes(x = xmin, xend = xmax, y = middle, yend = middle),
                   colour = "white", inherit.aes = FALSE)
}

p3 <- plot_deciles(ctrp.pred.auc, ctrp.selected)
p4 <- plot_deciles(prism.pred.auc, prism.selected)

## 3. Combine the plots.
drug_plot <- plot_grid(p1, p3, p2, p4, ncol = 2, rel_widths = c(2, 2))
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
ggsave(filename = "drug target.pdf", plot = drug_plot, width = 10, height = 10, device = pdf_device)

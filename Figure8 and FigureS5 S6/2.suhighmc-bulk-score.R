


#Load packages.
library(reshape2)
library(ggpubr)
library(limma)
library(GSEABase)
library(GSVA)
library(stringr)
library(tidyr)
library(rstatix)
library(ggprism)

# Read the differentially expressed gene file.
deg <- read.csv("SUhighmc_vs_SUlowmc_pseudobulk_sig.csv", stringsAsFactors = FALSE, check.names = FALSE)

# Extract unique gene names and remove missing values.
genes <- unique(na.omit(deg$gene))

# Build the GMT record.
gene_set_name <- "SUhighmc"
description <- "NA"

gmt_line <- c(gene_set_name, description, genes)

# Write the GMT file.
write.table(
  t(gmt_line),
  file = "SUhighmc.gmt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

gmtFile="SUhighmc.gmt"               #Custom gene set file
#Read the gene set file.
expressionSets=getGmt(gmtFile)


#Read and prepare the expression data.
load("lihc_T_tpm.RData")

data <- as.matrix(exp_lihc_T)

# Verify the expression scale.
stopifnot(
  identical(
    attr(exp_lihc_T, "expression_scale"),
    "log2(TPM + 1)"
  )
)

#Run ssGSEA.
ssgseaScore=gsva(data, 
                 expressionSets, 
                 method='ssgsea', 
                 kcdf='Gaussian', 
                 abs.ranking=TRUE)
#Normalize the ssGSEA scores.
normalize=function(x){
  return((x-min(x))/(max(x)-min(x)))}
ssgseaScore=normalize(ssgseaScore)
#Export the ssGSEA scores.
ssgseaOut=rbind(id=colnames(ssgseaScore), ssgseaScore)
write.table(ssgseaOut,file="ssGSEA.result.txt",sep="\t",quote=F,col.names=F)

# Extract numeric SUhighmc signature scores.
score_df <- data.frame(
  expression = as.numeric(ssgseaScore["SUhighmc", ]),
  row.names = colnames(ssgseaScore)
)

stopifnot(
  all(is.finite(score_df$expression)),
  length(unique(score_df$expression)) > 1
)

# Define transcriptional enrichment states independently
# of overall survival time and event status.
cutoff <- median(score_df$expression)

score_df$Type <- ifelse(
  score_df$expression >= cutoff,
  "High",
  "Low"
)

# Append classification labels to sample identifiers.
exp2 <- exp_lihc_T[, rownames(score_df), drop = FALSE]

colnames(exp2) <- paste0(
  rownames(score_df),
  "_",
  score_df$Type
)

# Save the labeled expression matrix.
save(exp2, file = "LIHC_tumor_HL.RData")

# Export sample-level scores and classification labels.
write.csv(score_df, "SUhighmc_sample_labels.csv")

# Perform survival analysis separately.
library(survival)
library(survminer)

cli <- read.table(
  "TCGA_LIHC_OS.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

cli$OS.time <- cli$OS.time / 365

# Match samples using the original TCGA identifiers.
sameSample <- intersect(
  rownames(score_df),
  rownames(cli)
)

stopifnot(length(sameSample) > 0)

rt <- cbind(
  cli[sameSample, c("OS.time", "OS"), drop = FALSE],
  score_df[sameSample, , drop = FALSE]
)



# Ensure that OS.time and OS are numeric.
rt$OS.time <- as.numeric(rt$OS.time)
rt$OS <- as.numeric(rt$OS)

#Compare survival between the high- and low-expression groups and calculate the P value.
diff=survdiff(Surv(OS.time, OS) ~ Type, data=rt)  #Adapt this step to the extracted data.
pValue=1-pchisq(diff$chisq, df=1)
# Format the P value.
if(pValue < 0.001) {
  pValue_text <- "p < 0.001"
} else {
  pValue_text <- paste0("p = ", sprintf("%.3f", pValue))
}
# Fit the survival curves.
fit <- survfit(Surv(OS.time, OS) ~ Type, data = rt)
print(surv_median(fit))

pdf(file="OSsurvival.pdf",onefile = FALSE,width = 4,height =5.5)      
#Plot the survival curves.
p1=ggsurvplot(fit, 
              data=rt,
              conf.int = TRUE,
              pval = TRUE,
              pval.size = 6,
              surv.median.line = "hv",
              legend.title = "SUhighmc",
              legend.labs = c("High", "Low"),
              xlab = "Time (years)",
              ylab = "Overall survival probability",
              break.time.by = 5,
              palette = c("#E41A1C", "#377EB8"),
              risk.table = TRUE,
              risk.table.y.text.col = TRUE,
              risk.table.y.text = FALSE,
              risk.table.title = "",
              risk.table.col = "strata",
              risk.table.height = .3,
              font.title = c(16, "bold"),
              font.x = c(14),
              font.y = c(14),
              font.tickslab = c(12),
              ggtheme = theme_classic(base_size = 14)+
                theme(
                  panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
                  axis.line = element_blank() 
                ),
              tables.theme = theme_bw(base_size = 14))

print(p1)
dev.off()




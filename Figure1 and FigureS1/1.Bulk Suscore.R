library(readxl)

# ---------- 1. Create the GMT file ----------
Suc <- read_xlsx("Succinylation.xlsx", sheet = 1)

genes <- unique(toupper(trimws(Suc$gene)))
genes <- genes[!is.na(genes) & genes != ""]

gmt_line <- paste(
  c(
    "Succinylation",
    "NA",
    genes
  ),
  collapse = "\t"
)
writeLines(
  gmt_line,
  "Succinylation.gmt",
  useBytes = TRUE
)


# Load packages.
library(reshape2)
library(ggpubr)
library(limma)
library(GSEABase)
library(GSVA)
library(stringr)
library(tidyr)
library(rstatix)
library(ggprism)

gmtFile="Succinylation.gmt"               # Custom gene set file

# Load the preprocessed TCGA-LIHC TPM matrix (368 tumors and 50 adjacent normal samples).
load("lihc_NT_tpm.RData")
rt<-exp_lihc
rt=as.matrix(rt)
exp=rt[,1:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)

# Read the gene sets.
expressionSets <- getGmt(gmtFile)

actual_genes <- GSEABase::geneIds(
  expressionSets[[1]]
)

stopifnot(
  length(actual_genes) == 71L,
  setequal(actual_genes, genes)
)

# Run ssGSEA.
ssgseaScore=gsva(data, 
                 expressionSets, 
                 method='ssgsea', 
                 kcdf='Gaussian', 
                 abs.ranking=TRUE)
# Normalize the ssGSEA scores.
Normalize=function(x){
  return((x-min(x))/(max(x)-min(x)))}
ssgseaScore=Normalize(ssgseaScore)
# Export the ssGSEA scores.
ssgseaOut=rbind(id=colnames(ssgseaScore), ssgseaScore)
write.table(ssgseaOut,file="ssGSEA.result.txt",sep="\t",quote=F,col.names=F)




library(reshape2)
library(ggpubr)
library(limma)
library(GSEABase)
library(GSVA)
library(stringr)
library(tidyr)
library(rstatix)
library(ggprism)
ssgseaOut<-read.table("ssGSEA.result.txt",sep="\t",header = T,row.names = 1)
result<-t(ssgseaOut)
colnames(result)
result <- as.data.frame(result[, c("Succinylation"), drop = FALSE])

# Assign samples to groups.
group_list <- ifelse(as.numeric(str_sub(rownames(result), 14, 15)) < 10, 'Tumor', 'Normal')
group_list <- factor(group_list, levels = c("Normal", "Tumor"))
group_list

# Create the data frame.
dt <- data.frame(
  expression = as.numeric(result[, "Succinylation"]),
  group = group_list,
  row.names = rownames(result),
  check.names = FALSE
)

head(dt)
dt$expression <- as.numeric(dt$expression)
dt$group <- factor(dt$group,levels = c("Normal","Tumor"))
library(ggplot2)
library(dplyr)
str(dt)
### Define the plotting functions.
{
  "%||%" <- function(a, b) {
    if (!is.null(a)) a else b
  }
  geom_flat_violin <- function(mapping = NULL, data = NULL, stat = "ydensity",
                               position = "dodge", trim = TRUE, scale = "area",
                               show.legend = NA, inherit.aes = TRUE, ...) {
    layer(
      data = data,
      mapping = mapping,
      stat = stat,
      geom = GeomFlatViolin,
      position = position,
      show.legend = show.legend,
      inherit.aes = inherit.aes,
      params = list(
        trim = trim,
        scale = scale,
        ...
      )
    )
  }
  
  #' @rdname ggplot2-ggproto
  #' @format NULL
  #' @usage NULL
  #' @export
  GeomFlatViolin <-
    ggproto("GeomFlatViolin", Geom,
            setup_data = function(data, params) {
              data$width <- data$width %||%
                params$width %||% (resolution(data$x, FALSE) * 0.9)
              
              # ymin, ymax, xmin, and xmax define the bounding rectangle for each group
              data %>%
                group_by(group) %>%
                mutate(ymin = min(y),
                       ymax = max(y),
                       xmin = x,
                       xmax = x + width / 2)
              
            },
            
            draw_group = function(data, panel_scales, coord) {
              # Find the points for the line to go all the way around
              data <- transform(data, xminv = x,
                                xmaxv = x + violinwidth * (xmax - x))
              
              # Make sure it's sorted properly to draw the outline
              newdata <- rbind(plyr::arrange(transform(data, x = xminv), y),
                               plyr::arrange(transform(data, x = xmaxv), -y))
              
              # Close the polygon: set first and last point the same
              # Needed for coord_polar and such
              newdata <- rbind(newdata, newdata[1,])
              
              ggplot2:::ggname("geom_flat_violin", GeomPolygon$draw_panel(newdata, panel_scales, coord))
            },
            
            draw_key = draw_key_polygon,
            
            default_aes = aes(weight = 1, colour = "grey20", fill = "white", size = 0.5,
                              alpha = NA, linetype = "solid"),
            
            required_aes = c("x", "y")
    )
}
library(ggplot2)
library(ggsignif)
library(ggview)

# Set the group order consistently across plots.
dt$group <- factor(dt$group, levels = c("Normal", "Tumor"))

# Define a common theme for the figure panels.
theme_pub <- theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    plot.subtitle = element_text(size = 13, face = "plain", hjust = 0.5),
    
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 15, face = "bold", margin = margin(r = 8)),
    
    axis.text.x = element_text(size = 13, face = "bold", color = "black"),
    axis.text.y = element_text(size = 13, face = "bold", color = "black"),
    
    axis.line = element_line(linewidth = 0.8, color = "black"),
    axis.ticks = element_line(linewidth = 0.8, color = "black"),
    axis.ticks.length = unit(0.2, "cm"),
    
    legend.title = element_text(size = 13, face = "bold"),
    legend.text = element_text(size = 12),
    legend.position = "none",
    
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    
    plot.margin = margin(8, 8, 8, 8)
  )

P1 <- ggplot(dt, aes(x = group, y = expression, fill = group)) +
  # Violin plot
  geom_flat_violin(
    position = position_nudge(x = 0.1, y = 0),
    trim = TRUE,
    alpha = 0.5,
    colour = NA
  ) +
  # Scatter plot
  geom_point(
    aes(x = .55, y = expression, colour = group),
    position = position_jitter(width = 0.05),
    size = 1.8,
    alpha = 0.7,
    shape = 16
  ) +
  # Box plot
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA,
    alpha = 0.6,
    colour = "black",
    linewidth = 0.6
  ) +
  # Statistical significance
  geom_signif(
    comparisons = list(c("Normal", "Tumor")),
    map_signif_level = TRUE,
    test = "wilcox.test",
    textsize = 5,
    size = 0.6,
    tip_length = 0.01
  ) +
  # Group colors
  scale_colour_manual(values = c("Normal" = "#0072b5", "Tumor" = "#bc3c29")) +
  scale_fill_manual(values = c("Normal" = "#0072b5", "Tumor" = "#bc3c29")) +
  # Leave space between the significance annotation and the panel border.
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  # Plot title and y-axis label
  labs(
    title = "",
    y = "Bulk SUscore"
  ) +
  theme_pub +
  coord_cartesian(clip = "off")
P1
library(ggview)
P1+canvas(width=7,height=8)
ggsave(filename = "Succinylation_NT.pdf",plot = P1,width = 7,height = 8)
dev.off()




# Run the Wilcoxon test.
test_up <- wilcox.test(expression ~ group, data = dt)
p_up <- test_up$p.value
# Format the p-value for display.
format_p_value <- function(p) {
  if (p < 0.0001) {
    return("< 0.0001")
  } else {
    return(paste0("= ", format.pval(p, digits = 4, eps = 0.0001)))
  }
}
# Assign significance stars.
signif_label <- ifelse(p_up < 0.001, "***",
                       ifelse(p_up < 0.01, "**",
                              ifelse(p_up < 0.05, "*", "ns")))

p_box <- ggplot(dt, aes(x = group, y = expression, fill = group)) +
  # Hide box plot outliers to avoid duplicating the jittered points.
  geom_boxplot(
    width = 0.5,
    outlier.shape = NA,
    alpha = 0.85,
    color = "black",
    linewidth = 0.6
  ) +
  # Show individual observations.
  geom_jitter(
    aes(color = group),
    width = 0.12,
    size = 1.8,
    alpha = 0.6
  ) +
  # Group colors
  scale_fill_manual(values = c(Normal = "#0072b5", Tumor = "#bc3c29")) +
  scale_color_manual(values = c(Normal = "#0072b5", Tumor = "#bc3c29")) +
  
  # Leave room above the data for the significance annotation.
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  # Style the plot.
  theme_classic(base_size = 14) +
  theme(
    text = element_text(face = "bold", color = "black"),
    plot.title = element_text(size = 16, hjust = 0.5),
    axis.title.x = element_blank(),
    axis.title.y = element_text(size = 15, margin = margin(r = 8)),
    axis.text.x = element_text(size = 13, color = "black"),
    axis.text.y = element_text(size = 13, color = "black"),
    axis.line = element_line(linewidth = 0.8),
    axis.ticks = element_line(linewidth = 0.8),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    plot.margin = margin(8, 8, 8, 8),
    legend.position = "none"
  ) +
  labs(
    title = "",
    y = "Bulk SUscore"
  ) +
  # Add the precomputed significance label.
  geom_signif(
    comparisons = list(c("Normal", "Tumor")),
    annotations = signif_label,
    textsize = 5,
    y_position = max(dt$expression) * 1.12,  # Allow extra space above the points.
    tip_length = 0.01,
    size = 0.6
  ) +
  # Prevent clipping.
  coord_cartesian(clip = "off")
p_box
ggsave(filename = "Succinylation_NT_box.pdf",plot = p_box,width = 8,height = 8,
  units = "cm",
  device = cairo_pdf
)
dev.off()


# Load packages.
library(limma)
library(ggpubr)

# Use the sample scores as input.
rt=dt
geneName=colnames(rt)[1]

# Extract matched normal and tumor samples.
NormalData=rt[rt$group=="Normal",1,drop=F]
NormalData=as.matrix(NormalData)
rownames(NormalData) <- substr(rownames(NormalData), 1, 12)
NormalData=avereps(NormalData)

TumorData=rt[rt$group=="Tumor",1,drop=F]
TumorData=as.matrix(TumorData)
rownames(TumorData) <- substr(rownames(TumorData), 1, 12)
TumorData=avereps(TumorData)

sameSample=intersect(row.names(NormalData), row.names(TumorData))
sameSample
data=cbind(NormalData[sameSample,,drop=F], TumorData[sameSample,,drop=F])
colnames(data)=c("Normal", "Tumor")
data=as.data.frame(data)
data <- data %>%
  tibble::rownames_to_column("SampleID")
data=as.data.frame(data)

library(tidyr)
library(dplyr)
library(ggplot2)
library(ggpubr)

# Reshape to long format for plotting individual points.
data_long <- data %>%
  pivot_longer(
    cols = c(Normal, Tumor),
    names_to = "Condition",
    values_to = "Expression"
  )

# Prepare paired data in wide format for line segments.
data_wide <- data %>%
  mutate(PairID = row_number())  # Add a pair identifier.

library(ggplot2)
library(ggpubr)

# Plot paired samples.
paired_plot <- ggplot(data_long, aes(x = Condition, y = Expression)) +
  # Color points by group.
  geom_point(
    aes(color = Condition),
    size = 3,
    alpha = 0.8
  ) +
  # Connect paired samples with black lines.
  geom_line(
    aes(group = SampleID),  # Connect observations with the same sample ID.
    color = "black",        # Line color
    #linetype = "dashed",    # Dashed line option
    linewidth = 0.5         # Line width
  ) +
  # Add significance stars for the paired comparison.
  stat_compare_means(
    paired = TRUE,
    method = "t.test",
    comparisons = list(c("Normal", "Tumor")),
    label = "p.signif",
    label.x = 1.5,
    label.y = max(data_long$Expression) * 1.10,  # Position the label above the points.
    symnum.args = list(
      cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
      symbols = c("****", "***", "**", "*", "ns")
    ),
    size = 6 # Size of the significance stars
  ) +
  # Set the colors and theme.
  scale_color_manual(values = c("Normal" = "#377EB8", "Tumor" = "#E41A1C")) +
  #scale_y_continuous(limits = c(0, 1.2), breaks = seq(0, 1.2, 0.3)) +  # Y-axis range and breaks
  labs(x = "", y = "Succinylation score") +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 16, color = "black"),
    axis.text.y = element_text(size = 16, color = "black"),
    axis.title.y = element_text(face = "bold", margin = margin(r = 10))
  )

# Display the plot.
print(paired_plot)
library(ggview)
paired_plot+canvas(width = 5, height = 5.5)
# Save the plot as a PDF.
ggsave("Succinylation_paired_plot.pdf", width = 5, height = 5.5, dpi = 300)
dev.off()




# Plot survival curves.
# Exclude normal samples.
data=dt[dt$group=="Tumor",1,drop=F]
# Format the sample IDs to match the survival table before merging.
library(dplyr)
data <- data %>%
  mutate(ID = rownames(data)) %>%
  select(ID, everything())
data <- data[grep(".01A$", data[, 1]), ]
row.names(data)<-data$ID
row.names(data) <- gsub("A$", "", row.names(data))
row.names(data) <- gsub("\\.", "-", row.names(data))
data$ID<-NULL

library(limma)
library(survival)
library(survminer)

# Read the TCGA-LIHC survival data and match the sample ID format used above.
cli=read.table("TCGA-LIHC.survival.tsv", header=T, sep="\t", check.names=F, row.names=1)
rownames(cli) <- sub("A$", "", rownames(cli))
colnames(cli)

################################################################################
#Overall Survival
################################################################################
cli<-cli[,c("OS","OS.time")]
cli$OS.time=cli$OS.time/365

# Merge the survival data and scores for matching samples.
sameSample=intersect(row.names(data), row.names(cli))
sameSample
data=data[sameSample,,drop=F]
cli=cli[sameSample,,drop=F]
rt=cbind(cli, data)

################################################################################
# Group samples by the median score for survival analysis.
################################################################################
Type=ifelse(rt[,"expression"]>median(rt[,"expression"]), "High", "Low")
rt=cbind(as.data.frame(rt), Type)
write.csv(rt,"OS_Group.csv")

rt<-read.csv("OS_Group.csv",header = T,row.names = 1)
rt=rt[, c("OS.time", "OS", "Type")]

# Ensure that OS.time and OS are numeric.
rt$OS.time <- as.numeric(rt$OS.time)
rt$OS <- as.numeric(rt$OS)

# Compare survival between the high- and low-score groups.
diff=survdiff(Surv(OS.time, OS) ~ Type, data=rt)  # Use the survival fields for the selected endpoint.
pValue=1-pchisq(diff$chisq, df=1)
# Format the p-value.
if(pValue < 0.001) {
  pValue_text <- "p < 0.001"
} else {
  pValue_text <- paste0("p = ", sprintf("%.3f", pValue))
}
# Fit the survival curves.
fit <- survfit(Surv(OS.time, OS) ~ Type, data = rt)
print(surv_median(fit))

pdf(file="OSsurvival.pdf",onefile = FALSE,
    width = 4,height =5)      
# Plot the survival curves.
p1=ggsurvplot(
  fit, 
  data=rt,
  conf.int=F,
  pval=pValue_text,
  pval.size=6,
  surv.median.line = "hv",
  legend.title = "Score",
  legend.labs = c("High", "Low"),
  xlab = "Time (years)",
  ylab = "Survival probability",
  break.time.by = 2.5,
  palette=c("#E41A1C", "#377EB8"),
  risk.table=TRUE,
  risk.table.title="",
  risk.table.col = "strata",
  risk.table.height=.25
)
# Set the main plot border.
p1$plot <- p1$plot +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )
# Style the risk table.
p1$table <- p1$table +
  theme(
    axis.title.x = element_blank(),
    # Hide axis lines and ticks to avoid overlap with the border.
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.margin = margin(0.1, 0.3, 0.6, 0.3, "cm"),
    axis.text.x = element_text(size = 12, color = "black"),
    text = element_text(size = 12),
    # Keep only the outer border.
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("High" = "#E41A1C", "Low" = "#377EB8"))
print(p1)
dev.off()


################################################################################
#Progression Free Survival
################################################################################
cli <- read.table("TCGA-LIHC.survival.tsv", header=TRUE, sep="\t", check.names=FALSE, row.names=1)
rownames(cli) <- sub("A$", "", rownames(cli))
# Extract the PFS event indicator and follow-up time.
cli <- cli[, c("PFS", "PFS.time")]
cli$PFS.time <- cli$PFS.time / 365

# Merge the survival data and scores.
sameSample <- intersect(row.names(data), row.names(cli))
data <- data[sameSample, , drop=FALSE]
cli <- cli[sameSample, , drop=FALSE]
rt <- cbind(cli, data)

# Recalculate the score groups for the PFS analysis.
Type <- ifelse(rt[, "expression"] > median(rt[, "expression"]), "High", "Low")
rt <- cbind(rt, Type)
# Keep only the required columns.
rt <- rt[, c("PFS.time", "PFS", "Type")]

# Convert the PFS fields to numeric values.
rt$PFS.time <- as.numeric(rt$PFS.time)
rt$PFS <- as.numeric(rt$PFS)

################################################################################
# Run the log-rank test.
################################################################################
diff <- survdiff(Surv(PFS.time, PFS) ~ Type, data = rt)
pValue <- 1 - pchisq(diff$chisq, df = 1)

# Format the p-value.
if (pValue < 0.001) {
  pValue_text <- "p < 0.001"
} else {
  pValue_text <- paste0("p = ", sprintf("%.3f", pValue))
}

# Fit the survival curves.
fit <- survfit(Surv(PFS.time, PFS) ~ Type, data = rt)

pdf(file="PFSsurvival.pdf", onefile=FALSE, width=4, height=5)
p1 <- ggsurvplot(
  fit,
  data = rt,
  conf.int = FALSE,
  pval = pValue_text,
  pval.size = 6,
  surv.median.line = "hv",
  legend.title = "Score",
  legend.labs = c("High", "Low"),
  xlab = "Time (years)",
  ylab = "Progression-free survival",
  break.time.by = 2.5,
  palette = c("#E41A1C", "#377EB8"),
  risk.table = TRUE,
  risk.table.title = "",
  risk.table.col = "strata",
  risk.table.y.text.col = TRUE,
  risk.table.height = 0.25
)
# Match the main plot border to the OS plot.
p1$plot <- p1$plot +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )
# Use the same risk table styling as in the OS plot.
p1$table <- p1$table +
  theme(
    axis.title.x = element_blank(),
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.margin = margin(0.1, 0.3, 0.6, 0.3, "cm"),
    axis.text.x = element_text(size = 12, color = "black"),
    text = element_text(size = 12),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    panel.grid = element_blank()
  )

print(p1)
dev.off()




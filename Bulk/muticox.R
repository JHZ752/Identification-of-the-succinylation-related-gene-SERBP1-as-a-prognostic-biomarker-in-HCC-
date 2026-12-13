# Usage:
#   Rscript muticox.R --screen [input_dir] [screen_output_dir] [current_gene_file]
#   Rscript muticox.R --fit [input_dir] [model_output_dir] [selected_gene_file]
# From RStudio, source the script from the cohort input directory for a single model.
if (.Platform$OS.type == "windows" && !l10n_info()[["UTF-8"]]) {
  invisible(suppressWarnings(Sys.setlocale("LC_CTYPE", "Chinese (Simplified)_China.utf8")))
}

invoked_directly <- sys.nframe() == 0L
args <- if (invoked_directly) commandArgs(trailingOnly = TRUE) else character()
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
script_dir <- if (invoked_directly && length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[1L]), mustWork = TRUE))
} else {
  active_source <- if (!invoked_directly) sys.frame(1L)$ofile else NULL
  if (is.null(active_source)) getwd() else dirname(normalizePath(active_source, mustWork = TRUE))
}
mode <- if (length(args)) args[1L] else "--fit"
if (!mode %in% c("--fit", "--screen")) stop("Use --screen or --fit. See the script header for usage.")
argument <- function(i, default) if (length(args) >= i) args[i] else default
input_dir <- normalizePath(argument(2L, if (invoked_directly) script_dir else getwd()), mustWork = TRUE)
output_dir <- argument(3L, if (mode == "--screen") file.path(input_dir, "ROC_gene_screen") else input_dir)
gene_file <- normalizePath(argument(4L, file.path(input_dir, "intersectGenes.txt")), mustWork = TRUE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir, mustWork = TRUE)

source(file.path(script_dir, "cox_gene_screen.R"), encoding = "UTF-8", local = TRUE)
if (mode == "--screen") {
  screen_gene_pairs(input_dir, output_dir, gene_file)
  quit(save = "no")
}

genes_requested <- unique(read.delim(gene_file, check.names = FALSE)[[1L]])
cohort_inputs <- prepare_cohorts(input_dir, genes_requested, include_gse14520 = TRUE)
for (name in c("TCGA", "ICGC", "OEP000321")) {
  missing <- setdiff(genes_requested, colnames(cohort_inputs[[name]]))
  if (length(missing)) stop("Genes missing from ", name, ": ", paste(missing, collapse = ", "))
}
if (invoked_directly) setwd(output_dir)
for (name in names(cohort_inputs)) {
  utils::write.csv(cohort_inputs[[name]], paste0(name, "TimeExp.csv"))
}

##多因素回归构建模型
library(survival)
library(tibble)
library(tidyverse)
library(data.table)
library(survminer)
library(timeROC)
library(survcomp)
library(ComplexHeatmap)
library(circlize)
library(grid)

options(stringsAsFactors = FALSE)
Sys.setenv(LANGUAGE = "en")

### 1. 读取数据集 --------------------------------------------------
TCGA <- read.csv("TCGATimeExp.csv", header = TRUE, row.names = 1, check.names = FALSE)
ICGC <- read.csv("ICGCTimeExp.csv", header = TRUE, row.names = 1, check.names = FALSE)
OEP000321 <- read.csv("OEP000321TimeExp.csv", header = TRUE, row.names = 1, check.names = FALSE)

### 2. 生存时间统一到“年” ------------------------------------------------
TCGA$OS.time <- TCGA$OS.time / 365
ICGC$OS.time <- ICGC$OS.time / 365
OEP000321$OS.time <- OEP000321$OS.time / 12

sig_genes <- colnames(TCGA)[!(colnames(TCGA) %in% c("OS.time", "OS"))]

### =========================================================
### 10. 多因素 Cox + step 逐步筛选
### =========================================================
cox_data <- TCGA[, c("OS.time", "OS", sig_genes), drop = FALSE]

multiCox <- coxph(Surv(OS.time, OS) ~ ., data = cox_data)
multiCox <- step(multiCox, direction = "both", trace = 0) 
multiCoxSum <- summary(multiCox)

outMultiTab <- data.frame(
  gene = rownames(multiCoxSum$coefficients),
  coef = multiCoxSum$coefficients[, "coef"],
  HR = multiCoxSum$conf.int[, "exp(coef)"],
  HR.95L = multiCoxSum$conf.int[, "lower .95"],
  HR.95H = multiCoxSum$conf.int[, "upper .95"],
  pvalue = multiCoxSum$coefficients[, "Pr(>|z|)"],
  row.names = NULL
)

write.table(outMultiTab, "MultiCox_result.txt",
            sep = "\t", row.names = FALSE, quote = FALSE)

#绘制mutiCOX森林图
library(survival)
library(forestplot)
library(grid)

cox_result <- summary(multiCox)

feature <- rownames(cox_result$coefficients)
p_value <- cox_result$coefficients[, "Pr(>|z|)"]

hr    <- cox_result$conf.int[, "exp(coef)"]
lower <- cox_result$conf.int[, "lower .95"]
upper <- cox_result$conf.int[, "upper .95"]

table_text <- cbind(
  c("Features", feature),
  c(
    "p-value",
    format.pval(p_value, digits = 2, eps = 0.001)
  ),
  c(
    "Hazard Ratio (95%CI)",
    sprintf("%.2f (%.2f–%.2f)", hr, lower, upper)
  )
)

# 横线位置
horizontal_lines <- list(
  # 表头下方
  "2" = gpar(
    lwd = 1.5,
    col = "gray40"
  )
)

# 最后一行下方
horizontal_lines[[as.character(length(hr) + 2)]] <- gpar(
  lwd = 1.5,
  col = "gray40"
)

pdf(
  "multiCOX_forest.pdf",
  width = 7,
  height = 4.5,
  onefile = TRUE
)

forestplot(
  labeltext = table_text,
  
  mean  = c(NA, log2(hr)),
  lower = c(NA, log2(lower)),
  upper = c(NA, log2(upper)),
  
  graph.pos = 3,
  zero = 0,
  xlog = FALSE,
  xlab = "log2(Hazard Ratio (95% CI))",
  
  # 避免产生空白第一页
  new_page = FALSE,
  
  # 控制森林图区域实际宽度
  graphwidth = unit(0.40, "npc"),
  
  boxsize = 0.18,
  
  # 使用自动行高，使内容适应PDF高度
  lineheight = "auto",
  
  colgap = unit(4, "mm"),
  mar = unit(c(8, 5, 8, 5), "mm"),
  
  is.summary = c(
    TRUE,
    rep(FALSE, length(hr))
  ),
  
  align = c("l", "l", "r"),
  
  txt_gp = fpTxtGp(
    label = gpar(cex = 1.0),
    ticks = gpar(cex = 0.9),
    xlab = gpar(cex = 1.0),
    summary = gpar(
      fontface = "bold",
      cex = 1.0
    )
  ),
  
  col = fpColors(
    box = "red",
    line = "gray40",
    zero = "gray50"
  ),
  
  hrzl_lines = horizontal_lines,
  lty.ci = 2,
  lwd.ci = 1.5,
  ci.vertices = TRUE,
  ci.vertices.height = 0.10
)

dev.off()


cc<-as.data.frame(multiCox$coefficients)
cc$gene<-rownames(cc)
colnames(cc)[1] <- "Coefficient"

cc$group=ifelse(cc$Coefficient<0,'neg','pos')
p1<-ggplot(cc,aes(Coefficient,reorder(gene,Coefficient)))+
  geom_bar(stat = 'identity',aes(fill=group),width = 0.8)+
  scale_fill_manual(values = c('#1874CD','#CD3333'))+
  theme_bw()+theme(panel.grid = element_blank(),legend.position = 'none')+
  labs(y='Gene')
if (interactive() && rstudioapi::isAvailable()) {
  print(p1 + ggview::canvas(width = 6, height = 5))
}
ggsave(filename = "coefficient.pdf", plot = p1, width = 6, height = 5)


### =========================================================
### 18. 根据最终模型计算风险评分
### =========================================================
final_genes <- outMultiTab$gene
final_coef <- outMultiTab$coef
names(final_coef) <- outMultiTab$gene

calc_risk <- function(df, genes, coef_vec){
  expr <- as.matrix(df[, genes, drop = FALSE])
  storage.mode(expr) <- "numeric"
  coef_use <- coef_vec[colnames(expr)]
  as.vector(expr %*% coef_use)
}

train <- TCGA
vali1 <- ICGC
vali2 <- OEP000321


train$riskScore <- calc_risk(train, final_genes, final_coef)
vali1$riskScore <- calc_risk(vali1, final_genes, final_coef)
vali2$riskScore <- calc_risk(vali2, final_genes, final_coef)

### =========================================================
### 19. 训练集风险中位数分组
### =========================================================
group_risk <- function(df){
  cutoff <- median(df$riskScore, na.rm = TRUE)
  df$riskGroup <- ifelse(df$riskScore >= cutoff, "High", "Low")
  df$riskGroup <- factor(df$riskGroup, levels = c("Low", "High"))
  df
}

train <- group_risk(train)
vali1 <- group_risk(vali1)
vali2 <- group_risk(vali2)


### =========================================================
### 20. 导出 risk3 输入文件
### =========================================================
save_risk_file <- function(df, genes, filename){
  out <- df[, c("OS.time", "OS", genes, "riskScore", "riskGroup"), drop = FALSE]
  colnames(out)[ncol(out)] <- "Risk"
  write.table(out, filename, sep = "\t", quote = FALSE, row.names = TRUE)
}

save_risk_file(train, final_genes, "risk.train.txt")
save_risk_file(vali1, final_genes, "risk.ICGC.txt")
save_risk_file(vali2, final_genes, "risk.OEP000321.txt")

### =========================================================
### 13. KM 生存曲线
### =========================================================
plot_km <- function(df, title){
  fit <- survfit(Surv(OS.time, OS) ~ riskGroup, data = df)
  ggsurvplot(
    fit,
    data = df,
    pval = TRUE,
    risk.table = TRUE,
    risk.table.height = 0.25, # 风险表高度比例
    risk.table.y.text.col =TRUE,
    risk.table.y.text =FALSE,
    conf.int = TRUE,
    title = title,
    legend.title = "Risk Group",
    legend.labs = c("Low", "High"),
    font.title = c(16, "bold"),
    font.x = c(14),
    font.y = c(14),
    font.tickslab = c(12),
    palette = c('#1874CD','#CD3333'),
    ggtheme = theme_bw(base_size = 14)
  )
}

pdf("KM_train.pdf", width = 4.5, height = 5.5)
print(plot_km(train, "Training Set"))
dev.off()

pdf("KM_ICGC.pdf", width = 4.5, height = 5.5)
print(plot_km(vali1, "ICGC"))
dev.off()

pdf("KM_OEP000321.pdf", width = 4.5, height = 5.5)
vali2$riskGroup <- factor(vali2$riskGroup, levels = c("Low", "High")) 
print(plot_km(vali2, "OEP000321"))
dev.off()




####使用 survivalROC 画 1 年 ROC
library(survivalROC)
library(timeROC)
library(ggplot2)
library(dplyr)
library(grid)
library(cowplot)
library(patchwork)
library(survivalROC)
library(ggplot2)
library(dplyr)

plot_survivalROC <- function(df, outname, time_point = 1){
  rt <- df[, c("OS.time", "OS", "riskScore")]
  
  pdf(outname, width = 6, height = 6)
  par(oma = c(0.5, 1, 0, 1), font.lab = 1.5, font.axis = 1.5)
  
  roc <- survivalROC(
    Stime = rt$OS.time,
    status = rt$OS,
    marker = rt$riskScore,
    predict.time = time_point,
    method = "KM"
  )
  
  plot(roc$FP, roc$TP, type = "l", xlim = c(0,1), ylim = c(0,1),
       col = "red", xlab = "False positive rate", ylab = "True positive rate",
       main = paste0("ROC curve (AUC = ", round(roc$AUC, 3), ")"),
       lwd = 2, cex.main = 1.3, cex.lab = 1.2, cex.axis = 1.2, font = 1.2)
  abline(0, 1, lty = 2)
  dev.off()
  
  return(roc)
}
roc_train_1y <- plot_survivalROC(train, "ROC_train_1year.pdf", 1)
roc_vali1_1y <- plot_survivalROC(vali1, "ROC_ICGC_1year.pdf", 1)
roc_vali2_1y <- plot_survivalROC(vali2, "ROC_OEP000321_1year.pdf", 1)


##使用 timeROC 画 1、2、3 年 ROC
library(timeROC)
library(ggplot2)
library(dplyr)

plot_timeROC_smooth <- function(df, outname, times = c(1, 2, 3)){
  roc_df <- df[, c("OS.time", "OS", "riskScore")]
  
  result <- timeROC(
    T = roc_df$OS.time,
    delta = roc_df$OS,
    marker = roc_df$riskScore,
    cause = 1,
    times = times,
    iid = TRUE
  )
  
  dat_list <- lapply(seq_along(times), function(i){
    data.frame(
      fpr = as.numeric(result$FP[, i]),
      tpr = as.numeric(result$TP[, i]),
      time = paste0(times[i], "-year"),
      AUC = round(result$AUC[i], 3)
    )
  })
  
  dat <- do.call(rbind, dat_list)
  
  # 为了在图例里显示 AUC，构造标签
  auc_labels <- paste0(times, "-year (AUC=", round(result$AUC, 3), ")")
  names(auc_labels) <- paste0(times, "-year")
  
  p <- ggplot(dat, aes(x = fpr, y = tpr, color = time)) +
    geom_smooth(se = FALSE, linewidth = 1.2, method = "loess", span = 0.25) +
    geom_abline(intercept = 0, slope = 1, color = "grey50", linetype = 2) +
    scale_color_manual(
      values = c("#E41A1C", "#377EB8", "#4DAF4A"),
      labels = auc_labels,
      name = NULL
    ) +
    theme_bw(base_size = 14) +
    theme(
      panel.grid = element_blank(),
      legend.background = element_rect(
        fill = "white",
        colour = "black",
        linewidth = 0.3
      ),
      legend.position = c(0.72, 0.18),
      axis.text = element_text(color = "black"),
      axis.title = element_text(face = "bold")
    ) +
    scale_x_continuous(expand = c(0.005, 0.005), limits = c(0, 1)) +
    scale_y_continuous(expand = c(0.005, 0.005), limits = c(0, 1)) +
    labs(
      x = "1 - Specificity",
      y = "Sensitivity"
    ) +
    coord_fixed()
  
  pdf(outname, width = 6, height = 6)
  print(p)
  dev.off()
  
  return(result)
}

timeROC_train <- plot_timeROC_smooth(train, "timeROC_train.pdf", times = c(1, 2, 3))
timeROC_vali1 <- plot_timeROC_smooth(vali1, "timeROC_ICGC.pdf", times = c(1, 2, 3))
timeROC_vali2 <- plot_timeROC_smooth(vali2, "timeROC_OEP000321.pdf", times = c(1, 2, 3))

# Numeric AUCs from the same objects used to generate the six ROC plots.
utils::write.csv(data.frame(
  cohort = c("TCGA", "ICGC", "OEP000321"),
  n = c(nrow(train), nrow(vali1), nrow(vali2)),
  KM_1y = c(roc_train_1y$AUC, roc_vali1_1y$AUC, roc_vali2_1y$AUC),
  IPCW_1y = c(timeROC_train$AUC[1], timeROC_vali1$AUC[1], timeROC_vali2$AUC[1]),
  IPCW_2y = c(timeROC_train$AUC[2], timeROC_vali1$AUC[2], timeROC_vali2$AUC[2]),
  IPCW_3y = c(timeROC_train$AUC[3], timeROC_vali1$AUC[3], timeROC_vali2$AUC[3])
), "selected_model_cohort_ROC.csv", row.names = FALSE)


### =========================================================
### 15. 风险分布图
### =========================================================
library(pheatmap)

bioRiskPlot <- function(inputFile = NULL, project = NULL){
  
  rt <- read.table(inputFile, header = TRUE, sep = "\t", check.names = FALSE, row.names = 1)
  
  # 兼容 Risk / riskGroup
  if("Risk" %in% colnames(rt)){
    rt$Risk <- rt$Risk
  } else if("riskGroup" %in% colnames(rt)){
    rt$Risk <- rt$riskGroup
  } else {
    stop("输入文件中未找到 Risk 或 riskGroup 列。")
  }
  
  # 统一成 low/high
  rt$Risk <- tolower(as.character(rt$Risk))
  rt$Risk[rt$Risk %in% c("low")] <- "low"
  rt$Risk[rt$Risk %in% c("high")] <- "high"
  rt$Risk <- factor(rt$Risk, levels = c("low", "high"))
  
  # 按风险评分排序
  rt <- rt[order(rt$riskScore), ]
  
  # 风险曲线图
  riskClass <- rt$Risk
  lowLength <- sum(riskClass == "low", na.rm = TRUE)
  highLength <- sum(riskClass == "high", na.rm = TRUE)
  lowMax <- max(rt$riskScore[riskClass == "low"], na.rm = TRUE)
  
  line <- rt$riskScore
  line[line > 10] <- 10
  
  pdf(file = paste0(project, ".riskScore.pdf"), width = 7, height = 4)
  plot(line, type = "p", pch = 20,
       xlab = "Patients (increasing risk score)",
       ylab = "Risk score",
       col = c(rep("#1874CD", lowLength), rep("#CD3333", highLength)))
  abline(h = lowMax, v = lowLength, lty = 2)
  legend("topleft", c("High risk", "Low risk"),
         bty = "n", pch = 19,
         col = c("#CD3333", "#1874CD"), cex = 1.2)
  dev.off()
  
  # 生存状态图
  color <- as.vector(rt$OS)
  color[color == 1] <- "#CD3333"
  color[color == 0] <- "#1874CD"
  
  pdf(file = paste0(project, ".survStat.pdf"), width = 7, height = 4)
  plot(rt$OS.time, pch = 19,
       xlab = "Patients (increasing risk score)",
       ylab = "Survival time",
       col = color)
  legend("topleft", c("Dead", "Alive"),
         bty = "n", pch = 19,
         col = c("#CD3333", "#1874CD"), cex = 1.2)
  abline(v = lowLength, lty = 2)
  dev.off()
  
  # 风险热图
  ann_colors <- list()
  bioCol <- c("#03BCBF", "#FE9289")
  names(bioCol) <- c("low", "high")
  ann_colors[["Risk"]] <- bioCol
  
  # 自动识别基因表达列：去掉OS.time、OS、riskScore、Risk
  expr_cols <- setdiff(colnames(rt), c("OS.time", "OS", "riskScore", "Risk"))
  if(length(expr_cols) < 1){
    stop("未找到可用于热图的基因表达列。")
  }
  
  rt1 <- as.matrix(rt[, expr_cols, drop = FALSE])
  rt1 <- t(rt1)
  
  annotation <- data.frame(Risk = rt$Risk)
  rownames(annotation) <- rownames(rt)
  
  pdf(file = paste0(project, ".heatmap.pdf"), width = 7, height = 4)
  pheatmap(rt1,
           annotation = annotation,
           annotation_colors = ann_colors,
           cluster_cols = FALSE,
           cluster_rows = FALSE,
           show_colnames = FALSE,
           scale = "row",
           color = colorRampPalette(c(rep('#1874CD', 3.5), "white", rep('#CD3333', 3.5)))(50),
           fontsize_col = 3,
           fontsize = 7,
           fontsize_row = 8)
  dev.off()
}
save_risk_file <- function(df, filename){
  out <- df[, c("OS.time", "OS", final_genes, "riskScore", "riskGroup"), drop = FALSE]
  colnames(out)[ncol(out)] <- "Risk"
  write.table(out, filename, sep = "\t", quote = FALSE, row.names = TRUE)
}

save_risk_file(train, "risk.train.txt")
save_risk_file(vali1, "risk.ICGC.txt")
save_risk_file(vali2, "risk.OEP000321.txt")
bioRiskPlot("risk.train.txt", "train")
bioRiskPlot("risk.ICGC.txt", "ICGC")
bioRiskPlot("risk.OEP000321.txt", "OEP000321")



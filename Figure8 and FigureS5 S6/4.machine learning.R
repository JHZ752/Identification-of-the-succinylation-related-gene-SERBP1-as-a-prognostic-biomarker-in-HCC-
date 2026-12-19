


# =========================
# Decision tree (DT) feature selection with adjustable tree and plot settings
#============================
# Tree complexity parameters
TREE_CP        <- 0.0001  # Smaller cp values allow larger trees.
TREE_MINSPLIT  <- 2       # Minimum number of observations required to attempt a split
TREE_MINBUCKET <- 1       # Minimum number of observations in a terminal node
TREE_MAXDEPTH  <- 18      # Maximum tree depth
TREE_XVAL      <- 10      # Number of cross-validation folds for pruning

# Tree plot settings
PLOT_WIDTH     <- 18      # PDF width
PLOT_HEIGHT    <- 14      # PDF height
PLOT_CEX       <- 2.0     # Text size for node labels

# ==== 1. Load the required packages ====
library(rpart)
library(ggplot2)
library(reshape2)
library(caret)
library(rpart.plot)

# ==== 2. Read the expression data and group labels ====
dat_t <- read.csv("unigene_exp.csv", header=TRUE, check.names=FALSE, row.names=1)

sample_names <- rownames(dat_t)
Y <- ifelse(grepl("_Low$", sample_names), 0,
            ifelse(grepl("_High$", sample_names), 1, NA))
if (any(is.na(Y))) stop("样本名需以_Low/_High结尾")
X <- as.data.frame(dat_t)
y <- as.factor(Y)

# ==== 3. Standardize gene expression ====
X_scaled <- as.data.frame(scale(X))

# ==== 4. Fit the classification tree (CART) ====
set.seed(123456)
dt_fit <- rpart(
  y ~ .,
  data = X_scaled,
  method = "class",
  control = rpart.control(
    cp        = TREE_CP,
    minsplit  = TREE_MINSPLIT,
    minbucket = TREE_MINBUCKET,
    maxdepth  = TREE_MAXDEPTH,
    xval      = TREE_XVAL
  )
)

# ==== 5. Extract feature importance ====
imp <- dt_fit$variable.importance
imp <- sort(imp, decreasing=TRUE)
imp_tab <- data.frame(Gene=names(imp), Importance=as.numeric(imp))
write.csv(imp_tab, "DT_FeatureImportance_All.csv", row.names=FALSE)

# Export the top N genes.
# Set the number of genes to display.
TOP_N <- 20
top_n <- min(nrow(imp_tab), TOP_N)
top_imp <- head(imp_tab, top_n)

write.csv(top_imp, "DT_Top20_Genes.csv", row.names=FALSE)

# ==== 6. Plot a bar chart of the top N genes ====
top_n <- min(length(imp), TOP_N)
top_imp <- head(imp_tab, top_n)
top_imp$Gene <- factor(top_imp$Gene, levels=rev(top_imp$Gene))
pdf("DT_Top20_FeatureImportance.pdf", width=7, height=5)
ggplot(top_imp, aes(x=Gene, y=Importance, fill=Importance)) +
  geom_bar(stat="identity") +
  coord_flip() +
  scale_fill_gradient(low="skyblue", high="darkorange") +
  labs(title = sprintf("Top%d Feature Importance (DT)",top_n),
       x = "Gene", y = "Importance (DT)") +
  theme_bw()
dev.off()


# ==== 8. Plot the full decision tree at a large size ====
pdf("DT_LargeTree.pdf", width=PLOT_WIDTH, height=PLOT_HEIGHT)
rpart.plot(
  dt_fit,
  main="Large Decision Tree (Full)",
  cex = PLOT_CEX,
  extra = 106,
  box.palette = "GnBu",
  under = TRUE,
  branch.lty = 1,
  shadow.col = "gray"
)
dev.off()

# ==== 9. Prune the tree and export both versions ====
cp_opt <- dt_fit$cptable[which.min(dt_fit$cptable[,"xerror"]),"CP"]
dt_pruned <- prune(dt_fit, cp=cp_opt)
pdf("DT_FullTree.pdf", width=15, height=10)
rpart.plot(dt_fit, main="Full Decision Tree", cex=1.5, box.palette="Blues")
dev.off()
pdf("DT_PrunedTree.pdf", width=12, height=8)
rpart.plot(dt_pruned, main="Pruned Decision Tree", cex=1.5, box.palette="OrRd")
dev.off()

# ==== 10. Compute the training confusion matrix ====
dt_pred <- predict(dt_fit, X_scaled, type="class")
cm <- caret::confusionMatrix(dt_pred, y)
print(cm)
write.csv(data.frame(Sample=rownames(X_scaled),
                     TrueLabel=y,
                     PredLabel=dt_pred),
          "DT_Sample_Prediction.csv", row.names=FALSE)

# ==== 11. Compare expression of the top 20 genes across groups using box plots ====
top20_genes <- as.character(top_imp$Gene[1:min(20, nrow(top_imp))])
expr_sub <- as.data.frame(scale(dat_t[, top20_genes, drop=FALSE]))
expr_sub$Group <- y
expr_melt <- melt(expr_sub, id.vars="Group")
pdf("DT_Top20Gene_Boxplot.pdf", width=9, height=5)
ggplot(expr_melt, aes(x=Group, y=value, fill=Group)) +
  geom_boxplot() +
  facet_wrap(~variable, scales="free_y") +
  theme_bw() +
  labs(title = "Top20 DT Genes Expression by Group",
       x = "Group", y = "Normalized Expression")
dev.off()






# ======================== GBM feature selection ========================

# 0. Load packages.
library(gbm)
library(ggplot2)
library(caret)
library(reshape2)
library(viridis)
library(Rtsne)
# 1. Read and prepare the data.
dat_t <- read.csv("unigene_exp.csv", header=TRUE, check.names=FALSE, row.names=1)

sample_names <- rownames(dat_t)
Y <- ifelse(grepl("_Low$", sample_names), 0,
            ifelse(grepl("_High$", sample_names), 1, NA))
if (any(is.na(Y))) stop("Sample names需以_Low或_High结尾")
X <- as.data.frame(dat_t)
if (any(is.na(X))) stop("表达矩阵含NA")
y <- as.factor(Y)

# 2. Standardize gene expression.
X <- as.data.frame(scale(X))
X$Y <- y # Store the response in the last column.

# 3. Train the GBM classifier.
set.seed(123)
gbm_fit <- gbm(
  formula        = as.numeric(as.character(Y)) ~ .,
  data           = X[ , !(names(X) %in% "Y"), drop=FALSE ],
  distribution   = "bernoulli",
  n.trees        = 100,
  interaction.depth = 3,
  shrinkage      = 0.05,
  n.minobsinnode = 5,
  cv.folds       = 5,
  n.cores        = 1,
  verbose        = FALSE
)
best_iter <- gbm.perf(gbm_fit, method="cv", plot.it=FALSE)

# 4. Use all genes with positive relative influence at the CV-selected tree count.
gbm_importance <- summary(gbm_fit, n.trees = best_iter, plotit = FALSE)
if (any(!is.finite(gbm_importance$rel.inf)))
  stop("GBM returned non-finite relative influence values. Check the model fit.")
write.csv(gbm_importance, "GBM_FeatureImportance_All.csv", row.names = FALSE)

gbm_selected <- gbm_importance[gbm_importance$rel.inf > 0, , drop = FALSE]
if (!nrow(gbm_selected)) stop("No GBM genes have positive relative influence.")

# Match exact gene symbols first, then resolve names modified by the model formula.
gbm_genes <- gsub("`", "", as.character(gbm_selected$var), fixed = TRUE)
unmatched <- !gbm_genes %in% colnames(dat_t)
gbm_genes[unmatched] <- gsub(".", "-", gbm_genes[unmatched], fixed = TRUE)
if (anyDuplicated(gbm_genes) || !all(gbm_genes %in% colnames(dat_t)))
  stop("GBM gene names must match unique columns in unigene_exp.csv.")

# Keep a single gene list for all plots, exports and the five-method intersection.
gbm_table <- data.frame(Gene = gbm_genes, "Relative influence" = gbm_selected$rel.inf,
                        check.names = FALSE)
gbm_n <- nrow(gbm_table)
message("GBM genes with positive relative influence: ", gbm_n, " of ", nrow(gbm_importance),
        " at ", best_iter, " trees.")
write.csv(gbm_table["Gene"], "GBM_Selected_Genes.csv", row.names = FALSE)

# 5. Plot the relative influence of the selected genes.
gbm_selected$var <- factor(gbm_genes, levels = rev(gbm_genes))
pdf("GBM_FeatureImportance.pdf", width = 7, height = max(5, 0.24 * gbm_n + 1))
ggplot(gbm_selected, aes(x=var, y=rel.inf, fill=rel.inf)) +
  geom_bar(stat="identity") +
  coord_flip() +
  scale_fill_gradient(low="skyblue", high="orange") +
  labs(title = sprintf("GBM relative influence (n = %d genes)", gbm_n),
       x = "Gene", y = "Relative influence (%)") +
  theme_bw()
dev.off()

# 6. Extract expression in the same order as the GBM results.
gbm_expr <- dat_t[, gbm_table$Gene, drop = FALSE]

# 7. Compare expression between groups.
expr_sub <- as.data.frame(scale(gbm_expr))
expr_sub$Group <- y
expr_melt <- melt(expr_sub, id.vars="Group")
pdf("GBM_Gene_Boxplot.pdf", width = 8, height = max(5, 1.35 * ceiling(sqrt(gbm_n))))
ggplot(expr_melt, aes(x=Group, y=value, fill=Group)) +
  geom_boxplot() +
  facet_wrap(~variable, scales = "free_y") +
  theme_bw() +
  labs(title = sprintf("GBM gene expression by group (n = %d genes)", gbm_n),
       x = "Group", y = "Normalized Expression")
dev.off()

# 8. Calculate predicted probabilities and the training confusion matrix.
X_pred <- X[ , !(names(X) %in% "Y"), drop=FALSE ]
pred_prob <- predict(gbm_fit, X_pred, n.trees=best_iter, type="response")
pred_label <- ifelse(pred_prob > 0.5, 1, 0)
cm <- confusionMatrix(as.factor(pred_label), y)
write.csv(data.frame(Sample=rownames(X_pred),
                     TrueLabel=as.numeric(as.character(y)),
                     PredProb=pred_prob,
                     PredLabel=pred_label),
          "GBM_Sample_Prediction_Prob.csv", row.names=FALSE)
# Display the confusion matrix for inspection.
print(cm)

cat("GBM特征基因筛选与分析完成！主要表格与图片已输出。\n")

cm_table <- as.table(cm$table)
# Draw a fourfold plot of the caret confusion matrix.
pdf("GBM_ConfusionMatrix.pdf", width=5, height=5)
fourfoldplot(cm_table, color=c("skyblue", "orange"), main="GBM Confusion Matrix")
dev.off()
# PCA requires at least two selected genes for a two-dimensional plot.
if (gbm_n >= 2L) {
  pca <- prcomp(scale(gbm_expr), scale. = TRUE)
  pca_df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], Group = y)
  pdf("GBM_PCA.pdf", width = 6, height = 5)
  print(ggplot(pca_df, aes(x=PC1, y=PC2, color=Group)) +
    geom_point(size=3) + theme_bw() +
    labs(title = sprintf("PCA of GBM genes (n = %d)", gbm_n)))
  dev.off()
} else {
  message("Skipping two-dimensional PCA because only one GBM gene was selected.")
}
#
# Extract the cross-validation loss at each boosting iteration from gbm_fit$cv.error.
cv_loss <- gbm_fit$cv.error
iters <- 1:length(cv_loss)
best_iter <- which.min(cv_loss)
min_loss <- min(cv_loss)
pdf("GBM_Loss_Convergence_HighQ.pdf", width=7, height=5)
loss_df <- data.frame(Trees=iters, LogLoss=cv_loss)

ggplot(loss_df, aes(x=Trees, y=LogLoss)) +
  geom_line(color="#2b8cbe", size=1.1) +
  geom_point(aes(x=best_iter, y=min_loss), color="#e31a1c", size=3) +
  geom_vline(xintercept=best_iter, linetype="dashed", color="#e31a1c", size=1) +
  annotate("text", x=best_iter, y=min_loss, vjust=-1, hjust=0,
           label=paste0("Best: ", best_iter, " trees\nMin Loss=", signif(min_loss,3)),
           color="#e31a1c", size=4.5, fontface="bold") +
  theme_bw(base_size=13) +
  labs(
    title="GBM Model CV Loss Curve",
    x="Number of Trees (Boosting Iterations)",
    y="Cross-validated Log Loss"
  )
dev.off()

pdf("GBM_Loss_Convergence_HighQ.pdf", width=7, height=5)
ggplot(loss_df, aes(x=Trees, y=LogLoss)) +
  geom_line(color="#2b8cbe", size=1.1) +
  geom_point(aes(x=best_iter, y=min_loss), color="#e31a1c", size=3) +
  geom_vline(xintercept=best_iter, linetype="dashed", color="#e31a1c", size=1) +
  annotate("text", x=best_iter+6, y=min_loss, vjust=-0.25, hjust=0,
           label=paste0("Best: ", best_iter, " trees\nMin Loss=", signif(min_loss,3)),
           color="#e31a1c", size=4.5, fontface="bold") +
  labs(
    title="GBM Model CV Loss Curve",
    x="Number of Trees (Boosting Iterations)",
    y="Cross-validated Log Loss"
  ) +
  theme_bw(base_size=13) +
  scale_x_continuous(expand=expansion(mult=c(0,0.38)))  # Add 13% extra space on the right.
dev.off()
if (!requireNamespace("Rtsne", quietly=TRUE)) install.packages("Rtsne")
set.seed(123456)
tsne_res <- Rtsne(scale(gbm_expr))
tsne_df <- data.frame(TSNE1=tsne_res$Y[,1], TSNE2=tsne_res$Y[,2], Group=y)
pdf("GBM_TSNE.pdf", width=6, height=5)
ggplot(tsne_df, aes(x=TSNE1, y=TSNE2, color=Group)) +
  geom_point(size=3) + theme_bw() +
  labs(title = sprintf("t-SNE of GBM genes (n = %d)", gbm_n))
dev.off()

# Plot expression distributions for the same GBM gene list.
expr_plot <- as.data.frame(scale(gbm_expr))
expr_plot$Sample <- rownames(expr_plot)
expr_melt <- melt(expr_plot, id.vars="Sample", variable.name="Gene", value.name="Expr")

# Draw the plot.
expr_melt$Gene <- factor(expr_melt$Gene, levels = rev(gbm_table$Gene))

pdf("GBM_Gene_Signature_HViolin.pdf", width = 10, height = max(7, 0.35 * gbm_n + 1))
ggplot(expr_melt, aes(y=Gene, x=Expr, fill=Gene)) +
  geom_violin(scale="width", color=NA, alpha=0.9) +
  geom_jitter(size=0.6, alpha=0.5, height=0.09, color="black") +
  scale_fill_viridis(discrete=TRUE, option="D", direction=-1, guide="none") +
  labs(
    title = sprintf("GBM gene expression distributions (n = %d)", gbm_n),
    x="Per-sample Scaled Expression (GBM)",
    y="Gene"
  ) +
  theme_bw(base_size=16) +
  theme(
    axis.text.y = element_text(face="bold", size=13),
    axis.title.x = element_text(face="bold", size=15),
    axis.title.y = element_text(face="bold", size=15),
    plot.title = element_text(face="bold", size=20, hjust=0.5)
  )
dev.off()


########################################LASSO############
# Load the required packages.
library(plotly)
library(glmnet)
library(reshape2)
library(ggplot2)
library(ggrepel)
library(RColorBrewer)
library(cowplot)

###########################################
# 2. Initialize the progress bar and step counter.
###########################################
total_steps <- 15                           # Total number of steps
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)  # Initialize the text progress bar.
current_step <- 0                           # Initialize the step counter.

###########################################
# 3. Set a random seed for reproducibility.
###########################################
current_step <- current_step + 1            # Step 1. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
set.seed(123456)                               # Set the random seed.

###########################################
# 4. Read the data.
###########################################
data_transposed<- read.csv("unigene_exp.csv", header=TRUE, check.names=FALSE, row.names=1)


###########################################
# 5. Fit the LASSO logistic regression model.
###########################################
current_step <- current_step + 1            # Step 3. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
x_matrix <- as.matrix(data_transposed)        # Convert the transposed expression data to a matrix.
sample_groups <- sub(
  "^.*_",
  "",
  rownames(data_transposed)
)

stopifnot(
  all(sample_groups %in% c("Low", "High"))
)

sample_groups <- as.integer(
  sample_groups == "High"
)
lasso_model <- glmnet(x_matrix, sample_groups, family = "binomial", alpha = 1)  # Fit the LASSO model.

###########################################
# 6. Select lambda by cross-validation.
###########################################
current_step <- current_step + 1            # Step 4. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
cv_model <- cv.glmnet(x_matrix, sample_groups, family = "binomial", alpha = 1, 
                      type.measure = "deviance", nfolds = 10)  # Cross-validation

###########################################
# 7. Extract genes with nonzero coefficients and export them to CSV.
###########################################
current_step <- current_step + 1            # Step 5. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
coef_matrix <- coef(lasso_model, s = cv_model$lambda.min)  # Extract coefficients at lambda.min.
nonzero_idx <- which(coef_matrix != 0)        # Find the indices of nonzero coefficients.
gene_names <- rownames(coef_matrix)[nonzero_idx]  # Extract the corresponding gene names.
if (length(gene_names) > 1) {                 # Check for nonzero coefficients beyond the intercept.
  gene_names <- gene_names[-1]               # Remove the intercept.
  genes_df <- data.frame(gene = gene_names)  # Create a data frame of gene names.
  write.csv(genes_df, file = "LASSO_Genes.csv", quote = FALSE, row.names = FALSE)  # Save to CSV.
} else {
  warning("未找到非零系数的特征基因！")       # Warn if no genes were selected.
}

###########################################
# 8. Prepare the cross-validation results for plotting.
###########################################
current_step <- current_step + 1            # Step 6. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
cv_data <- data.frame(lambda = cv_model$lambda, 
                      cvm = cv_model$cvm, 
                      cvup = cv_model$cvup, 
                      cvlo = cv_model$cvlo)  # Create the cross-validation data frame.
cv_data$log_lambda <- log(cv_data$lambda)     # Compute the logarithm of lambda.

###########################################
# 9. Plot the cross-validation curve.
###########################################
current_step <- current_step + 1            # Step 7. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
cv_plot <- ggplot(cv_data, aes(x = log_lambda, y = cvm)) +  # Initialize the cross-validation plot.
  geom_errorbar(aes(ymin = cvlo, ymax = cvup), width = 0.05, color = "#7F7F7F") +  # Add error bars.
  geom_point(size = 3, color = "#0072B2") +  # Add data points.
  geom_vline(xintercept = log(cv_model$lambda.min), linetype = "dashed", color = "#D55E00", size = 1) +  # Mark lambda.min.
  geom_vline(xintercept = log(cv_model$lambda.1se), linetype = "dashed", color = "#D55E00", size = 1) +  # Mark lambda.1se.
  labs(x = "Log(lambda)", y = "Mean Cross-Validated Deviance", 
       title = "CV Curve for LASSO Model") +  # Add axis labels and a title.
  theme_bw(base_size = 16) +                 # Use a black-and-white theme.
  theme(panel.border = element_rect(color = "black", fill = NA, size = 1),
        panel.grid.major = element_line(color = "grey85", linetype = "dotted"),
        panel.grid.minor = element_line(color = "grey90", linetype = "dotted"),
        plot.title = element_text(face = "bold", hjust = 0.5, color = "#333333"))

###########################################
# 10. Plot the LASSO coefficient paths.
###########################################
current_step <- current_step + 1            # Step 8. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
# Reshape the LASSO coefficient matrix to long format for ggplot2.
lasso_long <- melt(data.frame(log_lambda = log(lasso_model$lambda), 
                              t(as.matrix(lasso_model$beta))), id.vars = "log_lambda")
# For each variable, select the point with the largest absolute coefficient.
representative_points <- lapply(unique(lasso_long$variable), function(v) {
  sub_data <- subset(lasso_long, variable == v)  # Extract data for the current variable.
  idx <- which.max(abs(sub_data$value))          # Find the index of the largest absolute coefficient.
  data.frame(log_lambda = sub_data$log_lambda[idx], variable = v, value = sub_data$value[idx])
})
representative_df <- do.call(rbind, representative_points)  # Combine the representative points.
n_vars <- length(unique(lasso_long$variable))  # Count the variables.
color_palette <- colorRampPalette(brewer.pal(11, "Spectral"))(n_vars)  # Generate the color palette.
# Plot the LASSO coefficient paths.
lasso_plot <- ggplot(lasso_long, aes(x = log_lambda, y = value, group = variable, color = variable)) +
  geom_line(size = 1.2, alpha = 0.9) +         # Draw the coefficient paths.
  geom_point(data = representative_df, aes(x = log_lambda, y = value), size = 3) +  # Add the representative points.
  geom_text_repel(data = representative_df, aes(x = log_lambda, y = value, label = variable),
                  size = 4, fontface = "bold", box.padding = 0.35, point.padding = 0.5,
                  segment.color = "#555555", segment.size = 0.8) +  # Add non-overlapping labels.
  geom_vline(xintercept = log(cv_model$lambda.min), linetype = "dashed", size = 1, color = "#D55E00") +  # Mark lambda.min.
  geom_vline(xintercept = log(cv_model$lambda.1se), linetype = "dashed", size = 1, color = "#D55E00") +  # Mark lambda.1se.
  labs(x = "Log(lambda)", y = "Coefficient Value", title = "LASSO Coefficient Path") +  # Add axis labels and a title.
  scale_color_manual(values = color_palette) +  # Apply custom colors.
  theme_bw(base_size = 16) +                    # Use a black-and-white theme.
  theme(panel.border = element_rect(color = "black", fill = NA, size = 1),
        panel.grid.major = element_line(color = "grey85", linetype = "dotted"),
        panel.grid.minor = element_line(color = "grey90", linetype = "dotted"),
        legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5, color = "#333333"))

###########################################
# 11. Combine the cross-validation curve and coefficient paths in one PDF.
###########################################
current_step <- current_step + 1            # Step 9. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
combined_fig <- plot_grid(cv_plot, lasso_plot, 
                          labels = c("A", "B"), label_size = 18, ncol = 2)  # Combine and label the two plots.
pdf("combined_plots_enhanced.pdf", width = 12, height = 6)  # Open the PDF device.
print(combined_fig)                          # Write the combined plot to PDF.
dev.off()                                    # Close the PDF device.

###########################################
# 12. Convert the static plots to interactive plots and display them.
###########################################
current_step <- current_step + 1            # Step 10. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
if (interactive()) {
  cv_plot_interactive <- ggplotly(cv_plot)
  lasso_plot_interactive <- ggplotly(lasso_plot)
  interactive_combined <- subplot(cv_plot_interactive, lasso_plot_interactive,
                                  nrows = 1, titleX = TRUE, titleY = TRUE)
  print(interactive_combined)
}

###########################################
# 13. Export the cross-validation curve as a separate PDF.
###########################################
current_step <- current_step + 1            # Step 11. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
pdf("cvfit_enhanced.pdf", width = 6, height = 5.5)  # Open the PDF device.
plot(cv_model, las = 1, col = "#0072B2", lwd = 2)   # Plot the cross-validation model.
dev.off()                                    # Close the PDF device.

###########################################
# 14. Export the LASSO coefficient paths as a separate PDF.
###########################################
current_step <- current_step + 1            # Step 12. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
pdf("LASSO_path.pdf", width = 7, height = 6)  # Open the PDF device.
print(lasso_plot)                            # Draw the LASSO coefficient paths.
dev.off()                                    # Close the PDF device.

###########################################
# 15. Export cross-validation results, coefficient details and the full coefficient matrix as CSV files.
###########################################
current_step <- current_step + 1            # Step 13. Increment the step counter.
setTxtProgressBar(pb, current_step)          # Update the progress bar.
# Export cross-validation results to CSV.
write.csv(cv_data, file = "cv_results_table_enhanced.csv", quote = FALSE, row.names = FALSE)

# Extract coefficient details without the intercept.
coef_best <- coef(lasso_model, s = cv_model$lambda.min)  # Extract coefficients at lambda.min.
coef_details <- as.data.frame(as.matrix(coef_best))       # Convert to a data frame.
coef_details <- coef_details[-1, , drop = FALSE]           # Remove the intercept.
coef_details$gene <- rownames(coef_details)               # Add gene names.
coef_details <- coef_details[, c("gene", colnames(coef_details)[1])]  # Reorder the columns.
colnames(coef_details)[2] <- "coefficient"                # Rename the columns.
write.csv(coef_details, file = "nonzero_coefficients_table_enhanced.csv", quote = FALSE, row.names = FALSE)

# Export the full coefficient matrix without the intercept to CSV.
all_coef_matrix <- as.matrix(lasso_model$beta)            # Extract the full coefficient matrix.
all_coef_df <- as.data.frame(all_coef_matrix)             # Convert to a data frame.
all_coef_df$gene <- rownames(all_coef_df)                  # Add the gene column.
all_coef_df <- all_coef_df[, c("gene", setdiff(names(all_coef_df), "gene"))]  # Reorder the columns.
write.csv(all_coef_df, file = "all_coefficients_table_enhanced.csv", quote = FALSE, row.names = FALSE)

###########################################
# 16. Close the progress bar and report completion.
###########################################
close(pb)                                  # Close the progress bar.
cat("\n所有步骤已完成！\n")                # Print a completion message to the console.




#############################################
# Analyze gene expression data using a random forest (RF).

# User-defined gene importance threshold
importance_threshold <- 1   # Export genes with scores above this threshold.
library(randomForest)
library(ggplot2)
library(viridis)

# Set a random seed for reproducibility.
set.seed(123456)  # Adjust the seed here.

#----------------------------
# Step 3. Preprocess the data.
#----------------------------
# Transpose the data so that rows represent samples and columns represent genes.
exprData <-  read.csv("unigene_exp.csv", header=TRUE, check.names=FALSE, row.names=1)


# Check whether the transposed data are empty.
if (nrow(exprData) == 0) {
  stop("转置后的数据为空，请检查输入数据！")
}

# Extract group labels from sample names such as "sample01_Control" or "sample02_Treat".
sampleLabels <- row.names(exprData)
# Use a regular expression to extract the group label after the underscore.
groupInfo <- gsub(".*_(.*)$", "\\1", sampleLabels)
# Replace missing or empty labels with a default value.
groupInfo[groupInfo == ""] <- "Unknown"
# Include this line after preprocessing in Step 3.
rf_gene_names <- setNames(colnames(exprData), make.names(colnames(exprData), unique = TRUE))
colnames(exprData) <- names(rf_gene_names)

#----------------------------
# Step 4. Fit the initial random forest.
#----------------------------
# Use all genes as predictors and groupInfo as the response.
# Fit a forest of 500 trees.
rfModel <- randomForest(as.factor(groupInfo) ~ ., data = as.data.frame(exprData), ntree = 500)

# Check the model output.
if (is.null(rfModel)) {
  stop("随机森林模型构建失败，请检查数据格式！")
}

#----------------------------
# Step 5. Save the random forest error rate plot.
#----------------------------
# Plot the model error rates and save the figure as a PDF.
pdf(file = "RF_error_plot.pdf", width = 6, height = 6)  # Open the PDF device.
plot(rfModel, main = "Random Forest Error Rate", lwd = 2, 
     col = c("black", "red", "blue"), type = "l", lty = c(1,2,3))  # Plot the error rate curves.
# Add a legend.
legend("topright", legend = c("Overall OOB Error", "Class 1 OOB Error", "Class 2 OOB Error"),
       col = c("black", "red", "blue"), lwd = 2, lty = c(1,2,3), cex = 0.8, box.lwd = 0.5)
dev.off()  # Close the PDF device to save the figure.

#----------------------------
# Step 6. Select the optimal number of trees.
#----------------------------
# Find the number of trees that minimizes the error rate.
bestTreeCount <- which.min(rfModel$err.rate[, 1])
# Report and adjust the selected tree count if it falls below the minimum.
if (bestTreeCount < 50) {
  bestTreeCount <- 50  # Use at least 50 trees.
}

# Print the selected number of trees to the console.
print(paste("最佳决策树数量为:", bestTreeCount))

#----------------------------
# Step 7. Refit the random forest.
#----------------------------
# Refit the random forest with the selected number of trees.
rfOptimized <- randomForest(as.factor(groupInfo) ~ ., data = as.data.frame(exprData), ntree = bestTreeCount)

# Check whether the model was refitted successfully.
if (is.null(rfOptimized)) {
  stop("重新训练的随机森林模型构建失败！")
}

##----------------------------
# Step 8. Extract gene importance scores and select genes.
#----------------------------
# Extract the importance score for each predictor.
rawImportance <- importance(rfOptimized)

# Rank genes by decreasing mean decrease in Gini impurity.
if (!is.null(dim(rawImportance))) {
  # For a matrix, extract the "MeanDecreaseGini" column.
  giniValues <- rawImportance[,"MeanDecreaseGini"]
} else {
  # Use a vector directly.
  giniValues <- rawImportance
}
# Rank genes by importance.
sortedGini <- sort(giniValues, decreasing = TRUE)

# Select the 20 most important genes.
topGenes <- names(sortedGini)[1:min(20, length(sortedGini))]
write.csv(topGenes, "RF_Top20_Genes.csv", row.names=F)

# If fewer than 10 genes are available, select genes with scores above the threshold.
if (length(sortedGini) < 20) {
  topGenes <- names(sortedGini[sortedGini > importance_threshold])
  message(sprintf("基因数量不足10个，改为按评分>%g筛选，共 %d 个基因", importance_threshold, length(topGenes)))
  if (length(topGenes) == 0) {
    message("警告：没有评分大于阈值的基因，保留评分最高的基因")
    topGenes <- names(sortedGini)
  }
}

# Select and export genes using the user-defined threshold.
filteredGenes <- names(sortedGini[sortedGini > importance_threshold])
message(sprintf("评分大于 %g 的基因共 %d 个", importance_threshold, length(filteredGenes)))

if (length(filteredGenes) == 0) {
  message("警告：没有评分大于阈值的基因，将保留评分最高的基因")
  filteredGenes <- names(sortedGini)[1]
}

# Save the selected genes to a text file.
write.table(filteredGenes, file = "Top_RF_Genes.txt", sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
message(sprintf("已输出 %d 个基因到 Top_RF_Genes.txt（阈值: %g）", length(filteredGenes), importance_threshold))

#----------------------------
# Step 9. Plot gene importance using a bubble chart with ggplot2 and viridis.
#----------------------------
# Prepare the plotting data frame using only genes with scores above the threshold.
impDF <- data.frame(
  Gene = filteredGenes,
  Importance = as.numeric(sortedGini[filteredGenes]),
  stringsAsFactors = FALSE
)

# Convert gene names to a factor and reverse the order of the importance rankings.
impDF$Gene <- factor(impDF$Gene, levels = rev(impDF$Gene))

# Draw the bubble chart using ggplot2 and viridis.
p1 <- ggplot(impDF, aes(x = Importance, y = Gene)) +
  geom_segment(aes(x = 0, xend = Importance, y = Gene, yend = Gene), color = "grey80", linewidth = 1.2) +
  geom_point(aes(color = Importance, size = Importance), shape = 21, fill = "white", stroke = 1.2) +
  scale_color_viridis(option = "plasma", direction = -1) +
  scale_size_continuous(range = c(3,7)) +
  labs(x = "Importance", y = "", title = paste0("Gene Importance (Score > ", importance_threshold, ")")) +
  theme_classic() +
  theme(axis.text = element_text(size = 12, color = "black"),
        axis.title = element_text(size = 14),
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        legend.position = "right",
        legend.title = element_text(size = 12),
        legend.text = element_text(size = 10))

# Save the bubble chart as a PDF.
pdf(file = "Gene_Importance_Bubble.pdf",
    width = 8,
    height = max(5, nrow(impDF) * 0.45 + 2))
print(p1)
dev.off()
# Create a data frame of importance scores for all genes.
geneScores <- data.frame(Gene = names(sortedGini), Importance = as.numeric(sortedGini),
                         stringsAsFactors = FALSE)

# Write all gene scores to a text file such as a CSV or tab-delimited file.
write.table(geneScores, file = "All_Gene_Scores.txt", sep = "\t", quote = FALSE, row.names = FALSE)



# ---------------------- Modified SVM-RFE algorithm ----------------------
# This revision adds extra checks, a progress bar, step messages and detailed comments to improve readability and help avoid copyright infringement.

# Check for required packages and install any that are missing.
if (!require("e1071")) {                             # Check whether e1071 is installed.
  install.packages("e1071")                           # Install e1071 if needed.
  library(e1071)                                     # Load e1071.
} else {
  library(e1071)                                     # Load e1071 directly if it is already installed.
}

# Set a random seed for reproducibility.
set.seed(123456)                                     # Fix the random seed.

# Define the input file path.
inputFile <- "unigene_exp.csv"                           # Specify the input data file.

# ---------------------- Define helper functions ----------------------

# Define a function to extract SVM weights for calculating feature importance.
getWeights <- function(test.fold, X) {
  # Select training data based on whether a test fold was specified.
  train.data <- X
  if (!is.null(test.fold)) {                         # If a test fold was specified, exclude it from training.
    train.data <- X[-test.fold, ]                    # Use all observations outside the test fold for training.
  }
  # Train a linear SVM with cost set to 10 and internal scaling disabled.
  svmModel <- svm(train.data[, -1], train.data[, 1],
                  cost = 10, cachesize = 500,
                  scale = FALSE, type = "C-classification",
                  kernel = "linear")                # Train the linear SVM classifier.
  # Multiply the model coefficients by the support vectors to obtain the weight vector.
  return(t(svmModel$coefs) %*% svmModel$SV)          # Return the SVM weight vector.
}

# Define the SVM-RFE function for feature selection.
svmRFE <- function(X, k = 1, halve.above = 5000) {
  totalFeatures <- ncol(X) - 1                       # Count the features, excluding the group column.
  cat("总特征数量：", totalFeatures, "\n")           # Print the total number of features.
  cat("开始数据标准化...\n")                         # Print a step message.
  
  # Standardize the features and leave the group labels unchanged.
  X[, -1] <- scale(X[, -1])                          # Standardize the feature data.
  cat("数据标准化完成！\n")                           # Report that standardization is complete.
  
  # Initialize the progress bar for recursive feature elimination.
  pb <- txtProgressBar(min = 1, max = totalFeatures, style = 3)  # Initialize the progress bar.
  
  survivingIndices <- 1:totalFeatures                # Initialize the indices of the remaining features.
  rankingPosition  <- totalFeatures                  # Initialize the ranking position.
  rankedFeatures <- vector(length = totalFeatures)   # Initialize storage for the final feature rankings.
  
  # Recursively remove features until all features have been ranked.
  while (length(survivingIndices) > 0) {
    # Check whether to run SVM-RFE across multiple folds.
    if (k > 1) {                                     # Use multiple folds when k exceeds 1.
      # Create approximately equal-sized folds for random assignment.
      folds <- rep(1:k, length.out = nrow(X))
      folds <- sample(folds)                         # Shuffle the fold assignments.
      foldsList <- lapply(1:k, function(x) which(folds == x))  # Group sample indices by fold.
      
      # Train the model for each fold and extract its weight vector.
      weightList <- lapply(foldsList, getWeights, X[, c(1, 1 + survivingIndices)])
      weightMatrix <- do.call(rbind, weightList)      # Combine weight vectors across folds.
      
      # Normalize each weight vector.
      weightMatrix <- t(apply(weightMatrix, 1, function(w) w / sqrt(sum(w^2) + 1e-6)))
      
      # Score each feature using the mean and standard deviation of its squared weights.
      v <- weightMatrix^2                           # Square the weights.
      vBar <- apply(v, 2, mean)                       # Calculate the means.
      vSD <- apply(v, 2, sd) + 1e-6                   # Calculate the standard deviations and guard against division by zero.
      scores <- vBar / vSD                            # Calculate each feature score.
    } else {                                         # Run SVM-RFE with a single model.
      weights <- getWeights(NULL, X[, c(1, 1 + survivingIndices)])  # Calculate the weight vector.
      scores <- weights^2                           # Use squared weights as scores.
    }
    
    # Sort the remaining features by increasing score.
    ranking <- sort(scores, index.return = TRUE)$ix   # Get the sorting indices.
    if (length(survivingIndices) == 1) {             # Handle the case of one remaining feature.
      ranking <- 1                                 # Set the index to 1.
    }
    
    # Check whether the remaining feature count warrants removing multiple features at once.
    if (length(survivingIndices) > halve.above) {   # If the remaining feature count exceeds the threshold, remove features in batches.
      numFeatures <- length(survivingIndices)        # Current number of remaining features
      numToCut <- round(numFeatures / 2)             # Remove half of the features at once.
      cat("当前特征数:", numFeatures, "，剔除", numToCut, "个特征...\n")  # Report the number of features being removed.
      # Reset the range of the progress bar.
      pb <- txtProgressBar(min = 1, max = numFeatures - numToCut, style = 3)
    } else {
      numToCut <- 1                                # Otherwise, remove one feature at a time.
    }
    
    # Record the eliminated features in the ranking.
    rankedFeatures[rankingPosition:(rankingPosition - numToCut + 1)] <- 
      survivingIndices[ranking[1:numToCut]]
    rankingPosition <- rankingPosition - numToCut   # Update the ranking position.
    survivingIndices <- survivingIndices[-ranking[1:numToCut]]  # Drop the eliminated features.
    
    # Update and display the progress bar.
    setTxtProgressBar(pb, length(survivingIndices))  # Refresh the progress bar.
    flush.console()                                # Flush the console.
  }
  
  # Close the progress bar.
  close(pb)                                          # Close the progress bar.
  
  # Return the feature rankings.
  return(rankedFeatures)                             # Return the final vector of feature rankings.
}

# Wrap SVM-RFE for feature selection within each cross-validation fold.
svmRFE_wrap <- function(test.fold, X, ...) {
  # Split the data into training and test sets.
  trainingData <- X[-test.fold, ]                   # Training data
  testingData  <- X[test.fold, ]                    # Test data
  
  # Call svmRFE to rank features on the training set.
  featuresRanked <- svmRFE(trainingData, ...)
  
  # Return the feature rankings and row indices for the training and test sets in a list.
  return(list(feature_ids = featuresRanked,
              train_ids = row.names(trainingData),
              test_ids = row.names(testingData)))
}

# Define a function to write the feature rankings.
WriteFeatures <- function(results, input, save = TRUE, file = 'features_ranked.txt') {
  # Calculate the mean rank of each feature across folds.
  featureID <- sort(apply(sapply(results, function(x) {
    # Check for empty input.
    if(is.null(x$feature)) return(rep(NA, ncol(input) - 1))
    sort(x$feature, index.return = TRUE)$ix
  }), 1, mean, na.rm = TRUE), index.return = TRUE)$ix
  avgRank <- sort(apply(sapply(results, function(x) {
    if(is.null(x$feature)) return(rep(NA, ncol(input) - 1))
    sort(x$feature, index.return = TRUE)$ix
  }), 1, mean, na.rm = TRUE), index.return = TRUE)$x
  
  # Get feature names, excluding the first column of group labels.
  featureNames <- colnames(input[, -1])[featureID]
  # Create a data frame to store the rankings.
  featuresRanked <- data.frame(FeatureName = featureNames,
                               FeatureID = featureID,
                               AvgRank = avgRank)
  # Use the save argument to determine whether to write the results to a file.
  if (save) {
    write.table(featuresRanked, file = file, quote = FALSE, row.names = FALSE)
  } else {
    return(featuresRanked)
  }
}

# Define a function to estimate the generalization error for a given number of features.
FeatSweep_wrap <- function(i, results, input) {
  # Tune the SVM and evaluate its performance in each cross-validation fold.
  svmList <- lapply(results, function(x) {
    # Use tune to search for optimal values of gamma and cost.
    tuned <- tune(svm,
                  train.x = input[x$train_ids, 1 + x$feature_ids[1:i]],
                  train.y = input[x$train_ids, 1],
                  ranges = list(gamma = 2^(-12:0), cost = 2^(-6:6)),
                  tunecontrol = tune.control(sampling = "fix"))
    # Validate the model using the selected hyperparameters.
    model_perf <- tune(svm,
                       train.x = input[x$train_ids, 1 + x$feature_ids[1:i]],
                       train.y = input[x$train_ids, 1],
                       validation.x = input[x$test_ids, 1 + x$feature_ids[1:i]],
                       validation.y = input[x$test_ids, 1],
                       ranges = tuned$best.parameters,
                       tunecontrol = tune.control(sampling = "fix"))$perf
    return(model_perf)
  })
  # Calculate the mean error rate across folds.
  errorMean <- mean(sapply(svmList, function(perf) perf$error))
  return(list(svm_list = svmList, error = errorMean))
}

# Wrap the error estimation function to track progress and estimate the remaining time.
FeatSweep_wrap_progress <- function(i, results, input) {
  startTime <- Sys.time()                           # Record the start time.
  # Estimate the generalization error.
  result <- FeatSweep_wrap(i, results, input)
  elapsedTime <- as.numeric(Sys.time() - startTime, units = "secs")  # Calculate the elapsed time.
  
  # Estimate the remaining time assuming a total of 30 features.
  remainingTime <- if (i > 0) elapsedTime * (30 - i) / i else NA
  # Report the current progress.
  cat(sprintf("已完成特征数：%d/30, 耗时：%.2f秒, 预计剩余时间：%.2f秒\n",
              i, elapsedTime, remainingTime))
  return(result)
}

# Define a function to plot the generalization error curve.
PlotErrors <- function(errors, errors2 = NULL, no.info = 0.5,
                       ylim = range(c(errors, errors2), na.rm = TRUE),
                       xlab = 'Number of Features', ylab = '10 x CV Error') {
  oldPar <- par(mar = c(5, 5, 4, 5), xpd = TRUE)    # Save the original graphics settings.
  
  # Define a helper function to add a curve and markers.
  AddLine <- function(x, col = '#4B4453') {
    lines(which(!is.na(x)), na.omit(x), col = col, lwd = 3)  # Draw the curve.
    x_min <- which.min(x)                           # Find the index of the minimum.
    y_min <- min(x, na.rm = TRUE)                   # Get the minimum error rate.
    points(x_min, y_min, col = '#C34A36', pch = 19, cex = 1.5)  # Mark the minimum.
    text(x_min, y_min, labels = paste0("n=", x_min, "\n(", format(y_min, digits = 3), ")"),
         pos = 2, col = 'darkred', cex = 1.2, font = 2)  # Add a text annotation.
  }
  
  # Initialize an empty plot.
  plot(errors, type = 'n', ylim = ylim, xlab = xlab, ylab = ylab,
       main = "Generalization Error vs Number of Features",
       col.main = "darkblue", col.lab = "darkblue", cex.lab = 1.2, cex.axis = 1.1)
  grid(col = "lightgray", lty = "dotted")          # Add grid lines.
  AddLine(errors)                                  # Plot the error rate curves.
  if (!is.null(errors2)) {                         # Check whether a second set of error rates is available.
    AddLine(errors2, col = 'forestgreen')           # Draw the second curve.
  }
  abline(h = no.info, lty = 2, col = 'darkgray')     # Add the no-information reference line.
  on.exit(par(oldPar))                              # Restore the original graphics settings.
}

# Define a function to plot accuracy, calculated as 1 minus the error rate.
PlotAccuracy <- function(accuracy, accuracy2 = NULL, no.info = 0.5,
                         ylim = range(c(accuracy, accuracy2), na.rm = TRUE),
                         xlab = 'Number of Features', ylab = '0 x CV Accuracy') {
  oldPar <- par(mar = c(5, 5, 4, 5), xpd = TRUE)    # Save the original graphics settings.
  
  # Define a helper function to add a curve and markers.
  AddLine <- function(x, col = '#4B4453') {
    lines(which(!is.na(x)), na.omit(x), col = col, lwd = 3)  # Draw the curve.
    x_max <- which.max(x)                           # Find the index of the maximum.
    y_max <- max(x, na.rm = TRUE)                   # Get the highest accuracy.
    points(x_max, y_max, col = 'gold', pch = 19, cex = 1.5)  # Mark the maximum.
    text(x_max, y_max, labels = paste0("n=", x_max, "\n(", format(y_max, digits = 3), ")"),
         pos = 4, offset = 1, col = 'darkred', cex = 1.2, font = 2)  # Add a text annotation.
  }
  
  # Initialize an empty plot.
  plot(accuracy, type = 'n', ylim = ylim, xlab = xlab, ylab = ylab,
       main = "CV Accuracy vs Number of Features",
       col.main = "darkblue", col.lab = "darkblue", cex.lab = 1.2, cex.axis = 1.1)
  grid(col = "lightgray", lty = "dotted")          # Add grid lines.
  AddLine(accuracy)                                # Plot the accuracy curve.
  if (!is.null(accuracy2)) {                       # Check whether a second data set is available.
    AddLine(accuracy2, col = 'forestgreen')         # Draw the second curve.
  }
  abline(h = no.info, lty = 2, col = 'darkgray')     # Add the no-information reference line.
  on.exit(par(oldPar))                              # Restore the original graphics settings.
}

# ---------------------- Read and preprocess the data ----------------------

# Read the input file and check the delimiter and file format.
data <- read.table(inputFile, header = TRUE, sep = ",", check.names = FALSE, row.names = 1)  # Read the CSV file.

# Stop with an error if the data are empty.
if (nrow(data) == 0) {
  stop("数据为空，请检查输入文件内容！")
}

# Transpose the data and convert the result to a data frame.
data <- as.data.frame(data)                      # Transpose the data so that rows represent samples and columns represent features.

# Extract group labels from row names in the format "sample_group".
group <- gsub("(.*)\\_(.*)", "\\2", row.names(data))  # Extract the group labels.

# Add the group labels to the data and convert them to a factor.
data <- cbind(group, data)                          # Combine the group labels with the feature data.
data$group <- factor(data$group, levels = c("Low", "High"))  # Set the factor levels.

# ---------------------- Run SVM-RFE and collect the results ----------------------

# Run SVM-RFE with 10 folds and a threshold of 50 features for batch elimination.
svmRFE(data, k = 10, halve.above = 50)              # Call the SVM-RFE function.

# Set up 10-fold cross-validation.
nfold <- 10                                         # Set the number of folds to 10.
numSamples <- nrow(data)                            # Total number of samples

# Randomly assign samples to cross-validation folds and group their indices by fold.
folds <- rep(1:nfold, length.out = numSamples)      # Create a vector of fold assignments.
folds <- sample(folds)                              # Shuffle the fold assignments.
foldsList <- lapply(1:nfold, function(x) which(folds == x))  # Store the indices by fold.

# Run SVM-RFE in each cross-validation fold and store the results in a list.
results <- lapply(foldsList, svmRFE_wrap, data, k = 10, halve.above = 50)  # Rank the features in each fold.

# Store the rankings of important features in a variable.
topFeatures <- WriteFeatures(results, data, save = FALSE)  # Retrieve the feature rankings.
write.table(topFeatures, file = "feature_svm.txt", sep = "\t", quote = FALSE, row.names = FALSE)  # Write the results to a file.

# ==================== Supplementary table for the five feature-selection methods ====================
write_ml_results_table <- function(file, lasso, gbm, dt, rf, svm) {
  if (!requireNamespace("openxlsx", quietly = TRUE)) {
    stop("The openxlsx package is required to export the machine-learning results.")
  }

  blocks <- list(
    LASSO = lasso,
    GBM = gbm,
    DT = dt,
    RF = rf,
    `SVM-RFE` = svm
  )
  starts <- c(1L, 4L, 7L, 10L, 13L)
  book <- openxlsx::createWorkbook()
  sheet <- "ML Results"
  openxlsx::addWorksheet(book, sheet, gridLines = FALSE)

  group_style <- openxlsx::createStyle(
    fontName = "Arial", fontSize = 10, textDecoration = "bold",
    fgFill = "#E5ECF2", halign = "center", valign = "center"
  )
  header_style <- openxlsx::createStyle(
    fontName = "Arial", fontSize = 10, textDecoration = "bold",
    fgFill = "#F3F3F3", halign = "center", valign = "center", border = "bottom"
  )
  body_style <- openxlsx::createStyle(fontName = "Arial", fontSize = 10, valign = "center")
  number_style <- openxlsx::createStyle(numFmt = "0.000000", halign = "right")

  for (index in seq_along(blocks)) {
    block <- blocks[[index]]
    columns <- seq.int(starts[index], length.out = ncol(block))
    openxlsx::writeData(book, sheet, names(blocks)[index], startCol = columns[1], colNames = FALSE)
    if (length(columns) > 1L) {
      openxlsx::mergeCells(book, sheet, cols = columns, rows = 1L)
    }
    openxlsx::addStyle(book, sheet, group_style, rows = 1L, cols = columns, gridExpand = TRUE)
    openxlsx::writeData(book, sheet, block, startRow = 2L, startCol = columns[1],
                        headerStyle = header_style)
    if (nrow(block) > 0L) {
      data_rows <- seq_len(nrow(block)) + 2L
      openxlsx::addStyle(book, sheet, body_style, rows = data_rows, cols = columns, gridExpand = TRUE)
      if (length(columns) > 1L) {
        openxlsx::addStyle(book, sheet, number_style, rows = data_rows,
                           cols = columns[2], gridExpand = TRUE, stack = TRUE)
      }
    }
  }

  openxlsx::setColWidths(book, sheet, cols = starts, widths = 14)
  openxlsx::setColWidths(book, sheet, cols = c(2L, 5L, 8L, 11L), widths = c(15, 21, 16, 23))
  openxlsx::setColWidths(book, sheet, cols = c(3L, 6L, 9L, 12L), widths = 2.5)
  openxlsx::setRowHeights(book, sheet, rows = 1:2, heights = 18)
  openxlsx::setRowHeights(book, sheet, rows = seq_len(max(vapply(blocks, nrow, integer(1)))) + 2L, heights = 14)
  openxlsx::freezePane(book, sheet, firstActiveRow = 3)
  openxlsx::pageSetup(book, sheet, orientation = "landscape", fitToWidth = 1, fitToHeight = 0)

  # This openxlsx release adds drawing relationships even to a plain worksheet.
  if (utils::packageVersion("openxlsx") <= "4.2.5.2") {
    book$worksheets_rels[[1L]] <- grep('/(vmlDrawing|drawing)"', book$worksheets_rels[[1L]],
                                         invert = TRUE, value = TRUE)
    book$Content_Types <- grep("/xl/drawings/", book$Content_Types, invert = TRUE, value = TRUE)
    last_row <- max(vapply(blocks, nrow, integer(1))) + 2L
    book$worksheets[[1L]]$dimension <- sprintf('<dimension ref="A1:M%d"/>', last_row)
  }
  openxlsx::saveWorkbook(book, file, overwrite = TRUE)
}

# Keep every nonzero LASSO coefficient at lambda.min in the original feature order.
lasso_table <- coef_details[coef_details$coefficient != 0, c("gene", "coefficient"), drop = FALSE]
names(lasso_table) <- c("Gene", "Coefficient")
# gbm_table already contains all genes with positive relative influence.
dt_table <- head(imp_tab[, c("Gene", "Importance"), drop = FALSE], 20L)
rf_table <- head(data.frame(Gene = unname(rf_gene_names[names(sortedGini)]),
                            `Mean decrease in Gini` = unname(sortedGini), check.names = FALSE), 20L)
# The supplementary table uses the full CV ranking; SVM-RFE.gene.txt keeps the optimal subset.
svm_table <- head(data.frame(Gene = topFeatures$FeatureName[order(topFeatures$AvgRank)]), 20L)

source_files <- lapply(sys.frames(), function(frame) frame$ofile)
source_files <- Filter(function(path) is.character(path) && length(path) == 1L, source_files)
command_files <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
script_files <- if (length(source_files)) unlist(source_files) else command_files
project_dir <- if (length(script_files)) {
  dirname(normalizePath(tail(script_files, 1L), mustWork = TRUE))
} else {
  getwd()
}

# Compute the intersection from this run before plotting or exporting any workbook.
# LASSO uses nonzero coefficients at lambda.min. GBM uses positive relative influence.
# DT, RF and SVM-RFE each contribute their top 20 ranked genes.
methods <- c("LASSO", "GBM", "DT", "RF", "SVM-RFE")
gene_sets <- setNames(lapply(list(lasso_table, gbm_table, dt_table, rf_table, svm_table),
  function(result) {
    genes <- trimws(as.character(result[["Gene"]]))
    genes <- sub("^\x60(.*)\x60$", "\\1", genes)
    if (anyNA(genes) || any(!nzchar(genes))) stop("Missing gene ID in a feature list.")
    unique(genes)
  }), methods)
common_genes <- sort(Reduce(intersect, gene_sets))

all_genes <- sort(unique(unlist(gene_sets, use.names = FALSE)))
membership <- data.frame(Gene = all_genes, check.names = FALSE)
for (method in methods) {
  membership[[method]] <- as.integer(all_genes %in% gene_sets[[method]])
}
membership$Method_count <- rowSums(membership[methods])
membership <- membership[order(-membership$Method_count, membership$Gene), ]

write.csv(data.frame(Gene = common_genes), file.path(project_dir, "Table_Five_models_common_genes.csv"),
          row.names = FALSE, quote = FALSE, fileEncoding = "UTF-8")
write.csv(membership, file.path(project_dir, "Table_Five_models_gene_membership.csv"),
          row.names = FALSE, quote = FALSE, fileEncoding = "UTF-8")

# Step 5 reads intersectGenes.txt directly. The membership CSV is for reporting only.
write.table(data.frame(Gene = common_genes), file.path(project_dir, "intersectGenes.txt"),
            sep = "\t", quote = FALSE, row.names = FALSE)
message("Five-method intersection: ", length(common_genes), " genes.")
if (!length(common_genes)) stop("No shared genes. Cox modeling cannot proceed.")

ml_table_file <- file.path(project_dir, "Table9. ML Results.xlsx")
write_ml_results_table(ml_table_file, lasso_table, gbm_table, dt_table, rf_table, svm_table)
message("Exported machine-learning results: ", ml_table_file)

# Run the existing SVM feature-count sweep unless only the supplementary table is requested.
if (!"--table-only" %in% commandArgs(trailingOnly = TRUE)) {
  # ---------------------- Estimate generalization error and track progress ----------------------

  # Evaluate generalization error for the top 30 features and report progress and estimated time remaining.
  progressBar <- txtProgressBar(min = 1, max = 30, style = 3)  # Initialize the progress bar.
  featSweep <- lapply(1:30, function(i) {
    res <- FeatSweep_wrap_progress(i, results, data)  # Call the function that estimates generalization error.
    setTxtProgressBar(progressBar, i)                 # Update the progress bar.
    return(res)                                       # Return the current result.
  })
  close(progressBar)                                  # Close the progress bar.

  # Use the smallest class proportion as the no-information error baseline.
  no.info <- min(prop.table(table(data[, 1])))         # Calculate the no-information error rate.

  # Calculate the mean generalization error rate for each feature count.
  errors <- sapply(featSweep, function(x) ifelse(is.null(x), NA, x$error))  # Calculate the mean error rate.

  # ---------------------- Export plots ----------------------

  # Plot the generalization error rate and save the curve as a PDF.
  pdf(file = "errors.pdf", width = 5, height = 5)      # Open the PDF device.
  PlotErrors(errors, no.info = no.info)                 # Call the plotting function to draw the error rate curve.
  dev.off()                                           # Close the PDF device.

  # Plot cross-validation accuracy, calculated as 1 minus the error rate, and save the curve as a PDF.
  pdf(file = "accuracy.pdf", width = 5, height = 5)      # Open the PDF device.
  PlotAccuracy(1 - errors, no.info = no.info)           # Call the plotting function to draw the accuracy curve.
  dev.off()                                           # Close the PDF device.

  # Combine the error rate and accuracy plots and save them as a PDF.
  pdf(file = "combined_plots.pdf", width = 10, height = 5)  # Open a PDF device for a multi-panel figure.
  par(mfrow = c(1, 2))                                # Arrange the two plots side by side.
  PlotErrors(errors, no.info = no.info)               # Plot the error rate.
  PlotAccuracy(1 - errors, no.info = no.info)         # Plot the accuracy.
  dev.off()                                           # Close the PDF device.

  # ---------------------- Select and export the optimal features ----------------------

  # Select the top features using the feature count that minimizes the error rate.
  optimalFeatureCount <- which.min(errors)            # Find the feature count with the lowest error rate.
  featureGenes <- topFeatures[1:optimalFeatureCount, 1, drop = FALSE]  # Select the optimal features.

  # Write the selected features to a text file without column headers or row numbers.
  write.table(featureGenes, file = "SVM-RFE.gene.txt", sep = "\t",
              quote = FALSE, row.names = FALSE, col.names = FALSE)  # Save the selected features to a file.
  write.csv(featureGenes, "SVM_Top20_Genes.csv", row.names=F)

  # Report that all steps are complete.
  cat("所有步骤执行完毕，结果文件已保存！\n")   # Notify the user that the analysis is complete.
}


category_labels <- sprintf("%s\n(n = %d)", methods, lengths(gene_sets))
venn_plot <- VennDiagram::venn.diagram(
  x = gene_sets,
  filename = NULL,
  disable.logging = TRUE,
  category.names = category_labels,
  fill = c("#F26B5E", "#66B5D0", "#42C7AD", "#6677A8", "#F39A78"),
  alpha = rep(0.56, 5),
  col = rep(NA, 5),
  lwd = rep(0, 5),
  cex = 1.05,
  fontfamily = "sans",
  label.col = "#172638",
  cat.cex = 1.05,
  cat.fontface = "bold",
  cat.fontfamily = "sans",
  cat.col = c("#9A352D", "#225A78", "#185D50", "#374C78", "#8B422C"),
  margin = 0.08,
  scaled = FALSE
)

shared_heading <- sprintf("Shared by all five methods (n = %d)", length(common_genes))
shared_genes <- if (length(common_genes)) paste(common_genes, collapse = ", ") else "None"
shared_text <- paste(strwrap(shared_genes, width = 80L), collapse = "\n")

draw_figure <- function() {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(y = 0.575, width = 0.96, height = 0.80))
  grid::grid.draw(venn_plot)
  grid::popViewport()
  grid::grid.text(shared_heading, y = 0.12,
                  gp = grid::gpar(fontfamily = "sans", fontsize = 12, fontface = "bold", col = "#172638"))
  grid::grid.text(shared_text, y = 0.085, just = "top",
                  gp = grid::gpar(fontfamily = "sans", fontsize = 11, col = "#172638"))
}

png_file <- file.path(project_dir, "Table_Five_models_Venn.png")
grDevices::png(png_file, width = 8, height = 8, units = "in", res = 300, bg = "white")
tryCatch(draw_figure(), finally = grDevices::dev.off())
pdf_file <- file.path(
  project_dir,
  "Table_Five_models_Venn.pdf"
)
grDevices::pdf(pdf_file, width = 7.5, height = 8, family = "sans", useDingbats = FALSE)
tryCatch(draw_figure(), finally = grDevices::dev.off())

for (method in methods) message(method, ": ", length(gene_sets[[method]]), " unique genes")
message(shared_heading, ": ", shared_genes)


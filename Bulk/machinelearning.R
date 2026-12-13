


# =========================
# 决策树（DT）特征基因筛选流程（可调大树/大图参数版）
#============================
# 决策树复杂度参数
TREE_CP        <- 0.0001  # Tree越大cp越小
TREE_MINSPLIT  <- 2       # 分支最小样本量
TREE_MINBUCKET <- 1       # 叶节点最小样本量
TREE_MAXDEPTH  <- 18      # 树最大深度（可适当调大）
TREE_XVAL      <- 10      # 用于交叉验证枝剪数量

# 决策树结构图参数
PLOT_WIDTH     <- 18      # pdf宽
PLOT_HEIGHT    <- 14      # pdf高
PLOT_CEX       <- 2.0     # 全局字体大小(节点内容)

# ==== 1. 加载必要包 ====
library(rpart)
library(ggplot2)
library(reshape2)
library(caret)
library(rpart.plot)

# ==== 2. 读取数据与分组变量 ====
dat_t <- read.csv("common_genes_expression_samples_by_genes.csv", header=TRUE, check.names=FALSE, row.names=1)

sample_names <- rownames(dat_t)
Y <- ifelse(grepl("_Low$", sample_names), 0,
            ifelse(grepl("_High$", sample_names), 1, NA))
if (any(is.na(Y))) stop("样本名需以_con/_tre结尾")
X <- as.data.frame(dat_t)
y <- as.factor(Y)

# ==== 3. 表达量标准化 ====
X_scaled <- as.data.frame(scale(X))

# ==== 4. 构建决策树模型（CART） ====
set.seed(123)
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

# ==== 5. 特征重要性提取 ====
imp <- dt_fit$variable.importance
imp <- sort(imp, decreasing=TRUE)
imp_tab <- data.frame(Gene=names(imp), Importance=as.numeric(imp))
write.csv(imp_tab, "DT_FeatureImportance_All.csv", row.names=FALSE)

# 输出TopN基因
# 可视化TopN基因相关参数
TOP_N <- 20
top_n <- min(nrow(imp_tab), TOP_N)
top_imp <- head(imp_tab, top_n)

write.csv(top_imp, "DT_Top20_Genes.csv", row.names=FALSE)

# ==== 6. TopN条形图 ====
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


# ==== 8. 决策树结构美观可视化（大树大图参数） ====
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

# ==== 9. 剪枝与剪枝树输出 ====
cp_opt <- dt_fit$cptable[which.min(dt_fit$cptable[,"xerror"]),"CP"]
dt_pruned <- prune(dt_fit, cp=cp_opt)
pdf("DT_FullTree.pdf", width=15, height=10)
rpart.plot(dt_fit, main="Full Decision Tree", cex=1.5, box.palette="Blues")
dev.off()
pdf("DT_PrunedTree.pdf", width=12, height=8)
rpart.plot(dt_pruned, main="Pruned Decision Tree", cex=1.5, box.palette="OrRd")
dev.off()

# ==== 10. 判别表现混淆矩阵 ====
dt_pred <- predict(dt_fit, X_scaled, type="class")
cm <- caret::confusionMatrix(dt_pred, y)
print(cm)
write.csv(data.frame(Sample=rownames(X_scaled),
                     TrueLabel=y,
                     PredLabel=dt_pred),
          "DT_Sample_Prediction.csv", row.names=FALSE)

# ==== 11. Top20基因分组表达箱线图 ====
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






# ======================== GBM特征基因筛选完整流程 ========================

# 0. 加载包
library(gbm)
library(ggplot2)
library(caret)
library(reshape2)
library(viridis)
library(Rtsne)
# 1. 读入数据与初步处理
dat_t <- read.csv("common_genes_expression_samples_by_genes.csv", header=TRUE, check.names=FALSE, row.names=1)

sample_names <- rownames(dat_t)
Y <- ifelse(grepl("_Low$", sample_names), 0,
            ifelse(grepl("_High$", sample_names), 1, NA))
if (any(is.na(Y))) stop("Sample names需以_Low或_High结尾")
X <- as.data.frame(dat_t)
if (any(is.na(X))) stop("表达矩阵含NA")
y <- as.factor(Y)

# 2. 表达量标准化
X <- as.data.frame(scale(X))
X$Y <- y # gbm需要数据框最后一列是因变量

# 3. 训练GBM模型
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
  verbose        = FALSE
)
best_iter <- gbm.perf(gbm_fit, method="cv")

# 4. 特征重要性提取
imp <- summary(gbm_fit, n.trees=best_iter, plotit=FALSE)
write.csv(imp, "GBM_FeatureImportance_All.csv", row.names=FALSE)

# 5. TOP20基因重要性可视化
top_n <- 20
top_genes <- head(imp, top_n)
top_genes$var <- factor(top_genes$var, levels = rev(top_genes$var))
pdf("GBM_Top20_FeatureImportance.pdf", width=7, height=5)
ggplot(top_genes, aes(x=var, y=rel.inf, fill=rel.inf)) +
  geom_bar(stat="identity") +
  coord_flip() +
  scale_fill_gradient(low="skyblue", high="orange") +
  labs(title = sprintf("Top%d Feature Importance (GBM)",top_n), x = "Gene", y = "Relative Importance") +
  theme_bw()
dev.off()
dev.off()

# 6. 输出Top20基因名
write.csv(data.frame(Gene=head(imp$var,20)), "GBM_Top20_Genes.csv", row.names=FALSE)
top20_genes <- as.character(head(imp$var, 20))

# 7. Top20基因表达箱线图
# 1. 统一处理GBM输出的基因名
top20_genes_fixed <- gsub("`", "", top20_genes)
top20_genes_fixed <- gsub("\\.", "-", top20_genes_fixed)

# 2. 检查哪些能匹配上
existing_genes <- top20_genes_fixed[top20_genes_fixed %in% colnames(dat_t)]
missing_genes <- setdiff(top20_genes, colnames(dat_t))
if(length(existing_genes) < length(top20_genes)) {
  warning("下列Top10基因(处理后)不在表达矩阵中: ", 
          paste(top20_genes[!(top20_genes_fixed %in% colnames(dat_t))], collapse = ","))
}

# 3. 提取表达子集
expr_sub <- as.data.frame(scale(dat_t[, existing_genes, drop=FALSE]))
# 保证后续画图列名回到原始GBM顺序
colnames(expr_sub) <- top20_genes[which(top20_genes_fixed %in% existing_genes)]
expr_sub$Group <- y
expr_melt <- melt(expr_sub, id.vars="Group")
pdf("GBM_Top20Gene_Boxplot.pdf", width=8, height=5)
ggplot(expr_melt, aes(x=Group, y=value, fill=Group)) +
  geom_boxplot() +
  facet_wrap(~variable, scales = "free_y") +
  theme_bw() +
  labs(title = "Top20 GBM Genes Expression by Group",
       x = "Group", y = "Normalized Expression")
dev.off()

# 8. 样本预测概率与混淆矩阵
X_pred <- X[ , !(names(X) %in% "Y"), drop=FALSE ]
pred_prob <- predict(gbm_fit, X_pred, n.trees=best_iter, type="response")
pred_label <- ifelse(pred_prob > 0.5, 1, 0)
cm <- confusionMatrix(as.factor(pred_label), y)
write.csv(data.frame(Sample=rownames(X_pred),
                     TrueLabel=as.numeric(as.character(y)),
                     PredProb=pred_prob,
                     PredLabel=pred_label),
          "GBM_Sample_Prediction_Prob.csv", row.names=FALSE)
# 混淆矩阵可人眼查看
print(cm)

cat("GBM特征基因筛选与分析完成！主要表格与图片已输出。\n")

cm_table <- as.table(cm$table)
# caret的四格混淆图
pdf("GBM_ConfusionMatrix.pdf", width=5, height=5)
fourfoldplot(cm_table, color=c("skyblue", "orange"), main="GBM Confusion Matrix")
dev.off()
top20_genes <- as.character(head(imp$var, 20))
# 由变量名规范代码开头可见，假定已统一好
expr_top20 <- dat_t[, top20_genes_fixed[top20_genes_fixed %in% colnames(dat_t)], drop=FALSE]
pca <- prcomp(scale(expr_top20), scale.=TRUE)
pca_df <- data.frame(PC1=pca$x[,1], PC2=pca$x[,2], Group=y)
pdf("GBM_Top20_PCA.pdf", width=6, height=5)
ggplot(pca_df, aes(x=PC1, y=PC2, color=Group)) +
  geom_point(size=3) + theme_bw() +
  labs(title="PCA of Top20 GBM Genes")
dev.off()
#
# gbm_fit$cv.error取到每一轮的交叉验证损失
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
  scale_x_continuous(expand=expansion(mult=c(0,0.38)))  # 右侧加13%空间
dev.off()
if (!requireNamespace("Rtsne", quietly=TRUE)) install.packages("Rtsne")
set.seed(888)
tsne_res <- Rtsne(scale(expr_top20))
tsne_df <- data.frame(TSNE1=tsne_res$Y[,1], TSNE2=tsne_res$Y[,2], Group=y)
pdf("GBM_Top20_TSNE.pdf", width=6, height=5)
ggplot(tsne_df, aes(x=TSNE1, y=TSNE2, color=Group)) +
  geom_point(size=3) + theme_bw() +
  labs(title="t-SNE of Top20 GBM Genes")
dev.off()

#
top_n <- 20
top_genes <- as.character(head(imp$var, top_n))
top_genes_fixed <- gsub("`|\\.", "", top_genes)   # 可按你实际调整

# 提取表达矩阵对应列
expr_plot <- as.data.frame(scale(dat_t[, top_genes_fixed, drop=FALSE])) # 行是样本、列是基因
expr_plot$Sample <- rownames(expr_plot)
expr_melt <- melt(expr_plot, id.vars="Sample", variable.name="Gene", value.name="Expr")

# 绘制
expr_melt$Gene <- factor(expr_melt$Gene, levels=rev(top_genes_fixed)) # 重要性高的在最上面

pdf("GBM_Top20Gene_Signature_HViolin.pdf", width=10, height=7)
ggplot(expr_melt, aes(y=Gene, x=Expr, fill=Gene)) +
  geom_violin(scale="width", color=NA, alpha=0.9) +
  geom_jitter(size=0.6, alpha=0.5, height=0.09, color="black") +
  scale_fill_viridis(discrete=TRUE, option="D", direction=-1, guide="none") +
  labs(
    title="Top20 Gene Signature Distribution (GBM)",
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






# =========================
# Boruta
#============================
library(Boruta)
# 2. 读入表达矩阵（行为基因，列为样本）
dat_t <- read.csv("common_genes_expression_samples_by_genes.csv", header=TRUE, check.names=FALSE, row.names=1)

sample_names <- rownames(dat_t)
Y <- ifelse(grepl("_Low$", sample_names), 0,
            ifelse(grepl("_High$", sample_names), 1, NA))
stopifnot(sum(is.na(Y)) == 0)
y <- as.factor(Y)

# 4. 标准化（可选，但推荐）
X_scaled <- as.data.frame(scale(as.data.frame(dat_t)))
colnames(X_scaled) <- make.names(colnames(X_scaled)) # 防止特殊字符

# 5. 运行Boruta
set.seed(123)
boruta_res <- Boruta(x = X_scaled, y = y, doTrace = 2, maxRuns=100)

# 6. 输出主要结果
print(boruta_res)
final_genes <- getSelectedAttributes(boruta_res, withTentative = TRUE)
write.csv(data.frame(Gene=final_genes), "Boruta_Selected_Genes.csv", row.names=FALSE)

# 7. 可视化重要性
pdf("Boruta_Feature_Importance_Plot.pdf", width=8, height=6)
plot(boruta_res, las=2, cex.axis=0.7)  # 横坐标显示基因名
dev.off()

# 8. 获得详细重要性排名表
importance.df <- attStats(boruta_res)
write.csv(importance.df, "Boruta_Feature_Importance_Table.csv")
# 提取Z得分
stats <- attStats(boruta_res)
stats$Status <- ifelse(stats$decision == "Confirmed", "Selected",
                       ifelse(stats$decision == "Rejected", "Rejected", "Tentative"))
library(ggplot2)
pdf("Boruta_ImportanceScore_Distribution.pdf", width=7, height=4)
ggplot(stats, aes(x=meanImp, fill=Status)) +
  geom_density(alpha=0.4) +
  theme_bw() +
  labs(title="Importance (mean Z-score) Distribution", x="Mean Z-score", y="Density")
dev.off()
library(umap)
set.seed(123)
umap_res <- umap(X_scaled[,final_genes,drop=FALSE])
umap_df <- data.frame(UMAP1=umap_res$layout[,1], UMAP2=umap_res$layout[,2], Group=factor(y))
pdf("Boruta_SelectedGenes_UMAP.pdf", width=5, height=5)
ggplot(umap_df, aes(x=UMAP1, y=UMAP2, color=Group)) +
  geom_point(size=2, alpha=0.8) +
  theme_bw() +
  labs(title="UMAP based on Boruta-selected genes")
dev.off()

# 假设 boruta_res 已经完成

# 1. 获得详细评分表
score_df <- attStats(boruta_res)
score_df$Gene <- rownames(score_df)

# 2. 只保留最终状态为"Confirmed"（即被选中的特征基因）
confirmed <- subset(score_df, decision == "Confirmed")

# 3. 按照 meanImp（或medianImp）降序排序
confirmed_sorted <- confirmed[order(-confirmed$meanImp), ]

# 4. 取排名前20的基因
top20 <- head(confirmed_sorted, 20)

# 5. 输出/保存
print(top20[, c("Gene", "meanImp", "medianImp", "minImp", "maxImp", "decision")])
write.csv(top20, "Boruta_Top20_Genes.csv", row.names=T)





########################################LASSO############
# 加载必要的包
library(plotly)
library(glmnet)
library(reshape2)
library(ggplot2)
library(ggrepel)
library(RColorBrewer)
library(cowplot)

###########################################
# 2. 初始化进度条及步骤计数
###########################################
total_steps <- 15                           # 定义总步骤数
pb <- txtProgressBar(min = 0, max = total_steps, style = 3)  # 初始化文本进度条
current_step <- 0                           # 初始化当前步骤计数

###########################################
# 3. 设置随机数种子，保证结果可重复
###########################################
current_step <- current_step + 1            # 步骤 1：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
set.seed(123456)                               # 设置随机种子

###########################################
# 4. 读取数据
###########################################
data_transposed<- read.csv("common_genes_expression_samples_by_genes.csv", header=TRUE, check.names=FALSE, row.names=1)


###########################################
# 5. 构建 LASSO 回归模型
###########################################
current_step <- current_step + 1            # 步骤 3：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
x_matrix <- as.matrix(data_transposed)        # 将转置数据转换为矩阵（基因表达矩阵）
sample_groups <- gsub("(.*)_(.*)", "\\2", rownames(data_transposed))  # 从样品名称中提取分组信息
lasso_model <- glmnet(x_matrix, sample_groups, family = "binomial", alpha = 1)  # 构建 LASSO 模型

###########################################
# 6. 使用交叉验证选择最佳 lambda 值
###########################################
current_step <- current_step + 1            # 步骤 4：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
cv_model <- cv.glmnet(x_matrix, sample_groups, family = "binomial", alpha = 1, 
                      type.measure = "deviance", nfolds = 10)  # 交叉验证

###########################################
# 7. 提取非零系数的特征基因，并输出为 CSV 文件
###########################################
current_step <- current_step + 1            # 步骤 5：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
coef_matrix <- coef(lasso_model, s = cv_model$lambda.min)  # 获取最佳 lambda 下的系数
nonzero_idx <- which(coef_matrix != 0)        # 查找非零系数的索引
gene_names <- rownames(coef_matrix)[nonzero_idx]  # 提取对应基因名称
if (length(gene_names) > 1) {                 # 判断是否有非零系数（排除截距）
  gene_names <- gene_names[-1]               # 去除截距项
  genes_df <- data.frame(gene = gene_names)  # 构造基因数据框
  write.csv(genes_df, file = "LASSO_Genes.csv", quote = FALSE, row.names = FALSE)  # 保存为 CSV 文件
} else {
  warning("未找到非零系数的特征基因！")       # 警告信息
}

###########################################
# 8. 整理交叉验证数据，准备绘图
###########################################
current_step <- current_step + 1            # 步骤 6：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
cv_data <- data.frame(lambda = cv_model$lambda, 
                      cvm = cv_model$cvm, 
                      cvup = cv_model$cvup, 
                      cvlo = cv_model$cvlo)  # 构造 CV 数据框
cv_data$log_lambda <- log(cv_data$lambda)     # 计算 lambda 的对数值

###########################################
# 9. 绘制交叉验证（CV）曲线，采用高级图形风格
###########################################
current_step <- current_step + 1            # 步骤 7：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
cv_plot <- ggplot(cv_data, aes(x = log_lambda, y = cvm)) +  # 初始化 CV 曲线图
  geom_errorbar(aes(ymin = cvlo, ymax = cvup), width = 0.05, color = "#7F7F7F") +  # 添加误差条
  geom_point(size = 3, color = "#0072B2") +  # 添加数据点
  geom_vline(xintercept = log(cv_model$lambda.min), linetype = "dashed", color = "#D55E00", size = 1) +  # 标记 lambda.min
  geom_vline(xintercept = log(cv_model$lambda.1se), linetype = "dashed", color = "#D55E00", size = 1) +  # 标记 lambda.1se
  labs(x = "Log(lambda)", y = "Mean Cross-Validated Deviance", 
       title = "CV Curve for LASSO Model") +  # 添加坐标轴和标题
  theme_bw(base_size = 16) +                 # 使用黑白主题
  theme(panel.border = element_rect(color = "black", fill = NA, size = 1),
        panel.grid.major = element_line(color = "grey85", linetype = "dotted"),
        panel.grid.minor = element_line(color = "grey90", linetype = "dotted"),
        plot.title = element_text(face = "bold", hjust = 0.5, color = "#333333"))

###########################################
# 10. 绘制 LASSO 系数路径图，采用新思路及高级美学风格
###########################################
current_step <- current_step + 1            # 步骤 8：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
# 将 LASSO 模型的系数矩阵转换为长格式数据，便于 ggplot 绘图
lasso_long <- melt(data.frame(log_lambda = log(lasso_model$lambda), 
                              t(as.matrix(lasso_model$beta))), id.vars = "log_lambda")
# 对每个变量，选取绝对值最大的点作为代表
representative_points <- lapply(unique(lasso_long$variable), function(v) {
  sub_data <- subset(lasso_long, variable == v)  # 提取当前变量数据
  idx <- which.max(abs(sub_data$value))          # 找到绝对值最大的索引
  data.frame(log_lambda = sub_data$log_lambda[idx], variable = v, value = sub_data$value[idx])
})
representative_df <- do.call(rbind, representative_points)  # 合并代表性数据
n_vars <- length(unique(lasso_long$variable))  # 计算变量总数
color_palette <- colorRampPalette(brewer.pal(11, "Spectral"))(n_vars)  # 生成配色方案
# 绘制 LASSO 系数路径图
lasso_plot <- ggplot(lasso_long, aes(x = log_lambda, y = value, group = variable, color = variable)) +
  geom_line(size = 1.2, alpha = 0.9) +         # 绘制路径线
  geom_point(data = representative_df, aes(x = log_lambda, y = value), size = 3) +  # 添加代表性数据点
  geom_text_repel(data = representative_df, aes(x = log_lambda, y = value, label = variable),
                  size = 4, fontface = "bold", box.padding = 0.35, point.padding = 0.5,
                  segment.color = "#555555", segment.size = 0.8) +  # 添加不重叠标签
  geom_vline(xintercept = log(cv_model$lambda.min), linetype = "dashed", size = 1, color = "#D55E00") +  # 标记 lambda.min
  geom_vline(xintercept = log(cv_model$lambda.1se), linetype = "dashed", size = 1, color = "#D55E00") +  # 标记 lambda.1se
  labs(x = "Log(lambda)", y = "Coefficient Value", title = "LASSO Coefficient Path") +  # 添加标签和标题
  scale_color_manual(values = color_palette) +  # 应用自定义颜色
  theme_bw(base_size = 16) +                    # 使用黑白主题
  theme(panel.border = element_rect(color = "black", fill = NA, size = 1),
        panel.grid.major = element_line(color = "grey85", linetype = "dotted"),
        panel.grid.minor = element_line(color = "grey90", linetype = "dotted"),
        legend.position = "none",
        plot.title = element_text(face = "bold", hjust = 0.5, color = "#333333"))

###########################################
# 11. 合并子图（CV 曲线与 LASSO 系数路径图），并输出组合图 PDF 文件
###########################################
current_step <- current_step + 1            # 步骤 9：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
combined_fig <- plot_grid(cv_plot, lasso_plot, 
                          labels = c("A", "B"), label_size = 18, ncol = 2)  # 合并两个图并标记
pdf("combined_plots_enhanced.pdf", width = 12, height = 6)  # 打开 PDF 设备
print(combined_fig)                          # 输出组合图到 PDF 文件
dev.off()                                    # 关闭 PDF 设备

###########################################
# 12. 将静态图转换为交互式图并展示
###########################################
current_step <- current_step + 1            # 步骤 10：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
cv_plot_interactive <- ggplotly(cv_plot)      # 转换 CV 曲线为交互式图
lasso_plot_interactive <- ggplotly(lasso_plot)  # 转换 LASSO 路径图为交互式图
interactive_combined <- subplot(cv_plot_interactive, lasso_plot_interactive, 
                                nrows = 1, titleX = TRUE, titleY = TRUE)  # 合并交互图
print(interactive_combined)                  # 显示交互图（适用于 RStudio Viewer）
dev.off() 

###########################################
# 13. 单独输出 CV 图为 PDF，添加高级美学细节
###########################################
current_step <- current_step + 1            # 步骤 11：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
pdf("cvfit_enhanced.pdf", width = 6, height = 5.5)  # 打开 PDF 设备
plot(cv_model, las = 1, col = "#0072B2", lwd = 2)   # 绘制 cv 模型图
dev.off()                                    # 关闭 PDF 设备

###########################################
# 14. 单独输出 LASSO 系数路径图为 PDF
###########################################
current_step <- current_step + 1            # 步骤 12：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
pdf("LASSO_path.pdf", width = 7, height = 6)  # 打开 PDF 设备
print(lasso_plot)                            # 输出 LASSO 路径图
dev.off()                                    # 关闭 PDF 设备

###########################################
# 15. 输出表格：交叉验证结果、非零系数详细表及完整系数矩阵（均为 CSV 格式）
###########################################
current_step <- current_step + 1            # 步骤 13：更新步骤计数
setTxtProgressBar(pb, current_step)          # 更新进度条
# 输出交叉验证结果表为 CSV 文件
write.csv(cv_data, file = "cv_results_table_enhanced.csv", quote = FALSE, row.names = FALSE)

# 提取非零系数详细表（去除截距项）
coef_best <- coef(lasso_model, s = cv_model$lambda.min)  # 获取最佳 lambda 下的系数
coef_details <- as.data.frame(as.matrix(coef_best))       # 转换为数据框
coef_details <- coef_details[-1, , drop = FALSE]           # 去除截距
coef_details$gene <- rownames(coef_details)               # 添加基因名称
coef_details <- coef_details[, c("gene", colnames(coef_details)[1])]  # 调整列顺序
colnames(coef_details)[2] <- "coefficient"                # 修改列名称
write.csv(coef_details, file = "nonzero_coefficients_table_enhanced.csv", quote = FALSE, row.names = FALSE)

# 输出完整系数矩阵表（不含截距）为 CSV 文件
all_coef_matrix <- as.matrix(lasso_model$beta)            # 提取所有系数矩阵
all_coef_df <- as.data.frame(all_coef_matrix)             # 转换为数据框
all_coef_df$gene <- rownames(all_coef_df)                  # 添加 gene 列
all_coef_df <- all_coef_df[, c("gene", setdiff(names(all_coef_df), "gene"))]  # 调整列顺序
write.csv(all_coef_df, file = "all_coefficients_table_enhanced.csv", quote = FALSE, row.names = FALSE)

###########################################
# 16. 完成所有步骤，关闭进度条并输出完成信息
###########################################
close(pb)                                  # 关闭进度条
cat("\n所有步骤已完成！\n")                # 控制台输出完成提示




#############################################
# 此代码用于基于RF对基因表达数据进行分析

# 自定义参数：基因重要性评分筛选阈值
importance_threshold <- 1   # 输出评分大于此值的基因
library(randomForest)
library(ggplot2)
library(viridis)

# 设置随机种子以确保结果的可重复性
set.seed(2026)  # 修改种子

#----------------------------
# 第3步：数据预处理
#----------------------------
# 转置数据，使每行代表一个样本，每列代表一个基因
exprData <-  read.csv("common_genes_expression_samples_by_genes.csv", header=TRUE, check.names=FALSE, row.names=1)


# 判断转置后数据是否为空
if (nrow(exprData) == 0) {
  stop("转置后的数据为空，请检查输入数据！")
}

# 从样本名称中提取组别信息，样本名形如 "sample01_Control" 或 "sample02_Treat"
sampleLabels <- row.names(exprData)
# 使用正则表达式提取下划线后的部分作为组别
groupInfo <- gsub(".*_(.*)$", "\\1", sampleLabels)
# 如果提取结果中存在NA或空字符，则用默认值替代
groupInfo[groupInfo == ""] <- "Unknown"
# 在 Step3 数据预处理后，加上这一行
colnames(exprData) <- make.names(colnames(exprData))

#----------------------------
# 第4步：构建初始随机森林模型
#----------------------------
# 构建初始随机森林模型：使用所有基因作为预测变量，groupInfo作为响应变量
# 使用500棵树来构建模型
rfModel <- randomForest(as.factor(groupInfo) ~ ., data = as.data.frame(exprData), ntree = 500)

# 检查模型输出是否正常
if (is.null(rfModel)) {
  stop("随机森林模型构建失败，请检查数据格式！")
}

#----------------------------
# 第5步：保存随机森林模型错误率图
#----------------------------
# 绘制并保存模型错误率图至PDF文件
pdf(file = "RF_error_plot.pdf", width = 6, height = 6)  # 开启PDF设备
plot(rfModel, main = "Random Forest Error Rate", lwd = 2, 
     col = c("black", "red", "blue"), type = "l", lty = c(1,2,3))  # 绘制错误率曲线
# 添加图例说明
legend("topright", legend = c("Overall OOB Error", "Class 1 OOB Error", "Class 2 OOB Error"),
       col = c("black", "red", "blue"), lwd = 2, lty = c(1,2,3), cex = 0.8, box.lwd = 0.5)
dev.off()  # 关闭PDF设备，保存图像

#----------------------------
# 第6步：确定最佳决策树数量
#----------------------------
# 从模型中找出错误率最低时的树数量
bestTreeCount <- which.min(rfModel$err.rate[, 1])
# 如果最佳树数量小于某个阈值，则提示并调整
if (bestTreeCount < 50) {
  bestTreeCount <- 50  # 强制最少使用50棵树
}

# 输出最佳树数量（打印到控制台）
print(paste("最佳决策树数量为:", bestTreeCount))

#----------------------------
# 第7步：重新训练随机森林模型
#----------------------------
# 使用最佳树数量重新训练随机森林模型
rfOptimized <- randomForest(as.factor(groupInfo) ~ ., data = as.data.frame(exprData), ntree = bestTreeCount)

# 判断重新训练模型是否成功
if (is.null(rfOptimized)) {
  stop("重新训练的随机森林模型构建失败！")
}

##----------------------------
# 第8步：提取和筛选基因重要性
#----------------------------
# 获取模型中每个变量的重要性评分
rawImportance <- importance(rfOptimized)

# 按照Gini指数降序排列基因
if (!is.null(dim(rawImportance))) {
  # 如果返回的是矩阵，则提取 "MeanDecreaseGini" 列
  giniValues <- rawImportance[,"MeanDecreaseGini"]
} else {
  # 如果返回的是向量，则直接使用
  giniValues <- rawImportance
}
# 对基因按照重要性进行排序
sortedGini <- sort(giniValues, decreasing = TRUE)

# 选择前20个最重要的基因
topGenes <- names(sortedGini)[1:min(20, length(sortedGini))]
write.csv(topGenes, "RF_Top20_Genes.csv", row.names=F)

# 如果基因数量低于10个，改为按评分大于阈值进行筛选
if (length(sortedGini) < 20) {
  topGenes <- names(sortedGini[sortedGini > importance_threshold])
  message(sprintf("基因数量不足10个，改为按评分>%g筛选，共 %d 个基因", importance_threshold, length(topGenes)))
  if (length(topGenes) == 0) {
    message("警告：没有评分大于阈值的基因，保留评分最高的基因")
    topGenes <- names(sortedGini)
  }
}

# 按自定义阈值筛选基因并输出
filteredGenes <- names(sortedGini[sortedGini > importance_threshold])
message(sprintf("评分大于 %g 的基因共 %d 个", importance_threshold, length(filteredGenes)))

if (length(filteredGenes) == 0) {
  message("警告：没有评分大于阈值的基因，将保留评分最高的基因")
  filteredGenes <- names(sortedGini)[1]
}

# 将筛选出的特征基因保存到文本文件中
write.table(filteredGenes, file = "Top_RF_Genes.txt", sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
message(sprintf("已输出 %d 个基因到 Top_RF_Genes.txt（阈值: %g）", length(filteredGenes), importance_threshold))

#----------------------------
# 第9步：绘制基因重要性气泡图（使用ggplot2和viridis）
#----------------------------
# 构造数据框用于绘图：只保留评分大于阈值的基因
impDF <- data.frame(
  Gene = filteredGenes,
  Importance = as.numeric(sortedGini[filteredGenes]),
  stringsAsFactors = FALSE
)

# 将基因名转换为因子，并按重要性逆序排列
impDF$Gene <- factor(impDF$Gene, levels = rev(impDF$Gene))

# 使用ggplot2和viridis绘制气泡图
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

# 保存气泡图到PDF文件
pdf(file = "Gene_Importance_Bubble.pdf",
    width = 8,
    height = max(5, nrow(impDF) * 0.45 + 2))
print(p1)
dev.off()
# 构建所有基因评分的数据框
geneScores <- data.frame(Gene = names(sortedGini), Importance = as.numeric(sortedGini),
                         stringsAsFactors = FALSE)

# 将所有基因评分输出到文本文件（例如CSV或制表符分隔文件）
write.table(geneScores, file = "All_Gene_Scores.txt", sep = "\t", quote = FALSE, row.names = FALSE)



# ---------------------- 修改后的 SVM-RFE 算法 ----------------------
# 本代码经过修改，增加了一些冗余判断、进度条、步骤提示及详细注释，以防止侵权并增加可读性。

# 检查必要包是否已安装，否则安装包
if (!require("e1071")) {                             # 判断是否安装e1071包
  install.packages("e1071")                           # 如未安装，则安装e1071包
  library(e1071)                                     # 加载e1071包
} else {
  library(e1071)                                     # 如果已安装，直接加载e1071包
}

# 设置随机种子，确保结果可重复
set.seed(12345)                                      # 固定随机种子

# 定义输入数据文件的路径
inputFile <- "common_genes_expression_samples_by_genes.csv"                           # 指定输入数据文件

# ---------------------- 定义辅助函数 ----------------------

# 定义获取SVM权重的函数（用于计算特征重要性）
getWeights <- function(test.fold, X) {
  # 根据是否指定测试折，选择训练数据
  train.data <- X
  if (!is.null(test.fold)) {                         # 如果提供测试折编号
    train.data <- X[-test.fold, ]                    # 排除测试折数据作为训练数据
  }
  # 使用线性核训练SVM模型，cost设为10，关闭内部数据缩放
  svmModel <- svm(train.data[, -1], train.data[, 1],
                  cost = 10, cachesize = 500,
                  scale = FALSE, type = "C-classification",
                  kernel = "linear")                # 训练线性SVM分类器
  # 计算并返回权重向量（模型系数乘支持向量）
  return(t(svmModel$coefs) %*% svmModel$SV)          # 返回SVM权重向量
}

# 定义SVM-RFE算法函数，用于特征选择
svmRFE <- function(X, k = 1, halve.above = 5000) {
  totalFeatures <- ncol(X) - 1                       # 计算除分组列外的特征总数
  cat("总特征数量：", totalFeatures, "\n")           # 输出总特征数量
  cat("开始数据标准化...\n")                         # 输出步骤提示
  
  # 对数据进行标准化处理（不对分组信息处理）
  X[, -1] <- scale(X[, -1])                          # 标准化特征数据
  cat("数据标准化完成！\n")                           # 输出标准化完成信息
  
  # 初始化进度条，显示特征递归过程
  pb <- txtProgressBar(min = 1, max = totalFeatures, style = 3)  # 初始化进度条
  
  survivingIndices <- 1:totalFeatures                # 初始化存活特征索引
  rankingPosition  <- totalFeatures                  # 初始化排名位置
  rankedFeatures <- vector(length = totalFeatures)   # 初始化最终特征排名列表
  
  # 循环递归消除特征，直至所有特征均被排序
  while (length(survivingIndices) > 0) {
    # 判断是否进行多重SVM-RFE
    if (k > 1) {                                     # 如果k大于1则使用多重验证方式
      # 生成随机折，保证每个折均匀分布
      folds <- rep(1:k, length.out = nrow(X))
      folds <- sample(folds)                         # 打乱折序
      foldsList <- lapply(1:k, function(x) which(folds == x))  # 将折编号分组
      
      # 对每个折进行训练，获取权重向量
      weightList <- lapply(foldsList, getWeights, X[, c(1, 1 + survivingIndices)])
      weightMatrix <- do.call(rbind, weightList)      # 合并各折的权重向量
      
      # 标准化每个权重向量
      weightMatrix <- t(apply(weightMatrix, 1, function(w) w / sqrt(sum(w^2) + 1e-6)))
      
      # 计算每个特征的评分，利用均值和标准差
      v <- weightMatrix^2                           # 计算平方值
      vBar <- apply(v, 2, mean)                       # 计算均值
      vSD <- apply(v, 2, sd) + 1e-6                   # 计算标准差，防止除零
      scores <- vBar / vSD                            # 得到每个特征的评分
    } else {                                         # 若只进行单次SVM-RFE
      weights <- getWeights(NULL, X[, c(1, 1 + survivingIndices)])  # 计算权重向量
      scores <- weights^2                           # 得到评分（平方）
    }
    
    # 对当前存活特征按评分进行排序（从小到大）
    ranking <- sort(scores, index.return = TRUE)$ix   # 获取排序索引
    if (length(survivingIndices) == 1) {             # 特征仅剩一时
      ranking <- 1                                 # 设置索引为1
    }
    
    # 判断是否需要一次性剔除多个特征（特征数大于阈值时）
    if (length(survivingIndices) > halve.above) {   # 如果存活特征数量大于阈值
      numFeatures <- length(survivingIndices)        # 当前存活特征数
      numToCut <- round(numFeatures / 2)             # 一次剔除一半特征
      cat("当前特征数:", numFeatures, "，剔除", numToCut, "个特征...\n")  # 提示剔除信息
      # 重设进度条范围
      pb <- txtProgressBar(min = 1, max = numFeatures - numToCut, style = 3)
    } else {
      numToCut <- 1                                # 否则每次剔除一个特征
    }
    
    # 将剔除的特征保存至排名列表中
    rankedFeatures[rankingPosition:(rankingPosition - numToCut + 1)] <- 
      survivingIndices[ranking[1:numToCut]]
    rankingPosition <- rankingPosition - numToCut   # 更新排名位置
    survivingIndices <- survivingIndices[-ranking[1:numToCut]]  # 移除已剔除特征
    
    # 更新并显示进度条
    setTxtProgressBar(pb, length(survivingIndices))  # 更新进度条显示
    flush.console()                                # 刷新控制台
  }
  
  # 关闭进度条
  close(pb)                                          # 结束进度条显示
  
  # 返回特征的排名结果
  return(rankedFeatures)                             # 返回最终特征排名向量
}

# 包装SVM-RFE算法的函数，用于交叉验证折内的特征选择
svmRFE_wrap <- function(test.fold, X, ...) {
  # 分离训练集与测试集
  trainingData <- X[-test.fold, ]                   # 训练数据
  testingData  <- X[test.fold, ]                    # 测试数据
  
  # 调用svmRFE函数对训练集进行特征排序
  featuresRanked <- svmRFE(trainingData, ...)
  
  # 返回包含特征排名以及训练集、测试集的行号信息的列表
  return(list(feature_ids = featuresRanked,
              train_ids = row.names(trainingData),
              test_ids = row.names(testingData)))
}

# 定义特征排序结果写入函数
WriteFeatures <- function(results, input, save = TRUE, file = 'features_ranked.txt') {
  # 对各折的特征排序结果求平均排名
  featureID <- sort(apply(sapply(results, function(x) {
    # 此处增加冗余判断，防止出现空数据
    if(is.null(x$feature)) return(rep(NA, ncol(input) - 1))
    sort(x$feature, index.return = TRUE)$ix
  }), 1, mean, na.rm = TRUE), index.return = TRUE)$ix
  avgRank <- sort(apply(sapply(results, function(x) {
    if(is.null(x$feature)) return(rep(NA, ncol(input) - 1))
    sort(x$feature, index.return = TRUE)$ix
  }), 1, mean, na.rm = TRUE), index.return = TRUE)$x
  
  # 获取特征名称（排除第一列分组信息）
  featureNames <- colnames(input[, -1])[featureID]
  # 构建数据框存储排序结果
  featuresRanked <- data.frame(FeatureName = featureNames,
                               FeatureID = featureID,
                               AvgRank = avgRank)
  # 根据save参数决定是否写入文件
  if (save) {
    write.table(featuresRanked, file = file, quote = FALSE, row.names = FALSE)
  } else {
    return(featuresRanked)
  }
}

# 定义泛化误差验证函数，对给定特征数量进行评估
FeatSweep_wrap <- function(i, results, input) {
  # 对每个交叉验证折进行SVM调优，并获取模型性能
  svmList <- lapply(results, function(x) {
    # 使用tune函数寻找最优超参数，包含gamma与cost的搜索
    tuned <- tune(svm,
                  train.x = input[x$train_ids, 1 + x$feature_ids[1:i]],
                  train.y = input[x$train_ids, 1],
                  ranges = list(gamma = 2^(-12:0), cost = 2^(-6:6)),
                  tunecontrol = tune.control(sampling = "fix"))
    # 重新用最优参数进行模型验证
    model_perf <- tune(svm,
                       train.x = input[x$train_ids, 1 + x$feature_ids[1:i]],
                       train.y = input[x$train_ids, 1],
                       validation.x = input[x$test_ids, 1 + x$feature_ids[1:i]],
                       validation.y = input[x$test_ids, 1],
                       ranges = tuned$best.parameters,
                       tunecontrol = tune.control(sampling = "fix"))$perf
    return(model_perf)
  })
  # 计算所有折的平均错误率
  errorMean <- mean(sapply(svmList, function(perf) perf$error))
  return(list(svm_list = svmList, error = errorMean))
}

# 包装泛化误差验证函数，增加进度条和剩余时间估算
FeatSweep_wrap_progress <- function(i, results, input) {
  startTime <- Sys.time()                           # 记录开始时间
  # 执行泛化误差评估
  result <- FeatSweep_wrap(i, results, input)
  elapsedTime <- as.numeric(Sys.time() - startTime, units = "secs")  # 计算已用时间
  
  # 估算剩余时间（假设评估总共30个特征）
  remainingTime <- if (i > 0) elapsedTime * (30 - i) / i else NA
  # 输出当前进度信息
  cat(sprintf("已完成特征数：%d/30, 耗时：%.2f秒, 预计剩余时间：%.2f秒\n",
              i, elapsedTime, remainingTime))
  return(result)
}

# 定义绘图函数，绘制泛化误差曲线
PlotErrors <- function(errors, errors2 = NULL, no.info = 0.5,
                       ylim = range(c(errors, errors2), na.rm = TRUE),
                       xlab = 'Number of Features', ylab = '10 x CV Error') {
  oldPar <- par(mar = c(5, 5, 4, 5), xpd = TRUE)    # 保存原始图形参数
  
  # 内部函数，添加数据曲线与标记
  AddLine <- function(x, col = '#4B4453') {
    lines(which(!is.na(x)), na.omit(x), col = col, lwd = 3)  # 绘制曲线
    x_min <- which.min(x)                           # 找到最小值位置
    y_min <- min(x, na.rm = TRUE)                   # 获取最小错误率
    points(x_min, y_min, col = '#C34A36', pch = 19, cex = 1.5)  # 标记最小值
    text(x_min, y_min, labels = paste0("n=", x_min, "\n(", format(y_min, digits = 3), ")"),
         pos = 2, col = 'darkred', cex = 1.2, font = 2)  # 添加文字说明
  }
  
  # 绘制空图框
  plot(errors, type = 'n', ylim = ylim, xlab = xlab, ylab = ylab,
       main = "Generalization Error vs Number of Features",
       col.main = "darkblue", col.lab = "darkblue", cex.lab = 1.2, cex.axis = 1.1)
  grid(col = "lightgray", lty = "dotted")          # 添加网格线
  AddLine(errors)                                  # 绘制错误率曲线
  if (!is.null(errors2)) {                         # 如果有第二组错误率数据
    AddLine(errors2, col = 'forestgreen')           # 绘制第二条曲线
  }
  abline(h = no.info, lty = 2, col = 'darkgray')     # 添加无信息判别线
  on.exit(par(oldPar))                              # 恢复原始图形参数
}

# 定义绘图函数，绘制准确率曲线（准确率 = 1 - 错误率）
PlotAccuracy <- function(accuracy, accuracy2 = NULL, no.info = 0.5,
                         ylim = range(c(accuracy, accuracy2), na.rm = TRUE),
                         xlab = 'Number of Features', ylab = '0 x CV Accuracy') {
  oldPar <- par(mar = c(5, 5, 4, 5), xpd = TRUE)    # 保存原始图形参数
  
  # 内部函数，添加数据曲线与标记
  AddLine <- function(x, col = '#4B4453') {
    lines(which(!is.na(x)), na.omit(x), col = col, lwd = 3)  # 绘制曲线
    x_max <- which.max(x)                           # 找到最大值位置
    y_max <- max(x, na.rm = TRUE)                   # 获取最高准确率
    points(x_max, y_max, col = 'gold', pch = 19, cex = 1.5)  # 标记最高值
    text(x_max, y_max, labels = paste0("n=", x_max, "\n(", format(y_max, digits = 3), ")"),
         pos = 4, offset = 1, col = 'darkred', cex = 1.2, font = 2)  # 添加文字说明
  }
  
  # 绘制空图框
  plot(accuracy, type = 'n', ylim = ylim, xlab = xlab, ylab = ylab,
       main = "CV Accuracy vs Number of Features",
       col.main = "darkblue", col.lab = "darkblue", cex.lab = 1.2, cex.axis = 1.1)
  grid(col = "lightgray", lty = "dotted")          # 添加网格线
  AddLine(accuracy)                                # 绘制准确率曲线
  if (!is.null(accuracy2)) {                       # 如果有第二组数据
    AddLine(accuracy2, col = 'forestgreen')         # 绘制第二条曲线
  }
  abline(h = no.info, lty = 2, col = 'darkgray')     # 添加无信息判别线
  on.exit(par(oldPar))                              # 恢复原始图形参数
}

# ---------------------- 数据读取与预处理 ----------------------

# 读取输入数据文件，注意检查分隔符和文件格式
data <- read.table(inputFile, header = TRUE, sep = ",", check.names = FALSE, row.names = 1)  # 读取CSV文件

# 判断数据是否为空，若为空则报错
if (nrow(data) == 0) {
  stop("数据为空，请检查输入文件内容！")
}

# 转置数据，并转换为数据框格式
data <- as.data.frame(data)                      # 转置数据使样本为行，特征为列

# 提取样本分组信息（假设行名格式为“样本_组别”）
group <- gsub("(.*)\\_(.*)", "\\2", row.names(data))  # 提取组别信息

# 将分组信息添加到数据中，并转换为因子类型
data <- cbind(group, data)                          # 合并分组信息
data$group <- factor(data$group, levels = c("Low", "High"))  # 设置因子水平

# ---------------------- 运行 SVM-RFE 并获取结果 ----------------------

# 执行SVM-RFE算法进行特征选择，参数：多重折数k=10，特征数阈值设为50
svmRFE(data, k = 10, halve.above = 50)              # 调用SVM-RFE函数

# 设置10折交叉验证参数
nfold <- 10                                         # 定义交叉验证折数为10
numSamples <- nrow(data)                            # 样本总数

# 随机生成交叉验证折索引，并分组
folds <- rep(1:nfold, length.out = numSamples)      # 生成折号向量
folds <- sample(folds)                              # 打乱折号顺序
foldsList <- lapply(1:nfold, function(x) which(folds == x))  # 分组存储

# 在每个交叉验证折上运行SVM-RFE，并保存结果到列表中
results <- lapply(foldsList, svmRFE_wrap, data, k = 10, halve.above = 50)  # 计算每个折的特征排序

# 保存重要特征的排序结果到变量
topFeatures <- WriteFeatures(results, data, save = FALSE)  # 获取特征排序数据
write.table(topFeatures, file = "feature_svm.txt", sep = "\t", quote = FALSE, row.names = FALSE)  # 写入文件

# ---------------------- 泛化误差验证与进度条显示 ----------------------

# 对前30个特征进行泛化误差验证，使用进度条展示进度和剩余时间估计
progressBar <- txtProgressBar(min = 1, max = 30, style = 3)  # 初始化进度条
featSweep <- lapply(1:30, function(i) {
  res <- FeatSweep_wrap_progress(i, results, data)  # 调用泛化误差验证函数
  setTxtProgressBar(progressBar, i)                 # 更新进度条
  return(res)                                       # 返回当前结果
})
close(progressBar)                                  # 关闭进度条

# 计算数据中最小的分布比例，作为无信息判别线
no.info <- min(prop.table(table(data[, 1])))         # 计算无信息错误率

# 计算每个特征数量对应的平均泛化错误率
errors <- sapply(featSweep, function(x) ifelse(is.null(x), NA, x$error))  # 计算平均错误率

# ---------------------- 绘图输出 ----------------------

# 绘制泛化错误率曲线图，并保存为PDF文件
pdf(file = "errors.pdf", width = 5, height = 5)      # 打开PDF设备
PlotErrors(errors, no.info = no.info)                 # 调用绘图函数绘制错误率图
dev.off()                                           # 关闭PDF设备

# 绘制交叉验证准确率曲线图（准确率 = 1 - 错误率），保存为PDF文件
pdf(file = "accuracy.pdf", width = 5, height = 5)      # 打开PDF设备
PlotAccuracy(1 - errors, no.info = no.info)           # 调用绘图函数绘制准确率图
dev.off()                                           # 关闭PDF设备

# 将错误率和准确率图合并显示，并保存为PDF文件
pdf(file = "combined_plots.pdf", width = 10, height = 5)  # 打开PDF设备，设置多图布局
par(mfrow = c(1, 2))                                # 设置两图并排显示
PlotErrors(errors, no.info = no.info)               # 绘制错误率图
PlotAccuracy(1 - errors, no.info = no.info)         # 绘制准确率图
dev.off()                                           # 关闭PDF设备

# ---------------------- 最优特征选择与写入文件 ----------------------

# 根据错误率最小的特征数量选择最优特征
optimalFeatureCount <- which.min(errors)            # 获取错误率最小时对应的特征数
featureGenes <- topFeatures[1:optimalFeatureCount, 1, drop = FALSE]  # 选择最优特征

# 将最优特征写入文本文件，不含列名和行号
write.table(featureGenes, file = "SVM-RFE.gene.txt", sep = "\t",
            quote = FALSE, row.names = FALSE, col.names = FALSE)  # 写入最优特征文件
write.csv(featureGenes, "SVM_Top20_Genes.csv", row.names=F)

# 输出全部步骤完成提示
cat("所有步骤执行完毕，结果文件已保存！\n")   # 提示用户运行完毕




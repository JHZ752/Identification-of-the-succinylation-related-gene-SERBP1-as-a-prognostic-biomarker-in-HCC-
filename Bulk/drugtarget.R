# 需求二：根据PRISM和CTRP2.0药物敏感性AUC值数据、以及CCLE表达谱数据，预测TCGA亚组潜在性治疗药物。
# 我们之前众筹的FigureYa105GDSC也用到了pRRophetic。不同于FigureYa105GDSC，这个数据是药物敏感性AUC值，以及药物的范围更加广泛。里面提到一个算法ISOpureR，通过解卷积消除肿瘤样本中掺杂的正常样本，提纯肿瘤表达矩阵，感觉也还不错。
# 出自<https://academic.oup.com/bib/advance-article/doi/10.1093/bib/bbaa164/5891146>
#   
#   Figure 5. Identification of candidate agents with higher drug sensitivity in high-PPS score patients. 
# (A) A venn diagram for summarizing included compounds from CTRP and PRISM datasets (see also Table S12). 
# (B) Volcano plot of differential expression between bulk HCC samples and hepatoma cell lines (Wilcoxon rank-sum test: adjust P < 0.05, and log2FC > 1). Stroma markers are highlighted in deep colour (see also Table S13).
# (C) Volcano plot of differential expression between purified HCC samples and hepatoma cell lines (Wilcoxon rank-sum test: adjust P < 0.05, and log2FC > 1). Stroma markers are highlighted in deep color (see also Table S13).
# (D) Comparison of estimated sorafenib’s sensitivity (logAUC) between PI3K-MTOR altered and unaltered groups. 
# (E) Schematic outlining the **strategy to identify agents** with **higher drug sensitivity in high PPS score patients**. 
# (F) The results of Spearman’s correlation analysis and differential drug response analysis of six **CTRP-derived compounds**. 
# (G) The results of Spearman’s correlation analysis and differential drug response analysis of six **PRISM-derived compounds**. 
# Note that lower values on the y-axis of boxplots imply greater drug sensitivity.
# 
# **涉及到的几个概念：**
#   
#   - PPS：prognosis-associated signature (PPS), which had superior ability to predict **survival in TP53-mutant patients** compared with previously established population-based signatures. Further, three therapeutic targets (CANT1, CBFB and PKM) and two agents (irinotecan and YM-155) were identified for those high-risk patients, holding the potential to improve current population-based therapeutic strategies in HCC.
# 
# - 两个药物敏感性数据库：
# - The [CTRP2.0](https://portals.broadinstitute.org/ctrp.v2.1/) contains the sensitivity data for **481 compounds over 835 CCLs**
#   - the [PRISM](https://www.theprismlab.org) contains the sensitivity data for **1448 compounds over 482 CCLs**. 
# - Both two datasets provide the **area under the dose–response curve (area under the curve—AUC)** values as a **measure of drug sensitivity**, and lower AUC values indicate **increased sensitivity to treatment**.
# 
# - CCLE和KNN：
# - Expression profile data and somatic mutation data of human cancer cell lines (CCLs) were obtained from the Broad Institute-**Cancer Cell Line Encyclopedia (CCLE)** project (https://portals.broadinstitute.org/ccle/)
# - **K-nearest neighbor (k-NN)** imputation was applied to impute the missing AUC values. Before imputation, compounds with more than 20% of missing data were excluded. 
# - Because the CCLs in both datasets were obtained from the CCLE project, molecular data in **CCLE were thus used for subsequent CTRP and PRISM analyses.**
#   
#   # 应用场景
#   
# 筛选对癌症亚组可能有效的化合物/药物，例文用了多种方式相互佐证。
# 
# - 用PRISM和CTRP 发现了12个 candidate compounds identified showed a higher drug sensitivity in PPS score-high patients
# - **above analyses alone could not support** the conclusion that these compounds had therapeutic effect in HCC. Therefore, **multiple- perspective analyses** were subsequently conducted to investigate the therapeutic potential of these compounds in HCC. 
# - We first used the **CMap analysis** to find compounds of which gene expression patterns were oppositional to the HCC-specific expression patterns (i.e. gene expression increased in tumor tissues but decreased by treatment of certain compounds).
# - Secondly, fold-change differences of the **expression levels (including mRNA- and protein-level) of candidates’ drug targets** between tumor and normal tissue were calculated, and a higher fold change value indicated a greater potential of candidate agent for HCC treatment. 
# - Thirdly, a comprehensive **literature search** was performed in PubMed (https://www.ncbi.nlm.nih. gov/pubmed/) to find out the experimental and clinical evidence of candidate compounds in treating HCC. 
# 
# 其中CMap analysis及画图可参考FigureYa213customizeHeatmap
# 
# 下面带你实现第一种方法：利用细胞系表达谱（CCLE）及药敏结果（PRISM和CTRP），预测癌症样本的药敏结果。
# 
# > 使用本代码或分析思路请引用例文：
# 
# Chen Yang, Xiaowen Huang, Yan Li, Junfei Chen, Yuanyuan Lv, Shixue Dai, Prognosis and personalized treatment prediction in TP53-mutant hepatocellular carcinoma: an in silico strategy towards precision oncology, Briefings in Bioinformatics, bbaa164, https://doi.org/10.1093/bib/bbaa164
# 
# # # 环境设置
# options("repos"=c(CRAN="https://mirrors.tuna.tsinghua.edu.cn/CRAN/"))
# options(BioC_mirror="https://mirrors.tuna.tsinghua.edu.cn/bioconductor")
# 
# ###2.安装R包
# if(!requireNamespace("car",quietly = TRUE)) install.packages("car",update = F,ask = F)
# if(!requireNamespace("ridge",quietly = TRUE)) install.packages("ridge",update = F,ask = F)
# if(!requireNamespace("preprocessCore",quietly = TRUE)) BiocManager::install("preprocessCore",update = F,ask = F)
# if(!requireNamespace("genefilter",quietly = TRUE)) BiocManager::install("genefilter",update = F,ask = F)
# if(!requireNamespace("sva",quietly = TRUE)) BiocManager::install("sva",update = F,ask = F)
# 
# #！！！！需要安装修改后的pRRophetic，不然会出现Error in if (class(testExprData) != "matrix")
# install.packages("D:/桌面/212 FigureYa212drugTarget/pRRophetic/resource/pRRophetic_Guozi", repos = NULL,type = "source")

# # 输入文件
# 
# 文件较大，已上传至微云，请点击链接下载<https://share.weiyun.com/c9oY6n0T>
#   
# LIHC.TPM.txt，基因表达矩阵。计算PPS得分和药敏预测，都基于这个表达矩阵。实际应用时把这个表达矩阵替换成你自己的数据。
# 
# data_mutations_mskcc.txt，maf突变数据，用于提取癌症亚型，例文提取的是TP53-mutant patients。
# 
# 以下文件通用，使用时请引用原文。
# - 17gene.txt，用于计算PPS得分。17-gene set in the model with the largest C-index value was considered as PPS。出自原文Table S3，
# - CTRP_AUC_raw.txt，用于制作CTRP AUC矩阵，原始数据来自Correlating chemical sensitivity and basal gene expression reveals mechanism of action，2016 Nature Chemical Biology，Supplementary Data Set 1 2 
# - CTRP_ccl_anno.txt，CTRP_cpd_anno.txt，分别出自Supplementary Data Set 1，Supplementary Data Set 2
# - PRISM_AUC.txt，数据来自https://depmap.org/portal/download/ Drug sensitivity AUC (PRISM Repurposing Secondary Screen) 19Q4
# - CCLE_RNAseq_rsem_genes_tpm_20180929.txt，细胞系表达谱，作为药敏预测时的训练集。出自<https://portals.broadinstitute.org/ccle/data>.





#加载包
library(tidyverse) # 用于读取MAF文件
library(ISOpureR) # 用于纯化表达谱
library(impute) # 用于KNN填补药敏数据
library(pRRophetic) # 用于药敏预测
library(SimDesign) # 用于禁止药敏预测过程输出的信息
library(ggplot2) # 绘图
library(cowplot) # 合并图像

Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor

#自定义函数显示进度
display.progress = function (index, totalN, breakN=20) {
  if ( index %% ceiling(totalN/breakN)  ==0  ) {
    cat(paste(round(index*100/totalN), "% ", sep=""))
  }
}  

# # 1.读取TPM表达谱
# load("LIHC_tumor_tpm.Rdata")
# # # 替换列名末尾的 "A"
# # colnames(exp) <- gsub("A$", "", colnames(exp))
# # # 替换列名中的 "." 为 "-"
# # colnames(exp) <- gsub("\\.", "-", colnames(exp))
# tumoexpr<-as.matrix(exp)
# pure.tumoexpr <- tumoexpr
# 
# # 药敏数据制作及预处理
# # 1.制作CTRP AUC矩阵，保存到CTRP_AUC.txt文件
# auc <- read.table("./source_data/CTRP_AUC_raw.txt",sep = "\t",row.names = NULL,check.names = F,stringsAsFactors = F,header = T)  # Supplementary Data Set 3
# auc$comb <- paste(auc$master_cpd_id,auc$master_ccl_id,sep = "-")
# auc <- apply(auc[,"area_under_curve",drop = F], 2, function(x) tapply(x, INDEX=factor(auc$comb), FUN=max, na.rm=TRUE)) # 重复项取最大AUC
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
# # 保存到文件
# write.table(auc,"./results/CTRP_AUC.txt",sep = "\t",row.names = F,col.names = T,quote = F)
# 
# # 2.加载药敏AUC矩阵并进行数据处理
# ctrp.auc <- read.table("./results/CTRP_AUC.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
# prism.auc <- read.delim("./source_data/PRISM_AUC.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T) # 数据来自https://depmap.org/portal/download/ Drug sensitivity AUC (PRISM Repurposing Secondary Screen) 19Q4
# prism.ccl.anno <- prism.auc[,1:5] # 前5列为细胞系注释信息
# prism.auc <- prism.auc[,-c(1:5)]
# 
# ## a. 移除缺失值大于20%的药物
# ctrp.auc <- ctrp.auc[,apply(ctrp.auc,2,function(x) sum(is.na(x))) < 0.2*nrow(ctrp.auc)]
# prism.auc <- prism.auc[,apply(prism.auc,2,function(x) sum(is.na(x))) < 0.2*nrow(prism.auc)]
# 
# ## b. 移除CTRP数据里源自haematopoietic_and_lymphoid_tissue的细胞系
# rmccl <- paste0("CCL",na.omit(ctrp.ccl.anno[which(ctrp.ccl.anno$ccle_primary_site == "haematopoietic_and_lymphoid_tissue"),"master_ccl_id"]))
# rownames(ctrp.auc) <- paste0("CCL",rownames(ctrp.auc))
# ctrp.auc <- ctrp.auc[setdiff(rownames(ctrp.auc),rmccl),]
# 
# ## c. KNN填补缺失值
# ctrp.auc.knn <- impute.knn(as.matrix(ctrp.auc))$data
# prism.auc.knn <- impute.knn(as.matrix(prism.auc))$data
# 
# ## d. 数据量级修正（与作者沟通得知）
# ctrp.auc.knn <- ctrp.auc.knn/ceiling(max(ctrp.auc.knn)) # 参考Expression Levels of Therapeutic Targets as Indicators of Sensitivity to Targeted Therapeutics (2019, Molecular Cancer Therapeutics)
# prism.auc.knn <- prism.auc.knn/ceiling(max(prism.auc.knn))
# 
# 
# # 药敏预测
# # 加载CCLE细胞系的表达谱，作为训练集
# ccl.expr <- read.table("./source_data/CCLE_RNAseq_rsem_genes_tpm_20180929.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T)
# 
# # 加载基因注释文件，用于基因ID转换
# Ginfo <- read.table("./source_data/overlapTable27.txt",sep = "\t",row.names = 1,check.names = F,stringsAsFactors = F,header = T) # 参考FigureYa34count2FPKMv2制作的基因注释文件
# 
# # 把基因的ensembl ID转换为gene symbol
# ccl.expr <- ccl.expr[,-1]; rownames(ccl.expr) <- sapply(strsplit(rownames(ccl.expr),".",fixed = T),"[",1)
# comgene <- intersect(rownames(ccl.expr),rownames(Ginfo))
# ccl.expr <- ccl.expr[comgene,]
# ccl.expr$gene <- Ginfo[comgene,"genename"]; ccl.expr <- ccl.expr[!duplicated(ccl.expr$gene),]; rownames(ccl.expr) <- ccl.expr$gene; ccl.expr <- ccl.expr[,-ncol(ccl.expr)]
# 
# 
# #下面用pRRophetic包里的calcPhenotype函数，分别基于CTRP和PRISM，估计每个样本的drug response。
# 
# ################################################################################
# ## CTRP
# ################################################################################
# #数据准备
# keepgene <- apply(ccl.expr, 1, mad) > 0.5 # 保留表达值有效的基因
# trainExpr <- log2(ccl.expr[keepgene,] + 1)
# colnames(trainExpr) <- sapply(strsplit(colnames(trainExpr),"_",fixed = T),"[",1) # 重置细胞系名
# trainPtype <- as.data.frame(ctrp.auc.knn)
# ccl.name <- ccl.miss <- c() # 替换细胞系名
# for (i in rownames(trainPtype)) {
#   if(!is.element(gsub("CCL","",i),ctrp.ccl.anno$master_ccl_id)) {
#     cat(i,"\n")
#     ccl.miss <- c(ccl.miss, i) # 没有匹配到的细胞系
#     ccl.name <- c(ccl.name, i) # 插入未匹配的细胞系
#   } else {
#     ccl.name <- c(ccl.name,  ctrp.ccl.anno[which(ctrp.ccl.anno$master_ccl_id == gsub("CCL","",i)),"ccl_name"]) # 插入匹配的细胞系
#   }
# }
# 
# cpd.name <- cpd.miss <- c() # 替换药物名
# for (i in colnames(trainPtype)) {
#   if(!is.element(i,ctrp.cpd.anno$master_cpd_id)) {
#     cat(i,"\n")
#     cpd.miss <- c(cpd.miss, i) # 没有匹配到的药物
#     cpd.name <- c(cpd.name, i) # 插入未匹配的药物
#   } else {
#     cpd.name <- c(cpd.name,  ctrp.cpd.anno[which(ctrp.cpd.anno$master_cpd_id == i),"cpd_name"]) # 插入匹配的药物
#   }
# }
# 
# rownames(trainPtype) <- ccl.name
# trainPtype <- trainPtype[setdiff(rownames(trainPtype),ccl.miss),] # 去除未匹配的细胞系
# colnames(trainPtype) <- cpd.name
# trainPtype <- trainPtype[,setdiff(colnames(trainPtype),cpd.miss)] # 去除未匹配的药物
# comccl <- intersect(rownames(trainPtype),colnames(trainExpr)) # 提取有表达且有药敏的细胞系
# trainExpr <- trainExpr[,comccl]
# trainPtype <- trainPtype[comccl,]
# 
# # 测试集   #这里需要读取表达谱数据
# keepgene <- apply(pure.tumoexpr, 1, mad) > 0.5 # 纯化的测试集取表达稳定的基因
# testExpr <- log2(pure.tumoexpr[keepgene,] + 1) # 表达谱对数化
# # 取训练集和测试集共有的基因
# comgene <- intersect(rownames(trainExpr),rownames(testExpr))
# trainExpr <- as.matrix(trainExpr[comgene,])
# testExpr <- testExpr[comgene,]
# 
# #岭回归预测药物敏感性
# outTab <- NULL
# # 循环很慢，请耐心
# for (i in 1:ncol(trainPtype)) {
#   display.progress(index = i,totalN = ncol(trainPtype))
#   d <- colnames(trainPtype)[i]
#   tmp <- log2(as.vector(trainPtype[,d]) + 0.00001) # 由于CTRP的AUC可能有0值，因此加一个较小的数值防止报错
# # 岭回归预测药物敏感性
#   ptypeOut <- quiet(calcPhenotype(trainingExprData = trainExpr,
#                                   trainingPtype = tmp,
#                                   testExprData = testExpr,
#                                   powerTransformPhenotype = F,
#                                   selection = 1))
#   ptypeOut <- 2^ptypeOut - 0.00001 # 反对数
#   outTab <- rbind.data.frame(outTab,ptypeOut)
# }
# dimnames(outTab) <- list(colnames(trainPtype),colnames(testExpr))
# ctrp.pred.auc <- outTab
# saveRDS(ctrp.pred.auc, "./results/ctrp.pred.auc.rds")
# 
# 
# ################################################################################
# ## PRISM
# #数据准备
# keepgene <- apply(ccl.expr, 1, mad) > 0.5
# trainExpr <- log2(ccl.expr[keepgene,] + 1)
# colnames(trainExpr) <- sapply(strsplit(colnames(trainExpr),"_",fixed = T),"[",1)
# trainPtype <- as.data.frame(prism.auc.knn)
# rownames(trainPtype) <- prism.ccl.anno[rownames(trainPtype),"cell_line_display_name"]
# #colnames(trainPtype) <- sapply(strsplit(colnames(trainPtype)," (",fixed = T), "[",1)
# comccl <- intersect(rownames(trainPtype),colnames(trainExpr))
# trainExpr <- trainExpr[,comccl]
# trainPtype <- trainPtype[comccl,]
# # 测试集
# keepgene <- apply(pure.tumoexpr, 1, mad) > 0.5
# testExpr <- log2(pure.tumoexpr[keepgene,] + 1)
# comgene <- intersect(rownames(trainExpr),rownames(testExpr))
# trainExpr <- as.matrix(trainExpr[comgene,])
# testExpr <- testExpr[comgene,]
# #岭回归预测药物敏感性
# outTab <- NULL
# # 循环很慢，请耐心
# for (i in 1:ncol(trainPtype)) {
#   display.progress(index = i,totalN = ncol(trainPtype))
#   d <- colnames(trainPtype)[i]
#   tmp <- log2(as.vector(trainPtype[,d]) + 0.00001) # 由于PRISM的AUC可能有0值，因此加一个较小的数值防止报错
#   ptypeOut <- quiet(calcPhenotype(trainingExprData = trainExpr,
#                                   trainingPtype = tmp,
#                                   testExprData = testExpr,
#                                   powerTransformPhenotype = F,
#                                   selection = 1))
#   ptypeOut <- 2^ptypeOut - 0.00001 # 反对数
#   outTab <- rbind.data.frame(outTab,ptypeOut)
# }
# dimnames(outTab) <- list(colnames(trainPtype),colnames(testExpr))
# prism.pred.auc <- outTab
# saveRDS(prism.pred.auc, "./results/prism.pred.auc.rds")




#加载包
library(tidyverse) # 用于读取MAF文件
library(ISOpureR) # 用于纯化表达谱
library(impute) # 用于KNN填补药敏数据
library(pRRophetic) # 用于药敏预测
library(SimDesign) # 用于禁止药敏预测过程输出的信息
library(ggplot2) # 绘图
library(cowplot) # 合并图像

Sys.setenv(LANGUAGE = "en") #显示英文报错信息
options(stringsAsFactors = FALSE) #禁止chr转成factor

#自定义函数显示进度
display.progress = function (index, totalN, breakN=20) {
  if ( index %% ceiling(totalN/breakN)  ==0  ) {
    cat(paste(round(index*100/totalN), "% ", sep=""))
  }
}  
#读取上面已经跑完的药敏数据
ctrp.pred.auc<-readRDS("./results/ctrp.pred.auc.rds")
colnames(ctrp.pred.auc) <- gsub("-01$", "", colnames(ctrp.pred.auc))
prism.pred.auc<-readRDS("./results/prism.pred.auc.rds")
colnames(prism.pred.auc) <- gsub("-01$", "", colnames(prism.pred.auc))

#############################################################################
#读取风险评分数据
#############################################################################
score<-read.table("risk.train.txt",header = T,row.names = 1)
# 替换列名末尾的 "A"

# 对 riskScore 进行 0-1 标准化
score$riskScore<-score$riskScore
score$riskScore_scaled <- (score$riskScore - min(score$riskScore)) / (max(score$riskScore) - min(score$riskScore))
score$riskScore<-NULL


sameSample=intersect(colnames(ctrp.pred.auc), row.names(score))
ctrp.pred.auc=ctrp.pred.auc[,sameSample,drop=F]
score=score[sameSample,,drop=F]

sameSample=intersect(colnames(prism.pred.auc), row.names(score))
prism.pred.auc=prism.pred.auc[,sameSample,drop=F]
score=score[sameSample,,drop=F]

# 确定潜在药物靶标
#quantile()计算 的分位数（百分位数）。score$riskScore
#probs = seq(0, 1, 0.1)生成一个从 0 到 1 的概率序列，步长为 0.1，表示十分位数。
#[10]提取第 90 个百分位数值（上十分位数）。
top.pps <- score[score$riskScore_scaled >= quantile(score$riskScore_scaled,probs = seq(0,1,0.1))[10],] # 定义上十分位的样本
bot.pps <- score[score$riskScore_scaled <= quantile(score$riskScore_scaled,probs = seq(0,1,0.1))[2],] # 定义下十分位的样本



## 对每个平台的全部可检验药物计算 P 值，再分别做 BH 校正。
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

# 保留原先用于展示药物的 log2FC 与 rho 阈值。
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

## 1. 左侧相关性图。点大小使用 BH 校正 P 值。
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

## 2. 右侧 AUC 箱线图。星号使用全药物 BH 校正后的组间 P 值。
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

## 3. 合并图像。
drug_plot <- plot_grid(p1, p3, p2, p4, ncol = 2, rel_widths = c(2, 2))
pdf_device <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
ggsave(filename = "drug target.pdf", plot = drug_plot, width = 10, height = 10, device = pdf_device)

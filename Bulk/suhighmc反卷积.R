


#引用包
library(reshape2)
library(ggpubr)
library(limma)
library(GSEABase)
library(GSVA)
library(stringr)
library(tidyr)
library(rstatix)
library(ggprism)

# 读取差异基因文件
deg <- read.csv("SUhighmc_vs_SUlowmc_pseudobulk_protein_coding_sig.csv", stringsAsFactors = FALSE, check.names = FALSE)

# 提取基因名，去重，去除空值
genes <- unique(na.omit(deg$))

# 构造 GMT 这一行
gene_set_name <- "Suhighmc"
description <- "NA"

gmt_line <- c(gene_set_name, description, genes)

# 写出 GMT 文件
write.table(
  t(gmt_line),
  file = "Suhighmc.gmt",
  sep = "\t",
  quote = FALSE,
  row.names = FALSE,
  col.names = FALSE
)

gmtFile="Suhighmc.gmt"               #自定义基因集文件
#读取基因集文件
expressionSets=getGmt(gmtFile)


#读取表达输入文件,并对输入文件整理
load('lihc_tumor_tpm.Rdata')  
data<- as.matrix(lihc_tumor)

#ssGSEA分析
ssgseaScore=gsva(data, 
                 expressionSets, 
                 method='ssgsea', 
                 kcdf='Gaussian', 
                 abs.ranking=TRUE)
#对ssGSEA打分进行矫正
normalize=function(x){
  return((x-min(x))/(max(x)-min(x)))}
ssgseaScore=normalize(ssgseaScore)
#输出ssGSEA打分结果
ssgseaOut=rbind(id=colnames(ssgseaScore), ssgseaScore)
write.table(ssgseaOut,file="ssGSEA.result.txt",sep="\t",quote=F,col.names=F)

result<-as.data.frame(t(ssgseaOut))

result$expression<-result$Suhighmc

# 分组处理
group_list <- ifelse(as.numeric(str_sub(rownames(result), 14, 15)) < 10, 'Tumor', 'Normal')
group_list <- factor(group_list, levels = c("Normal", "Tumor"))
group_list

# 创建数据框
dt <- data.frame(
  expression = result[, "expression"],
  group = group_list,
  row.names = rownames(result)
)

dt$expression <- as.numeric(dt$expression)
dt$group <- factor(dt$group,levels = c("Normal","Tumor"))
data=dt[dt$group=="Tumor",1,drop=F]
write.csv(data,"MCDRscore.csv")

row.names(data) <- gsub("A$", "", row.names(data))
data$ID<-NULL

library(limma)
library(survival)
library(survminer)

cli=read.table("TCGA_LIHC_OS.txt", header=T, sep="\t", check.names=F, row.names=1)
colnames(cli)
cli$OS.time=cli$OS.time/365

#数据合并并输出结果
sameSample=intersect(row.names(data), row.names(cli))
data=data[sameSample,,drop=F]
cli=cli[sameSample,,drop=F]
rt=cbind(cli, data)

################################################################################
#根据目标基因表达量对样品进行分组绘制生存曲线
################################################################################
Type=ifelse(rt[,"expression"]>median(rt[,"expression"]), "High", "Low")
rt=cbind(as.data.frame(rt), Type)

rt=rt[, c("OS.time", "OS", "expression", "Type")]

# 确保 rt 里的 Type 是字符型
rt$Type <- as.character(rt$Type)
# 先按样本名对齐 exp 和 rt
exp<-lihc_tumor
colnames(exp) <- gsub("A$", "", colnames(exp))
common_id <- intersect(colnames(exp), rownames(rt))
exp2 <- exp[,common_id , drop = FALSE]
rt2  <- rt[common_id, , drop = FALSE]

# 生成新的行名：X111_High 这种格式
new_rownames <- paste0(rownames(rt2), "_", rt2$Type)
# 修改 exp 的行名
colnames(exp2) <- new_rownames
save(exp2,file = "LIHC_tumor_HL.Rdata")

# 确保 rt 里的 Type 是字符型
rt$Type <- as.character(rt$Type)
# 先按样本名对齐 exp 和 rt
common_id <- intersect(rownames(cli), rownames(rt))
exp2 <- cli[common_id, , drop = FALSE]
rt2  <- rt[common_id, , drop = FALSE]
# 生成新的行名：X111_High 这种格式
new_rownames <- paste0(rownames(rt2), "_", rt2$Type)
# 修改 cli 的行名
rownames(cli) <- new_rownames
cli=rbind(id=colnames(cli), cli)
write.table(cli,file="time_new.txt",sep="\t",quote=F,col.names=F)




# 确保OS.time和OS是数值型
rt$OS.time <- as.numeric(rt$OS.time)
rt$OS <- as.numeric(rt$OS)

#比较高低表达组之间的生存差异，得到显著性的p值
diff=survdiff(Surv(OS.time, OS) ~ Type, data=rt)  #这一步需要根据提取的数据进行修改
pValue=1-pchisq(diff$chisq, df=1)
# 格式化p值
if(pValue < 0.001) {
  pValue_text <- "p < 0.001"
} else {
  pValue_text <- paste0("p = ", sprintf("%.3f", pValue))
}
# 拟合生存曲线
fit <- survfit(Surv(OS.time, OS) ~ Type, data = rt)
print(surv_median(fit))

pdf(file="OSsurvival.pdf",onefile = FALSE,width = 4,height =5.5)      
#绘制生存曲线
p1=ggsurvplot(fit, 
              data=rt,
              conf.int = TRUE,
              pval = TRUE,
              pval.size = 6,
              surv.median.line = "hv",
              legend.title = "MCDR Epi",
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


################################################################################
# 使用最佳截断值分组绘制OS生存曲线（保留上方原有中位数分组结果）
################################################################################
# surv_cutpoint通过最大选择秩统计量确定最佳截断值；minprop避免分组样本过少
os_cut <- surv_cutpoint(
  rt,
  time = "OS.time",
  event = "OS",
  variables = "expression",
  minprop = 0.1
)
os_best_cutoff <- os_cut$cutpoint["expression", "cutpoint"]
write.table(
  data.frame(endpoint = "OS", cutoff = os_best_cutoff),
  file = "OS_best_cutoff.txt",
  sep = "\t", quote = FALSE, row.names = FALSE
)

rt_os_best <- rt
rt_os_best$Type <- ifelse(rt_os_best$expression > os_best_cutoff, "High", "Low")
rt_os_best$Type <- factor(rt_os_best$Type, levels = c("High", "Low"))
fit_os_best <- survfit(Surv(OS.time, OS) ~ Type, data = rt_os_best)
print(surv_median(fit_os_best))

pdf(file = "OSsurvival_best_cutoff.pdf", onefile = FALSE, width = 4, height = 5.5)
p1_os_best <- ggsurvplot(
  fit_os_best,
  data = rt_os_best,
  conf.int = TRUE,
  pval = TRUE,
  pval.size = 6,
  surv.median.line = "hv",
  legend.title = "MCDR Epi",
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
  ggtheme = theme_classic(base_size = 14) +
    theme(
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.line = element_blank()
    ),
  tables.theme = theme_bw(base_size = 14)
)
print(p1_os_best)
dev.off()


################################################################################
#提取无病生存期  Disease Free Survival
################################################################################
data<-read.csv("MCDRscore.csv",row.names = 1)
#表达谱的行名整理，要和cli的行名一致才能合并
library(dplyr)
data <- data %>%
  mutate(ID = rownames(data)) %>%
  select(ID, everything())
data <- data[grep("-01A$", data[, 1]), ]
row.names(data)<-data$ID
row.names(data) <- gsub("A$", "", row.names(data))
data$ID<-NULL

#读取生存数据文件
cli=read.table("TCGA_LIHC_OS.txt", header=T, sep="\t", check.names=F, row.names=1)
colnames(cli)
#提取复发生存数据
cli<-cli[,c("DFI","DFI.time")]
cli <- na.omit(cli)
cli$DFI.time=cli$DFI.time/365
#数据合并并输出结果
sameSample=intersect(row.names(data), row.names(cli))
data=data[sameSample,,drop=F]
cli=cli[sameSample,,drop=F]
rt=cbind(cli, data)

Type=ifelse(rt[,"expression"]>median(rt[,"expression"]), "High", "Low")
rt=cbind(as.data.frame(rt), Type)

rt=rt[, c("DFI","DFI.time", "expression", "Type")]

rt$DFI.time <- as.numeric(rt$DFI.time)
rt$DFI <- as.numeric(rt$DFI)

#比较高低表达组之间的生存差异，得到显著性的p值
diff=survdiff(Surv(DFI.time, DFI) ~ Type, data=rt)  #这一步需要根据提取的数据进行修改
pValue=1-pchisq(diff$chisq, df=1)
if(pValue<0.001){
  pValue="p<0.001"
}else{
  pValue=paste0("p=", sprintf("%.03f",pValue))
}
fit <- survfit(Surv(DFI.time, DFI) ~ Type, data = rt)
#print(surv_median(fit))

pdf(file="DFSsurvival.pdf",onefile = FALSE,width = 4,height =5.5)   
#绘制生存曲线
p1=ggsurvplot(fit, 
              data=rt,
              conf.int = TRUE,
              pval = TRUE,
              pval.size = 6,
              surv.median.line = "hv",
              legend.title = "MCDR Epi",
              legend.labs = c("High", "Low"),
              xlab = "Time (years)",
              ylab = "Disease Free Survival",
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

#输出生存曲线(file=paste0(expression, ".surv.pdf"), width=5.5, height=5, onefile=FALSE)
print(p1)
dev.off()


################################################################################
# 使用最佳截断值分组绘制DFS生存曲线（保留上方原有中位数分组结果）
################################################################################
dfs_cut <- surv_cutpoint(
  rt,
  time = "DFI.time",
  event = "DFI",
  variables = "expression",
  minprop = 0.1
)
dfs_best_cutoff <- dfs_cut$cutpoint["expression", "cutpoint"]
write.table(
  data.frame(endpoint = "DFS", cutoff = dfs_best_cutoff),
  file = "DFS_best_cutoff.txt",
  sep = "\t", quote = FALSE, row.names = FALSE
)

rt_dfs_best <- rt
rt_dfs_best$Type <- ifelse(rt_dfs_best$expression > dfs_best_cutoff, "High", "Low")
rt_dfs_best$Type <- factor(rt_dfs_best$Type, levels = c("High", "Low"))
fit_dfs_best <- survfit(Surv(DFI.time, DFI) ~ Type, data = rt_dfs_best)
print(surv_median(fit_dfs_best))

pdf(file = "DFSsurvival_best_cutoff.pdf", onefile = FALSE, width = 4, height = 5.5)
p1_dfs_best <- ggsurvplot(
  fit_dfs_best,
  data = rt_dfs_best,
  conf.int = TRUE,
  pval = TRUE,
  pval.size = 6,
  surv.median.line = "hv",
  legend.title = "MCDR Epi",
  legend.labs = c("High", "Low"),
  xlab = "Time (years)",
  ylab = "Disease Free Survival",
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
  ggtheme = theme_classic(base_size = 14) +
    theme(
      panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
      axis.line = element_blank()
    ),
  tables.theme = theme_bw(base_size = 14)
)
print(p1_dfs_best)
dev.off()

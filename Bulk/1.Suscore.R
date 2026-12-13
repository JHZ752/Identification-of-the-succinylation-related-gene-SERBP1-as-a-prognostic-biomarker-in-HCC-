library(readxl)

# ---------- 1. 生成 GMT ----------
# mcd <- read_xlsx("Succinylation.xlsx", sheet = 1)
mcd <- read.csv(
  "sig_gene.csv",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

genes <- unique(toupper(trimws(mcd$gene)))
genes <- genes[!is.na(genes) & genes != ""]

gmt_line <- paste(
  c(
    "Succinylation",
    genes
  ),
  collapse = "\t"
)

writeLines(
  gmt_line,
  "Succinylation.gmt",
  useBytes = TRUE
)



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

gmtFile="Succinylation.gmt"               #自定义基因集文件

#读取表达输入文件,并对输入文件整理
load("lihc_NT_tpm.Rdata")
rt<-exp_lihc
rt=as.matrix(rt)
exp=rt[,1:ncol(rt)]
dimnames=list(rownames(exp),colnames(exp))
data=matrix(as.numeric(as.matrix(exp)),nrow=nrow(exp),dimnames=dimnames)
data=avereps(data)

#读取基因集文件
expressionSets=getGmt(gmtFile)

#ssGSEA分析
ssgseaScore=gsva(data, 
                 expressionSets, 
                 method='ssgsea', 
                 kcdf='Gaussian', 
                 abs.ranking=TRUE)
#对ssGSEA打分进行矫正
Normalize=function(x){
  return((x-min(x))/(max(x)-min(x)))}
ssgseaScore=Normalize(ssgseaScore)
#输出ssGSEA打分结果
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

# 分组处理
group_list <- ifelse(as.numeric(str_sub(rownames(result), 14, 15)) < 10, 'Tumor', 'Normal')
group_list <- factor(group_list, levels = c("Normal", "Tumor"))
group_list

# 创建数据框  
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
###定义绘图函数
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

# 建议先统一分组顺序
dt$group <- factor(dt$group, levels = c("Normal", "Tumor"))

# 组图专用主题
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
  # 小提琴图
  geom_flat_violin(
    position = position_nudge(x = 0.1, y = 0),
    trim = TRUE,
    alpha = 0.5,
    colour = NA
  ) +
  # 散点图
  geom_point(
    aes(x = .55, y = expression, colour = group),
    position = position_jitter(width = 0.05),
    size = 1.8,
    alpha = 0.7,
    shape = 16
  ) +
  # 箱线图
  geom_boxplot(
    width = 0.12,
    outlier.shape = NA,
    alpha = 0.6,
    colour = "black",
    linewidth = 0.6
  ) +
  # 显著性
  geom_signif(
    comparisons = list(c("Normal", "Tumor")),
    map_signif_level = TRUE,
    test = "wilcox.test",
    textsize = 5,
    size = 0.6,
    tip_length = 0.01
  ) +
  # 配色
  scale_colour_manual(values = c("Normal" = "#0072b5", "Tumor" = "#bc3c29")) +
  scale_fill_manual(values = c("Normal" = "#0072b5", "Tumor" = "#bc3c29")) +
  # 坐标轴范围留白，避免显著性和边框挤压
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  # 标题和y轴标题
  labs(
    title = "",
    y = "Succinylation\n(ssGSEA Score)"
  ) +
  theme_pub +
  coord_cartesian(clip = "off")
P1
library(ggview)
P1+canvas(width=7,height=8)
ggsave(filename = "Succinylation_NT.pdf",plot = P1,width = 7,height = 8)
dev.off()




#Wilcoxon检验
test_up <- wilcox.test(expression ~ group, data = dt)
p_up <- test_up$p.value
#格式化p值显示
format_p_value <- function(p) {
  if (p < 0.0001) {
    return("< 0.0001")
  } else {
    return(paste0("= ", format.pval(p, digits = 4, eps = 0.0001)))
  }
}
#设置星号标注
signif_label <- ifelse(p_up < 0.001, "***",
                       ifelse(p_up < 0.01, "**",
                              ifelse(p_up < 0.05, "*", "ns")))

p_box <- ggplot(dt, aes(x = group, y = expression, fill = group)) +
  # 箱线图（去掉outlier，避免和jitter重复）
  geom_boxplot(
    width = 0.5,
    outlier.shape = NA,
    alpha = 0.85,
    color = "black",
    linewidth = 0.6
  ) +
  # 数据点（主信息来源）
  geom_jitter(
    aes(color = group),
    width = 0.12,
    size = 1.8,
    alpha = 0.6
  ) +
  # 颜色
  scale_fill_manual(values = c(Normal = "#0072b5", Tumor = "#bc3c29")) +
  scale_color_manual(values = c(Normal = "#0072b5", Tumor = "#bc3c29")) +
  
  # Y轴留白（关键，避免显著性挤边）
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
  # 主题（核心升级）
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
    y = "Succinylation\n(ssGSEA Score)"
  ) +
  # 显著性标注（更稳写法）
  geom_signif(
    comparisons = list(c("Normal", "Tumor")),
    annotations = signif_label,
    textsize = 5,
    y_position = max(dt$expression) * 1.12,  # 留更多空间
    tip_length = 0.01,
    size = 0.6
  ) +
  # 防止裁剪
  coord_cartesian(clip = "off")
p_box
ggsave(filename = "Succinylation_NT_box.pdf",plot = p_box,width = 8,height = 8,
  units = "cm",
  device = cairo_pdf
)
dev.off()


#引用包
library(limma)
library(ggpubr)

#读取表达输入文件
rt=dt
geneName=colnames(rt)[1]

#提取配对样品的数据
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

# 转换为长格式（用于绘制点）
data_long <- data %>%
  pivot_longer(
    cols = c(Normal, Tumor),
    names_to = "Condition",
    values_to = "Expression"
  )

# 生成配对连线数据（宽格式，用于geom_segment）
data_wide <- data %>%
  mutate(PairID = row_number())  # 添加配对ID列

library(ggplot2)
library(ggpubr)

# 绘图代码
paired_plot <- ggplot(data_long, aes(x = Condition, y = Expression)) +
  # 绘制散点（颜色按分组）
  geom_point(
    aes(color = Condition),
    size = 3,
    alpha = 0.8
  ) +
  # 绘制配对连线（黑色虚线）
  geom_line(
    aes(group = SampleID),  # 关键：按样本ID分组连线
    color = "black",        # 线条颜色（与图片一致）
    #linetype = "dashed",    # 虚线样式
    linewidth = 0.5         # 线条粗细
  ) +
  # 添加统计显著性（****）
  stat_compare_means(
    paired = TRUE,
    method = "t.test",
    comparisons = list(c("Normal", "Tumor")),
    label = "p.signif",
    label.x = 1.5,
    label.y = max(data_long$Expression) * 1.10,  # 顶部位置
    symnum.args = list(
      cutpoints = c(0, 0.0001, 0.001, 0.01, 0.05, 1),
      symbols = c("****", "***", "**", "*", "ns")
    ),
    size = 6 #星号大小
  ) +
  # 颜色与主题设置
  scale_color_manual(values = c("Normal" = "#377EB8", "Tumor" = "#E41A1C")) +
  #scale_y_continuous(limits = c(0, 1.2), breaks = seq(0, 1.2, 0.3)) +  # 纵轴范围与刻度
  labs(x = "", y = "Succinylation score") +
  theme_classic(base_size = 16) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 16, color = "black"),
    axis.text.y = element_text(size = 16, color = "black"),
    axis.title.y = element_text(face = "bold", margin = margin(r = 10))
  )

# 显示图形
print(paired_plot)
library(ggview)
paired_plot+canvas(width = 5, height = 5.5)
# 保存为PDF/PNG
ggsave("Succinylation_paired_plot.pdf", width = 5, height = 5.5, dpi = 300)
dev.off()




#绘制生存曲线
#删掉正常样品
data=dt[dt$group=="Tumor",1,drop=F]
write.csv(data,"Succinylationscore.csv")

data<-read.csv("Succinylationscore.csv",header = T,row.names = 1)
#表达谱的行名整理，要和cli的行名一致才能合并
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

#读取生存数据文件
cli=read.table("TCGA_LIHC_OS.txt", header=T, sep="\t", check.names=F, row.names=1)
colnames(cli)

################################################################################
#提取总生存期数据 Overall Survival
################################################################################
cli<-cli[,c("OS","OS.time")]
cli$OS.time=cli$OS.time/365

#数据合并并输出结果
sameSample=intersect(row.names(data), row.names(cli))
sameSample
data=data[sameSample,,drop=F]
cli=cli[sameSample,,drop=F]
rt=cbind(cli, data)

################################################################################
#根据目标基因表达量对样品进行分组绘制生存曲线
################################################################################
Type=ifelse(rt[,"expression"]>median(rt[,"expression"]), "High", "Low")
rt=cbind(as.data.frame(rt), Type)
write.csv(rt,"OS_Group.csv")

rt<-read.csv("OS_Group.csv",header = T,row.names = 1)
rt=rt[, c("OS.time", "OS", "Type")]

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

pdf(file="OSsurvival.pdf",onefile = FALSE,
    width = 4,height =5)      
#绘制生存曲线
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
#  主图边框（和OS统一）
p1$plot <- p1$plot +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )
# 风险表优化
p1$table <- p1$table +
  theme(
    axis.title.x = element_blank(),
    # 去掉坐标轴线和刻度线，避免和边框重叠
    axis.line = element_blank(),
    axis.ticks = element_blank(),
    plot.margin = margin(0.1, 0.3, 0.6, 0.3, "cm"),
    axis.text.x = element_text(size = 12, color = "black"),
    text = element_text(size = 12),
    # 只保留外边框
    panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
    panel.grid = element_blank()
  ) +
  scale_color_manual(values = c("High" = "#E41A1C", "Low" = "#377EB8"))
print(p1)
dev.off()


# 
# library(survival)
# library(survminer)
# rt=cbind(cli, data)
# # ============ 参数设置 ============
# var       <- "expression"          # 目标基因/变量名（对应表达矩阵中的列名）
# # 选择生存分析所需的列（"OS.time"/"OS"需按实际列名核对）
# rt <- rt[, c("OS.time", "OS", var)]
# colnames(rt) <- c("futime", "fustat", "var")
# 
# # 确保数值型
# rt$futime <- as.numeric(rt$futime)
# rt$fustat <- as.numeric(rt$fustat)
# rt$var    <- as.numeric(rt$var)
# 
# # ============ 计算最优cutoff ============
# res.cut <- surv_cutpoint(rt, time = "futime", event = "fustat", variables = "var")
# print(res.cut)          # 查看最优cutoff及对应统计量
# # summary(res.cut)       # 也可用summary查看cutoff数值
# 
# # ============ 按cutoff分组 ============
# res.cat <- surv_categorize(res.cut)
# # surv_categorize默认输出"high"/"low"（小写），统一改为"High"/"Low"，
# # 并固定因子水平顺序，避免图例、配色错位
# res.cat$var <- factor(res.cat$var, levels = c("high", "low"), labels = c("High", "Low"))
# 
# # ============ 生存差异检验 ============
# diff <- survdiff(Surv(futime, fustat) ~ var, data = res.cat)
# pValue <- 1 - pchisq(diff$chisq, df = 1)
# if (pValue < 0.001) {
#   pValue_text <- "p < 0.001"
# } else {
#   pValue_text <- paste0("p = ", sprintf("%.3f", pValue))
# }
# 
# # ============ 拟合生存曲线 ============
# fit <- survfit(Surv(futime, fustat) ~ var, data = res.cat)
# print(surv_median(fit))
# 
# # ============ 绘图 ============
# p1 <- ggsurvplot(
#   fit,
#   data = res.cat,
#   conf.int = FALSE,
#   pval = pValue_text,
#   pval.size = 6,
#   surv.median.line = "hv",
#   legend.title = var,
#   legend.labs = c("High", "Low"),
#   xlab = "Time (years)",
#   ylab = "Survival probability",
#   break.time.by = 2.5,
#   palette = c("#E41A1C", "#377EB8"),
#   risk.table = TRUE,
#   risk.table.title = "",
#   risk.table.col = "strata",
#   risk.table.height = .25
# )
# 
# # 风险表美化（与原代码一致）
# p1$table <- p1$table +
#   theme(
#     axis.title.x = element_blank(),
#     axis.line = element_blank(),
#     axis.ticks = element_blank(),
#     plot.margin = margin(0, 0.3, 1, 0.3, "cm"),
#     axis.text.x = element_text(size = 12, color = "black"),
#     text = element_text(size = 12),
#     panel.border = element_rect(color = "black", fill = NA, linewidth = 1),
#     panel.grid = element_blank()
#   ) +
#   scale_color_manual(values = c("High" = "#E41A1C", "Low" = "#377EB8"))
# 
# print(p1)
# dev.off()





################################################################################
#提取无进展生存期 Progression Free Survival
################################################################################
cli <- read.table("TCGA_LIHC_OS.txt", header=TRUE, sep="\t", check.names=FALSE, row.names=1)
# 提取PFI数据
cli <- cli[, c("PFI", "PFI.time")]
cli$PFI.time <- cli$PFI.time / 365

# 合并数据
sameSample <- intersect(row.names(data), row.names(cli))
data <- data[sameSample, , drop=FALSE]
cli <- cli[sameSample, , drop=FALSE]
rt <- cbind(cli, data)

# 🔴 关键：重新生成分组
Type <- ifelse(rt[, "expression"] > median(rt[, "expression"]), "High", "Low")
rt <- cbind(rt, Type)
write.csv(rt,"PFI_Group.csv")


rt<-read.csv("PFI_Group.csv",header = T,row.names = 1)

# 保留必要列
rt <- rt[, c("PFI.time", "PFI", "Type")]

# 转数值
rt$PFI.time <- as.numeric(rt$PFI.time)
rt$PFI <- as.numeric(rt$PFI)

################################################################################
# 统计检验
################################################################################

diff <- survdiff(Surv(PFI.time, PFI) ~ Type, data = rt)
pValue <- 1 - pchisq(diff$chisq, df = 1)

# 格式化p值
if (pValue < 0.001) {
  pValue_text <- "p < 0.001"
} else {
  pValue_text <- paste0("p = ", sprintf("%.3f", pValue))
}

# 拟合
fit <- survfit(Surv(PFI.time, PFI) ~ Type, data = rt)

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
#  主图边框（和OS统一）
p1$plot <- p1$plot +
  theme(
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )
#  风险表优化（和OS完全一致）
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




#读取TCGA表型数据
load('TCGA_LIHC_clin.Rdata')
data<-read.csv("Succinylationscore.csv",row.names = 1)
#表达谱的行名整理，要和cli的行名一致才能合并
library(dplyr)
row.names(data) <- gsub(".01A$", "", row.names(data))
row.names(data) <- gsub("\\.", "-", row.names(data))
#数据合并并输出结果
sameSample=intersect(row.names(data), row.names(TCGA_clin))
data=data[sameSample,,drop=F]
TCGA_clin=TCGA_clin[sameSample,,drop=F]
rt=cbind(data,TCGA_clin)
rt<-rt[,c("expression","T")]

rt$expression <- as.numeric(rt$expression)

# 设置比较组
rt$Type<-rt$T
group = levels(factor(rt$Type))
rt$Type = factor(rt$Type, levels = group)
comp = combn(group, 2)
my_comparisons = list()
for (i in 1:ncol(comp)) {
  my_comparisons[[i]] <- comp[, i]
}
library(ggpubr)  # 引用包
# 绘制箱型图，去掉散点，完全改变风格
boxplot = ggboxplot(rt, x = "Type", y = "expression", color = "Type", fill = "Type",
                    palette = c("#0072b5", '#3C5588','#F29F80', "#CC333F"),  # 更换配色方案为绿色和橙色
                    add = NULL) +  # 去掉散点
  stat_compare_means(comparisons = my_comparisons, 
                     label = "p.format",  # 显示格式化的 p 值
                     label.x = 1.5) +  # 显示标记的具体位置
  #ggtitle("Gene Expression Comparison") +  # 修改标题
  theme_bw(base_size = 14) +  # 使用黑白主题，简洁清晰
  theme(legend.position = "top",  # 将图例放置在上方
        plot.title = element_text(hjust = 0.5, size = 20, face = "bold"),  # 设置标题居中并加粗
        axis.title = element_text(size = 14),   # 调整坐标轴标签字体大小
        axis.text = element_text(size = 12),    # 调整坐标轴刻度字体大小
        axis.line = element_line(size = 1, color = "black"), # 加粗坐标轴线条
        axis.ticks = element_line(size = 1, color = "black"), # 更粗的坐标轴刻度线条
        panel.grid = element_blank(), # 去除背景网格
        panel.border = element_rect(color = "black", fill = NA, size = 1))  # 增加边框样式
boxplot
# 输出图片
pdf(file = "boxplot.pdf", width = 4, height = 6)  # 调整输出图形的尺寸
print(boxplot)
dev.off()


rt=cbind(data,TCGA_clin)
rt<-rt[,c("expression","Stage")]

rt$expression <- as.numeric(rt$expression)

rt$Stage <- ifelse(rt$Stage %in% c("I", "II"), "I-II",
                    ifelse(rt$Stage %in% c("III", "IV"), "III-IV", NA))
rt$Stage <- factor(rt$Stage,levels = c("I-II","III-IV"))
library(ggplot2)
library(dplyr)
rt <- rt[rt$Stage != "unknow", ]
###定义绘图函数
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
# 计算Kruskal-Wallis检验的p值（适用于多组比较）
kruskal_test <- kruskal.test(expression ~ Stage, data = rt)
p_value <- kruskal_test$p.value
p_value_text <- ifelse(p_value < 0.001, "p < 0.001", 
                       paste0("p = ", format.pval(p_value, digits = 3)))

#ggolot可视化，全部生成在一个图里面，
P1<-ggplot(rt, aes(x = Stage,     #x轴分组
                   y = expression,     #y轴干性得分
                   fill = Stage)) +
  #小提琴图
  geom_flat_violin(aes(fill = Stage),position = position_nudge(x = 0.1, y = 0),
                   trim = TRUE, 
                   alpha = .5, 
                   colour = NA)+
  #散点图
  geom_point(aes(x = .55, 
                 y = expression, 
                 colour = Stage),
             position = position_jitter(width = .05), 
             size = 1, 
             shape = 20)+
  #箱线图
  geom_boxplot(aes(x = Stage, 
                   y = expression, 
                   fill = Stage),
               outlier.shape = NA, 
               alpha = .5, 
               width = .1, 
               colour = "black")+
  #配色
  scale_colour_manual(values =  c("#0072b5", '#3C5588','#F29F80', "#CC333F"))+
  scale_fill_manual(values = c("#0072b5", '#3C5588','#F29F80', "#CC333F"))+
  #主题背景
  theme_classic()+
  # 添加标题和轴标签
  labs(title = paste("Kruskal-Wallis,", p_value_text),
       x = "Stage",
       y = "HCNV activity") +
  #调整字体大小
  theme(axis.title = element_text(size=15),
        axis.title.x = element_blank(),
        axis.text = element_text(size=12))
P1
ggsave(P1,filename="HCNV_Stage.pdf",width=8,height=8)
dev.off()


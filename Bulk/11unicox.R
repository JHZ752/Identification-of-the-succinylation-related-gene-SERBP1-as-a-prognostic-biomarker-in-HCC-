library(survival)      #引用包
############定义独立预后分析函数#############
risk=read.table("risk.train.txt", header=T, sep="\t", check.names=F, row.names=1) 
cli=read.table("clinical.txt", header=T, sep="\t", check.names=F, row.names=1)      #读取临床文件
#数据合并
sameSample=intersect(row.names(cli),row.names(risk))
risk=risk[sameSample,]
cli=cli[sameSample,]
rt=cbind(futime=risk[,1], fustat=risk[,2], cli, Score=risk[,(ncol(risk)-1)])
##单因素独立预后分析
uniTab=data.frame()
  for(i in colnames(rt[,3:ncol(rt)])){
    cox <- coxph(Surv(futime, fustat) ~ rt[,i], data = rt)
    coxSummary = summary(cox)
    uniTab=rbind(uniTab,
                 cbind(id=i,
                       HR=coxSummary$conf.int[,"exp(coef)"],
                       HR.95L=coxSummary$conf.int[,"lower .95"],
                       HR.95H=coxSummary$conf.int[,"upper .95"],
                       pvalue=coxSummary$coefficients[,"Pr(>|z|)"])
    )
  }

write.table(uniTab, file="all.uniCox.txt", sep="\t", row.names=F, quote=F)

####定义森林图##
rt <- read.table(
  "all.uniCox.txt",
  header = TRUE,
  sep = "\t",
  check.names = FALSE,
  row.names = 1
)

gene <- rownames(rt)
hr <- sprintf("%.3f", rt$HR)
hrLow <- sprintf("%.3f", rt$HR.95L)
hrHigh <- sprintf("%.3f", rt$HR.95H)
Hazard.ratio <- paste0(hr, " (", hrLow, "-", hrHigh, ")")
pVal <- ifelse(rt$pvalue < 0.001, "<0.001",
               sprintf("%.3f", rt$pvalue))

n <- nrow(rt)
nRow <- n + 1
ylim <- c(1, nRow)

# 打开PDF设备
pdf(
  file = "univariate_Cox_forest.pdf",
  width = 10,
  height = max(4, 0.45 * nRow),
  onefile = TRUE
)

layout(matrix(c(1, 2), ncol = 2), widths = c(3, 2))

# 左侧文字
xlim <- c(0, 3)
par(mar = c(4, 2, 1.5, 1.5))
plot(1, xlim = xlim, ylim = ylim, type = "n",
     axes = FALSE, xlab = "", ylab = "")

text.cex <- 1.2
text(0, n:1, gene, adj = 0, cex = text.cex)
text(1.4, n:1, pVal, adj = 1, cex = text.cex)
text(1.4, n + 1, "p value", adj = 1,
     cex = text.cex, font = 2)
text(3, n:1, Hazard.ratio, adj = 1, cex = text.cex)
text(3, n + 1, "Hazard ratio (95% CI)", adj = 1,
     cex = text.cex, font = 2)

# 右侧森林图
par(mar = c(4, 1, 1.5, 1), mgp = c(2, 0.5, 0))
xlim <- c(0, max(rt$HR.95H, na.rm = TRUE) * 1.05)

plot(1, xlim = xlim, ylim = ylim, type = "n",
     axes = FALSE, ylab = "", xaxs = "i",
     xlab = "Hazard ratio")

arrows(
  rt$HR.95L, n:1,
  rt$HR.95H, n:1,
  angle = 90,
  code = 3,
  length = 0.03,
  col = "darkblue",
  lwd = 1.5
)

abline(v = 1, col = "black", lty = 2, lwd = 2)
points(rt$HR, n:1, pch = 15, col = "#00468B", cex = 1)
axis(1)

# 保存并关闭PDF
dev.off()


                              #####多因素独立预后分析####
risk=read.table("risk.train.txt", header=T, sep="\t", check.names=F, row.names=1) 
cli=read.table("clinical.txt", header=T, sep="\t", check.names=F, row.names=1)      #读取临床文件
#数据合并
sameSample=intersect(row.names(cli),row.names(risk))
risk=risk[sameSample,]
cli=cli[sameSample,]
rt=cbind(futime=risk[,1], fustat=risk[,2], cli, Score=risk[,(ncol(risk)-1)])
  uniTab=uniTab[(4:5),] #提取unicox中pvalue＜0.05的行
  rt1=rt[,c("futime","fustat",as.vector(uniTab[,"id"]))]
  multiCox=coxph(Surv(futime, fustat) ~ ., data = rt1)
  multiCoxSum=summary(multiCox)
  multiTab=data.frame()
  multiTab=cbind(
    HR=multiCoxSum$conf.int[,"exp(coef)"],
    HR.95L=multiCoxSum$conf.int[,"lower .95"],
    HR.95H=multiCoxSum$conf.int[,"upper .95"],
    pvalue=multiCoxSum$coefficients[,"Pr(>|z|)"])
  multiTab=cbind(id=row.names(multiTab),multiTab)
  write.table(multiTab, file="all_multiCox.txt", sep="\t", row.names=F, quote=F)

############定义森林图函数############
  rt <- read.table(
    "all_multiCox.txt",
    header = TRUE,
    sep = "\t",
    check.names = FALSE,
    row.names = 1
  )
  
  gene <- rownames(rt)
  hr <- sprintf("%.3f", rt$HR)
  hrLow <- sprintf("%.3f", rt$HR.95L)
  hrHigh <- sprintf("%.3f", rt$HR.95H)
  Hazard.ratio <- paste0(hr, " (", hrLow, "-", hrHigh, ")")
  pVal <- ifelse(rt$pvalue < 0.001, "<0.001",
                 sprintf("%.3f", rt$pvalue))
  
  n <- nrow(rt)
  nRow <- n + 1
  ylim <- c(1, nRow)
  
  pdf(
    file = "multivariate_Cox_forest.pdf",
    width = 10,
    height = max(4, 0.45 * nRow),
    onefile = TRUE
  )
  
  layout(matrix(c(1, 2), ncol = 2), widths = c(3, 2))
  
  xlim <- c(0, 3)
  par(mar = c(4, 2, 1.5, 1.5))
  plot(1, xlim = xlim, ylim = ylim, type = "n",
       axes = FALSE, xlab = "", ylab = "")
  
  text.cex <- 1.2
  text(0, n:1, gene, adj = 0, cex = text.cex)
  text(1.4, n:1, pVal, adj = 1, cex = text.cex)
  text(1.4, n + 1, "p value", adj = 1,
       cex = text.cex, font = 2)
  text(3, n:1, Hazard.ratio, adj = 1, cex = text.cex)
  text(3, n + 1, "Hazard ratio (95% CI)", adj = 1,
       cex = text.cex, font = 2)
  
  par(mar = c(4, 1, 1.5, 1), mgp = c(2, 0.5, 0))
  xlim <- c(0, max(rt$HR.95H, na.rm = TRUE) * 1.05)
  
  plot(1, xlim = xlim, ylim = ylim, type = "n",
       axes = FALSE, ylab = "", xaxs = "i",
       xlab = "Hazard ratio")
  
  arrows(
    rt$HR.95L, n:1,
    rt$HR.95H, n:1,
    angle = 90,
    code = 3,
    length = 0.03,
    col = "#EC0000",
    lwd = 1.5
  )
  
  abline(v = 1, col = "black", lty = 2, lwd = 2)
  points(rt$HR, n:1, pch = 15, col = "#EC0000", cex = 1)
  axis(1)
  
  dev.off()
#引用包
library(survival)
library(regplot)
library(rms)
library(readr)

cliFile="clinical.txt"            #临床数据文件


#读取风险输入文件
risk=read.table("risk.train.txt", header=T, sep="\t", check.names=F, row.names=1) 

#读取临床数据文件
cli=read.table(cliFile, header=T, sep="\t", check.names=F, row.names=1, fileEncoding="GBK")
cli=cli[apply(cli,1,function(x)any(is.na(match('unknow',x)))),,drop=F]
#cli$Age=as.numeric(cli$Age)

#合并数据
samSample=intersect(row.names(risk), row.names(cli))
risk1=risk[samSample,,drop=F]
risk1$futime<-risk1$OS.time
risk1$fustat<-risk1$OS
cli=cli[samSample,,drop=F]

rt=cbind(risk1[,c("futime", "fustat", "riskScore")], cli)

#绘制列线图
res.cox=coxph(Surv(futime, fustat) ~ . , data = rt)
pdf(
  file = "nomogram.pdf",
  width = 10,
  height = 7
)

nom1 <- regplot(
  res.cox,
  plots = c("density", "boxes"),
  clickable = FALSE,
  title = "",
  points = TRUE,
  droplines = TRUE,
  observation = rt[1, , drop = FALSE],
  rank = "sd",
  failtime = c(1, 3, 5),
  prfail = FALSE
)

dev.off()

#列线图风险打分
nomoRisk=predict(res.cox, data=rt, type="risk")
rt=cbind(risk1, Nomogram=nomoRisk)
outTab=rbind(ID=colnames(rt), rt)
write.table(outTab, file="nomoRisk.txt", sep="\t", col.names=F, quote=F)

#校准曲线
pdf(file="calibration.pdf", width=5, height=5)
#1年校准曲线
f <- cph(Surv(futime, fustat) ~ Nomogram, x=T, y=T, surv=T, data=rt, time.inc=1)
cal <- calibrate(f, cmethod="KM", method="boot", u=1, m=(nrow(rt)/3), B=1000)
plot(cal, xlim=c(0,1), ylim=c(0,1),
     xlab="Nomogram-predicted OS (%)", ylab="Observed OS (%)", lwd=1.5, col="#00468B",sub=F)
#3年校准曲线
f <- cph(Surv(futime, fustat) ~ Nomogram, x=T, y=T, surv=T, data=rt, time.inc=3)
cal <- calibrate(f, cmethod="KM", method="boot", u=3, m=(nrow(rt)/3), B=1000)
plot(cal, xlim=c(0,1), ylim=c(0,1), xlab="", ylab="", lwd=1.5, col="#EC0000", sub=F, add=T)
#5年校准曲线
f <- cph(Surv(futime, fustat) ~ Nomogram, x=T, y=T, surv=T, data=rt, time.inc=5)
cal <- calibrate(f, cmethod="KM", method="boot", u=5, m=(nrow(rt)/3), B=1000)
plot(cal, xlim=c(0,1), ylim=c(0,1), xlab="", ylab="",  lwd=1.5, col="#FF9900", sub=F, add=T)
legend('bottomright', c('1-year', '3-year', '5-year'),
       col=c("#00468B","#EC0000","#FF9900"), lwd=1.5, bty = 'n')
dev.off()


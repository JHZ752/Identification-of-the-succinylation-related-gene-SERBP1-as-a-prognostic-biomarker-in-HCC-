
library(limma)           #引用包

#读取输入文件，并对数据进行处理
load('LIHC_tumor_HL.Rdata')  

data<-exp2
#获取基因的表达量
gene=read.csv("SUhighmc_vs_SUlowmc_pseudobulk_protein_coding_sig.csv",header = T,row.names = 1)
sameGene=intersect(as.vector(row.names(gene)), rownames(data))
geneExp=data[sameGene,]

#输出结果
out=rbind(ID=colnames(geneExp),geneExp)
write.table(out,file="GeneExp.txt",sep="\t",quote=F,col.names=F)


#引用包
library(limma)
library(survival)
library(survminer)

expFile="GeneExp.txt"     #表达数据文件
cliFile="time_new.txt"           #生存数据文件
#setwd("C:\\biowolf\\prgTME\\20.prgSur")     #设置工作目录

#读取表达文件，并对输入文件整理
rt=read.table(expFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp), colnames(exp))
data=matrix(as.numeric(as.matrix(exp)), nrow=nrow(exp), dimnames=dimnames)
data=avereps(data)
data=data[rowMeans(data)>0,]
data=as.data.frame(t(data))


#读取生存数据
cli=read.table(cliFile, header=T, sep="\t", check.names=F)
# 去重
cli <- cli[!duplicated(cli$id), ]
# 将ID列设置为行名
rownames(cli) <- cli$id
# 删除ID列
cli <- cli[, -1]
cli <- cli[, c("OS.time", "OS")]
cli$OS.time=cli$OS.time/365
#数据合并
sameSample=intersect(row.names(data), row.names(cli))
data=data[sameSample,]
cli=cli[sameSample,]
rt=cbind(cli, data)


#对基因进行循环，找出预后相关的基因
outTab=data.frame()
sigGenes=c()
for(i in colnames(rt[,3:ncol(rt)])){
  #cox分析
  cox <- coxph(Surv(OS.time, OS) ~ rt[,i], data = rt)
  coxSummary = summary(cox)
  coxP=coxSummary$coefficients[,"Pr(>|z|)"]
  if(coxP<0.05){
    sigGenes=c(sigGenes,i)
    outTab=rbind(outTab,
                 cbind(id=i,
                       HR=coxSummary$conf.int[,"exp(coef)"],
                       HR.95L=coxSummary$conf.int[,"lower .95"],
                       HR.95H=coxSummary$conf.int[,"upper .95"],
                       pvalue=coxSummary$coefficients[,"Pr(>|z|)"])
    )
  }
  #输出单因素的结果
  write.table(outTab,file="uniCox.txt",sep="\t",row.names=F,quote=F)  
  
  
  # #km分析
  # data=rt[,c("OS.time", "OS", i)]
  # colnames(data)=c("OS.time", "OS", "gene")
  # #获取最优cutoff
  # res.cut=surv_cutpoint(data, time = "OS.time", event = "OS", variables =c("gene"))
  # res.cat=surv_categorize(res.cut)
  # fit=survfit(Surv(OS.time, OS) ~gene, data = res.cat)
  # #print(paste0(i, " ", res.cut$cutpoint[1]))
  # #比较高低表达生存差异
  # diff=survdiff(Surv(OS.time, OS) ~gene,data =res.cat)
  # pValue=1-pchisq(diff$chisq, df=1)
  # sigGenes=c(sigGenes, pValue)
  # #对pvalue<0.05的基因绘制生存曲线
  # if(pValue<0.001){
  #   if(pValue<0.001){
  #     pValue="p<0.001"
  #   }else{
  #     pValue=paste0("p=",sprintf("%.03f",pValue))
  #   }
  #   #绘制生存曲线
  #   surPlot=ggsurvplot(fit,
  #                      data=res.cat,
  #                      pval=pValue,
  #                      pval.size=6,
  #                      legend.title=i,
  #                      legend.labs=c("high","low"),
  #                      xlab="Time(years)",
  #                      ylab="Overall survival",
  #                      palette=c("#EC0000","#00468B"),
  #                      break.time.by=1,
  #                      conf.int=F,  #绘制图形阴影部分
  #                      risk.table=T, #风险表格
  #                      risk.table.title="",
  #                      risk.table.height=.25)
  #   pdf(file=paste0("sur.", i, ".pdf"),onefile = FALSE,
  #       width = 7,         #图片的宽度
  #       height =6)         #图片的高度
  #   print(surPlot)
  #   dev.off()
  # }
}

#输出单因素的结果
write.csv(outTab,"unicox_gene.csv")


#读取表达文件，并对输入文件整理
rt=read.table(expFile, header=T, sep="\t", check.names=F)
rt=as.matrix(rt)
rownames(rt)=rt[,1]
exp=rt[,2:ncol(rt)]
dimnames=list(rownames(exp), colnames(exp))
data=matrix(as.numeric(as.matrix(exp)), nrow=nrow(exp), dimnames=dimnames)
data=avereps(data)
data=data[rowMeans(data)>0,]
rownames(outTab)<-outTab$id
sameGene=intersect(row.names(data), row.names(outTab))
data=data[sameGene,]
data=t(data)



#读取生存数据
cli=read.table(cliFile, header=T, sep="\t", check.names=F)
# 去重
cli <- cli[!duplicated(cli$id), ]
# 将ID列设置为行名
rownames(cli) <- cli$id
# 删除ID列
cli <- cli[, -1]
cli <- cli[, c("OS.time", "OS")]
#数据合并
sameSample=intersect(row.names(data), row.names(cli))
data=data[sameSample,]
cli=cli[sameSample,]
cli_exp<-cbind(cli,data)
write.csv(cli_exp,"cli_uniexp.csv")
data<-t(data)
rownames(outTab) <- outTab[,1] 
sameSample=intersect(row.names(data), row.names(outTab))
data=data[sameSample,]
data<-as.data.frame(t(data))
write.csv(data,"unigene_exp.csv")


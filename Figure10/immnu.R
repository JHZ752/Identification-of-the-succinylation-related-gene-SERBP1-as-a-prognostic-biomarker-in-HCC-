
dir.create('results')
load('exp_lihc_T.Rdata')
tcga.dat=lihc_tumor
library(ggplot2)
library(ggpubr)
#In tcga.dat, rows represent genes and columns represent samples.
#Standardize row and column names.

tcga.risk=read.delim('risk.TCGA.txt',sep='\t',header = T,row.names=1)
head(tcga.risk)
tcga.risk$Samples<-row.names(tcga.risk)

#Check that sample names match.
samesample=intersect(colnames(tcga.dat),rownames(tcga.risk))
tcga.dat=tcga.dat[,samesample]
tcga.risk=tcga.risk[samesample,]

# library(IOBR)
# #Run ESTIMATE.
# tcga.estimate <- deconvo_tme(eset = tcga.dat, method = "estimate")
# 
# save(tcga.estimate,file = 'tcga.estimate.RData')

load('tcga.estimate.RData')
tcga.estimate=as.data.frame(tcga.estimate)
head(tcga.estimate)

tcga.estimate.risk=merge(tcga.risk[,c("Samples","Risk")],
                         tcga.estimate,
                         by.x='Samples',
                         by.y='ID')
head(tcga.estimate.risk)

library(ggplot2)
data<-tcga.estimate.risk
#Define the comparison groups.
type=levels(factor(data[,"Risk"]))
data$Risk <- factor(data$Risk, levels = c("Low", "High"))
comp=combn(type, 2)
my_comparisons=list()
for(i in 1:ncol(comp)){my_comparisons[[i]]<-comp[,i]}

#Set the colors.
bioCol=c("#3474b5","#ef766d","#FF9900","#FF0000","#7CC767","#223D6C","#D20A13","#FFD121","#088247","#11AA4D")
bioCol=bioCol[1:length(unique(data$Risk))]

#Loop over tumor microenvironment scores and draw box plots.
for(i in colnames(data)[3:(ncol(data)-1)]){
  boxplot=ggboxplot(data, x="Risk", y=i, fill="Risk",
                    xlab="",
                    ylab=i,
                    legend.title="Risk",
                    palette=bioCol
  )+ 
    stat_compare_means(comparisons=my_comparisons)
  
  pdf(file=paste0(i, ".pdf"), width=5, height=4.5)
  print(boxplot)
  dev.off()
}


#Immune-related pathways
immnu_patwhays<-list.files('immnue_pathway/',pattern = '.gmt$')
immnu_patwhay.gene= as.data.frame(data.table::rbindlist(lapply(immnu_patwhays, function(x){
  print(x)
  a=clusterProfiler::read.gmt(paste0('immnue_pathway/',x))
  return(a)
})))
head(immnu_patwhay.gene)
immnu_patwhay.gene$term=gsub('KEGG_','',immnu_patwhay.gene$term)
immnu_patwhay.gene=split(x = immnu_patwhay.gene$gene,f = immnu_patwhay.gene$term)
immnu_patwhay.gene

#Define the ssGSEA_score function.
ssGSEA_score<-function(dat, kcdf = c("Gaussian", "Poisson")[1], GeneSet =  NULL) {
  # In dat, rows represent genes and columns represent samples.
  # For kcdf, use Gaussian for log2-transformed FPKM or TPM and Poisson for counts.
  library(GSVA)

  if (is.null(GeneSet)) {
    gene_set <- read.table(("PMID_28052254.txt.txt"), header = T, stringsAsFactors = F, sep = '\t')
    gene_set <- split(as.matrix(gene_set)[,1], gene_set[,2])
  } else {
    gene_set <- GeneSet
  }
  
ssgsea_res <- gsva(as.matrix(dat),
                     gene_set,
                     method='ssgsea',
                     kcdf=kcdf,
                     abs.ranking=TRUE)
  ssgsea_res <- as.data.frame(t(ssgsea_res))
  return(ssgsea_res)
}

#Run the analysis function.
imm.riskscore <- ssGSEA_score(dat = tcga.dat,
                              kcdf='Gaussian',
                              GeneSet = immnu_patwhay.gene)
head(imm.riskscore)

#Define diff_pathway to calculate P values.
diff_pathway<-function(dat,Risk){
  dat=data.frame(cluster=Risk,t(dat))
  gr=as.character(unique(Risk))
  dat1=t(dat[dat$cluster==gr[1],-1])
  dat2=t(dat[dat$cluster==gr[2],-1])
  pathway=unique(c(rownames(dat1),rownames(dat2)))
  p_vale=data.frame()
  for (i in pathway){
    dd1=t.test(as.numeric(dat1[i,]),as.numeric(dat2[i,]))$p.value
    p_vale=rbind(p_vale,data.frame(pathway=i,p.value=dd1))
  }
  return(p_vale)
}

pathwy_p<-diff_pathway(dat=t(imm.riskscore[tcga.estimate.risk$Samples,]),
                       Risk=tcga.estimate.risk$Risk)
head(pathwy_p)
pathwy_p=pathwy_p[pathwy_p$p.value<0.05,]
pathwy_p$lab=paste0(pathwy_p$pathway,
                    ifelse(pathwy_p$p.value<0.001,'***',
                           ifelse(pathwy_p$p.value<0.01,'**',
                                  ifelse(pathwy_p$p.value<0.05,'*',''))))
pathwy_p$lab
imm.riskscore[1:4,1:4]
imm.riskscore1=merge(pathwy_p[,c("pathway","lab")],t(imm.riskscore),by.y=0,by.x='pathway')
head(imm.riskscore1)
rownames(imm.riskscore1)=imm.riskscore1$lab
imm.riskscore1=imm.riskscore1[,-c(1,2)]
imm.riskscore1[1:4,1:5]
library(pheatmap)
anno_col=data.frame(risk=tcga.estimate.risk$Risk,row.names = tcga.estimate.risk$Samples)
anno_col <- anno_col[order(anno_col$risk, decreasing = FALSE), , drop = F]  # Place Low on the left.
annotation_colors <- list(
  risk = c("Low" = "#3474b5", "High" = "#ef766d")
)
# 1. High-contrast color palette
my_colors <- colorRampPalette(c("#00ccff", "white", "#ff3300"))(100)  # Dark blue, white and bright red
# 2. Adjust the color breaks to increase contrast.
breaks <- seq(-6, 6, length.out = 100)  # Adjust to the observed data range.
pdf('results/fig9b.pdf',height = 7,width = 15)
pheatmap(mat = imm.riskscore1[,rownames(anno_col)],scale = 'row',
         annotation_col = anno_col,
         annotation_colors = annotation_colors,  # Customize annotation colors.
         cluster_cols = F, 
         cluster_rows = F,
         show_rownames = T, 
         show_colnames = F,
         color = my_colors,
         breaks = breaks,
         border_color = NA)      # Remove cell borders. 
dev.off()


#CIBERSORT
# tcga.cibersort <- deconvo_tme(eset = tcga.dat,
#                               method = "cibersort",
#                               arrays = FALSE,
#                               perm = 100) #
# save(tcga.cibersort,file = 'results/tcga.cibersort.RData')

load('results/tcga.cibersort.RData')
tcga.cibersort=as.data.frame(tcga.cibersort)
tcga.cibersort[1:4,1:4]
tcga.cibersort=tcga.cibersort[,1:23]
vioplot_plot=function(rt,normal,tumor,normal.name,tumor.name){
  library(vioplot)
  rt=rt[c(normal,tumor),]
  normal=length(normal)
  tumor=length(tumor)
  par(las=1,mar=c(10,6,3,3))
  x=c(1:ncol(rt))
  y=c(1:ncol(rt))
  plot(x,y,
       xlim=c(0,63),ylim=c(min(rt),max(rt)+0.02),
       main="",xlab="", ylab="Fraction",
       pch=21,
       col="white",
       xaxt="n")
  for(i in 1:ncol(rt)){
    if(sd(rt[1:normal,i])==0){
      rt[1,i]=0.001
    }
    if(sd(rt[(normal+1):(normal+tumor),i])==0){
      rt[(normal+1),i]=0.001
    }
    normalData=rt[1:normal,i]
    tumorData=rt[(normal+1):(normal+tumor),i]
    vioplot(normalData,at=3*(i-1),lty=1,add = T,col = '#3474b5')
    vioplot(tumorData,at=3*(i-1)+1,lty=1,add = T,col = '#ef766d')
    wilcoxTest=wilcox.test(normalData,tumorData)
    p=round(wilcoxTest$p.value,3)
    mx=max(c(normalData,tumorData))
    lines(c(x=3*(i-1)+0.2,x=3*(i-1)+0.8),c(mx,mx))
    #text(x=3*(i-1)+0.5, y=mx+0.02, labels=ifelse(p<0.05, paste0("p=",p),''), cex = 0.8)
    text(x=3*(i-1)+0.5, y=mx+0.02, labels= paste0("p=",p), cex = 0.8)
  }
  text(seq(1,64,3),-0.05,xpd = NA,labels=colnames(rt),cex = 1,srt = 45,pos=2)
  legend(x = "topleft", box.col = "black",
         bg ="white", box.lwd = 0.5 , cex = 0.5,
         legend=c(normal.name, tumor.name), 
         fill = c("#3474b5","#ef766d"))
}
High.sample=tcga.estimate.risk[which(tcga.estimate.risk$Risk=='High'),"Samples"]
Low.sample=tcga.estimate.risk[which(tcga.estimate.risk$Risk=='Low'),"Samples"]

rownames(tcga.cibersort)=tcga.cibersort$ID
colnames(tcga.cibersort)=gsub('_CIBERSORT','',colnames(tcga.cibersort))
pdf('results/fig9c.pdf',height = 8,width = 12)
vioplot_plot(rt = tcga.cibersort[,-1],
             normal = Low.sample,
             tumor =High.sample,
             normal.name = 'Risk-Low',
             tumor.name = 'Risk-High')
dev.off()


#Run ssGSEA for 28 immune cell types.
#Define the ssGSEA_score function.
ssGSEA_score<-function(dat, kcdf = c("Gaussian", "Poisson")[1], GeneSet =  NULL) {
  # In dat, rows represent genes and columns represent samples.
  # For kcdf, use Gaussian for log2-transformed FPKM or TPM and Poisson for counts.
  library(GSVA)
  
  if (is.null(GeneSet)) {
    gene_set <- read.table(("PMID_28052254.txt.txt"), header = T, stringsAsFactors = F, sep = '\t')
    gene_set <- split(as.matrix(gene_set)[,1], gene_set[,2])
  } else {
    gene_set <- GeneSet
  }
  
  ssgsea_res <- gsva(as.matrix(dat),
                     gene_set,
                     method='ssgsea',
                     kcdf=kcdf,
                     abs.ranking=TRUE)
  ssgsea_res <- as.data.frame(t(ssgsea_res))
  return(ssgsea_res)
}

immnu.28.gene=read.delim('PMID_28052254.txt.txt',sep='\t',header = T)

head(immnu.28.gene)
length(table(immnu.28.gene$Cell.type))
immnu.28.gene=split(immnu.28.gene$Metagene,immnu.28.gene$Cell.type)
tcga.28.score<-ssGSEA_score(dat = tcga.dat,
                            GeneSet = immnu.28.gene,
                            kcdf = c("Gaussian", "Poisson")[1])
head(tcga.28.score)
tcga.28.score.risk=cbind.data.frame(tcga.28.score[tcga.estimate.risk$Samples,],
                                    risk=tcga.estimate.risk$Risk)
head(tcga.28.score.risk)
write.table(tcga.28.score.risk,'results/tcga.28.score.risk.txt',quote = F,row.names = F,sep='\t')

#Box plot
library(reshape2)
library(ggpubr)
tcga.28.score.risk=reshape2::melt(tcga.28.score.risk)
head(tcga.28.score.risk)
tcga.28.score.risk$risk=factor(tcga.28.score.risk$risk, levels=c("Low", "High"))

fig9d<-ggboxplot(tcga.28.score.risk, x='variable', y='value', 
                  fill = "risk", color = "black",
                  palette = c("#3474b5","#ef766d"), 
                  ylab="Immune infiltration",xlab='',
                  add = "boxplot")+ 
  stat_compare_means(aes(Risk=risk),method = 'wilcox.test',
                     symnum.args=list(cutpoints = c(0, 0.001, 0.01, 0.05, 1),
                                      symbols = c("***", "**", "*", "ns")),
                     label = "p.signif")+
  theme(axis.text.x = element_text(angle = 30,hjust = 1))
fig9d
ggsave('results/fig9d.pdf',fig9d,height = 7,width = 12)
dev.off()


#Analyze correlations between 22 immune cell types and key genes.
#Read and process the gene expression data.
library(limma)
load('lihc_N_tpm.Rdata')
rt=lihc_tumor
rt=as.matrix(rt)
exp=rt[,1:ncol(rt)]
dimnames=list(rownames(exp), colnames(exp))
data=matrix(as.numeric(as.matrix(exp)), nrow=nrow(exp), dimnames=dimnames)
data=avereps(data)
data=data[rowMeans(data)>0,]
exp <- as.data.frame(t(data))
rownames(exp) <- sub("-01A$", "", rownames(exp))
exp <- as.data.frame(t(exp)) 

#Read the CIBERSORT file.
load('results/tcga.cibersort.RData')

tcga.cibersort=as.data.frame(tcga.cibersort)
tcga.cibersort[1:4,1:4]
tcga.cibersort=tcga.cibersort[,1:23]
row.names(tcga.cibersort)<-tcga.cibersort[,1]
tcga.cibersort$ID<-NULL
colnames(tcga.cibersort) <- gsub("_CIBERSORT$", "", colnames(tcga.cibersort))

#Check for periods and hyphens when matching sample names.
sameSample=intersect(row.names(tcga.cibersort), row.names(tcga.gene.exp))
tcga.cibersort=tcga.cibersort[sameSample,,drop=F]
tcga.gene.exp=tcga.gene.exp[sameSample,,drop=F]


outTab=data.frame()
for(immune in colnames(tcga.cibersort)){
  for(gene in colnames(tcga.gene.exp)){
    x = as.numeric(tcga.cibersort[, immune])
    y = as.numeric(tcga.gene.exp[, gene])
    corT = cor.test(x, y, method="pearson")  # Ensure "pearson" is used
    cor = corT$estimate
    pvalue = corT$p.value
    text = ifelse(pvalue < 0.001, "***", 
                  ifelse(pvalue < 0.01, "**", 
                         ifelse(pvalue < 0.05, "*", "")))
    outTab = rbind(outTab, cbind(Gene = gene, Immune = immune, cor, text, pvalue))
  }
}

outTab$cor=as.numeric(outTab$cor)
pdf(file="results/fige.pdf", width=10, height=10)
ggplot(outTab, aes(Gene, Immune)) + 
  geom_tile(aes(fill = cor), colour = "grey", size = 1)+
  #scale_fill_gradient2(Low = "#5C5DAF", mid = "white", High = "#EA2E2D") + 
  scale_fill_gradient2(Low = "#3474b5", mid = "white", High = "#E64B35") + 
  geom_text(aes(label=text),col ="black",size = 3) +
  theme_minimal() +    #ȥ?����?
  theme(axis.title.x=element_blank(), axis.ticks.x=element_blank(), axis.title.y=element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10, face = "bold"),   #x??????
        axis.text.y = element_text(size = 10, face = "bold")) +       #y??????
  labs(fill =paste0("***  p<0.001","\n", "**  p<0.01","\n", " *  p<0.05","\n", "\n","Correlation")) +   #????ͼ??
  scale_x_discrete(position = "bottom")      #X????????ʾλ??
dev.off()



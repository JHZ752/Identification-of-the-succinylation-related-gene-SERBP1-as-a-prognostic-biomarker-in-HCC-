
dir.create('results')
library(ggpubr)
library(ggplot2)

tcga.risk.cli<- read.table("risk.TCGA.txt",header = T,row.names = 1)
tcga.risk.cli$Samples<-row.names(tcga.risk.cli)

#http://www.sxdyc.com/drugPrrophetic
#Use the results for subsequent analyses.
tcga.drug.socre=read.delim('results/predicted.drugs.score.txt',sep='\t',header = T,check.names = F,row.names = 1)
tcga.drug.socre[1:4,1:4]
key.drug=colnames(tcga.drug.socre)
dir.create('results/drugs')

sameSample=intersect(row.names(tcga.drug.socre), row.names(tcga.risk.cli))
tcga.drug.socre=tcga.drug.socre[sameSample,,drop=F]
tcga.risk.cli=tcga.risk.cli[sameSample,,drop=F]

tcga.drug.socre1=cbind.data.frame(tcga.drug.socre[tcga.risk.cli$Samples,],
                                  riskscore=tcga.risk.cli$riskScore,
                                  risk=tcga.risk.cli$Risk)
for (i in key.drug){
  # #Correlation scatter plot
  # p1=ggplot(tcga.drug.socre1, aes_string(x = 'riskscore', y = i))+
  #   geom_point(color = "#8ab6d6") +  # Use the blue from the reference figure.
  #   geom_smooth(method = "lm", color = "#1C9C56", fill = "#D1E5E0") +  # Use the green and light gray-green from the reference figure.
  #   stat_cor(method = "spearman")+
  #   theme_bw()+
  #   theme(
  #     panel.grid.major = element_blank(),
  #     panel.grid.minor = element_blank(),
  #     panel.background = element_blank()
  #   )
  
  
  #Plot differences between groups.
  p2=ggplot(tcga.drug.socre1, aes(x = risk, y = .data[[i]], fill = risk)) +
    # Use different colors for the box plots.
    geom_boxplot(color = "grey30", alpha = 0.7, outlier.shape = NA, width = 0.6) +
    # Color the points by group.
    geom_jitter(aes(color = risk), size = 1.5, 
                position = position_jitter(seed = 1, width = 0.2), alpha = 0.6) +
    # Use red and blue.
    scale_fill_manual(values = c("High" = "#FB9A99", "Low" = "#A6CEE3")) +
    scale_color_manual(values = c("High" = "#E31A1C", "Low" = "#1F78B4")) +
    # Theme settings
    theme_classic() +
    theme(
      panel.grid.major = element_blank(),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      axis.line = element_line(color = "black"),
      legend.position = "right",
      plot.title = element_text(hjust = 0.5, size = 14)
    ) +
    xlab('') + ylab(paste(i, "sensitivity (IC50)")) +
    ggtitle("") +
    # Test for statistical significance.
    stat_compare_means(comparisons = list(c('High', 'Low')),
                       method = "wilcox.test", label = "p.signif")
  # ggsave(paste0('results/drugs/',i,'_cor.pdf'),p1,height = 6,width = 6)
  ggsave(paste0('results/drugs/',i,'_boxplot.pdf'),p2,height = 6,width = 6)
  
}
write.csv(tcga.drug.socre1,"tcga.drug.socre1.csv")



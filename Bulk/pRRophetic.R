
dir.create('results')
library(ggpubr)
library(ggplot2)

tcga.risk.cli<- read.table("risk.train.txt",header = T,row.names = 1)
# row.names(tcga.risk.cli) <- gsub("-01$", "", row.names(tcga.risk.cli))
tcga.risk.cli$Samples<-row.names(tcga.risk.cli)

#http://www.sxdyc.com/drugPrrophetic
#运行后的结果进行后续分析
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
  # #相关性散点图
  # p1=ggplot(tcga.drug.socre1, aes_string(x = 'riskscore', y = i))+
  #   geom_point(color = "#8ab6d6") +  # 改用图片中的蓝色
  #   geom_smooth(method = "lm", color = "#1C9C56", fill = "#D1E5E0") +  # 改为图片中的绿色和浅灰绿色
  #   stat_cor(method = "spearman")+
  #   theme_bw()+
  #   theme(
  #     panel.grid.major = element_blank(),
  #     panel.grid.minor = element_blank(),
  #     panel.background = element_blank()
  #   )
  
  
  #组间差异图
  p2=ggplot(tcga.drug.socre1, aes(x = risk, y = .data[[i]], fill = risk)) +
    # 箱线图 - 使用不同颜色
    geom_boxplot(color = "grey30", alpha = 0.7, outlier.shape = NA, width = 0.6) +
    # 散点图 - 按组着色
    geom_jitter(aes(color = risk), size = 1.5, 
                position = position_jitter(seed = 1, width = 0.2), alpha = 0.6) +
    # 颜色设置 - 红色和蓝色
    scale_fill_manual(values = c("High" = "#FB9A99", "Low" = "#A6CEE3")) +
    scale_color_manual(values = c("High" = "#E31A1C", "Low" = "#1F78B4")) +
    # 主题设置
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
    # 显著性检验
    stat_compare_means(comparisons = list(c('High', 'Low')),
                       method = "wilcox.test", label = "p.signif")
  # ggsave(paste0('results/drugs/',i,'_cor.pdf'),p1,height = 6,width = 6)
  ggsave(paste0('results/drugs/',i,'_boxplot.pdf'),p2,height = 6,width = 6)
  
}
write.csv(tcga.drug.socre1,"tcga.drug.socre1.csv")




#批量绘制多个
library(ggplot2)
library(data.table)
library(aplot)
library(ggpubr)
library(dplyr)

# 读取数据
All <- read.csv("tcga.drug.socre1.csv", header = TRUE, row.names = 1)

# 指定要绘制的药物名称列表（可自由增删）
drug_list <- c("AKT.inhibitor.VIII", "Cisplatin", "Docetaxel", "Doxorubicin", 
               "Elesclomol", "Gefitinib", "Sorafenib")

# 设置颜色方案
green <- "#1B90BE"
cyan <- "#C7EAB2"
blue <- "#1B90BE"
color_palette <- c(green, cyan, blue)

# 创建输出文件夹
if (!dir.exists("drug_plots")) {
  dir.create("drug_plots")
  cat("创建了drug_plots文件夹\n")
}

# 循环绘制每个药物的图
for (drug_name in drug_list) {
  
  # 检查药物列是否存在
  if (!(drug_name %in% colnames(All))) {
    warning(paste("警告：药物", drug_name, "在数据中不存在，跳过..."))
    next
  }
  
  cat("正在绘制：", drug_name, "\n")
  
  # 准备数据（使用.data[[ ]]动态选择列，适配循环环境）
  df <- All %>%
    select(AUC = .data[[drug_name]], Subtype = risk) %>%
    mutate(Drug = drug_name) %>%
    select(Drug, everything())
  
  # 计算p值
  p.val <- t.test(AUC ~ Subtype, data = df)
  p.lab <- ifelse(p.val$p.value < 0.001, "P < 0.001", 
                  paste0("P = ", round(p.val$p.value, 3)))
  
  # 绘制上半部分密度图
  p_top <- ggplot(df, aes(x = AUC, color = Subtype, fill = Subtype)) +
    geom_density() +
    scale_color_manual(values = c(alpha(green,0.7), alpha(cyan,0.7), alpha(blue,0.7))) +
    scale_fill_manual(values = c(alpha(green,0.7), alpha(cyan,0.7), alpha(blue,0.7))) +
    theme_classic() +
    xlab(paste0("Estimated AUC of ", drug_name)) + 
    ylab(NULL) + 
    theme(legend.position = "none", 
          legend.title = element_blank(),
          axis.text.x = element_text(size = 12, color = "black"),
          axis.text.y = element_blank(),
          axis.ticks.y = element_blank(),
          axis.line.y = element_blank(),
          panel.background = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) +
    geom_rug()
  
  # 绘制箱线图
  p_bot <- ggplot(df, aes(Subtype, AUC, fill = Subtype)) + 
    geom_boxplot(aes(col = Subtype)) + 
    scale_fill_manual(values = c(green, cyan, blue)) + 
    scale_color_manual(values = c(green, cyan, blue)) + 
    xlab(NULL) + ylab("Estimated AUC") + 
    theme_void() +
    theme(legend.position = "right",
          legend.title = element_blank(),
          axis.text.x = element_blank(),
          axis.text.y = element_text(size = 11, color = "black"),
          panel.background = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank()) + 
    annotate(geom="text",
             x = 1.5,
             hjust = 1,
             y = max(df$AUC, na.rm = TRUE),
             size = 4, angle = 270, fontface = "bold",
             label = p.lab) +
    coord_flip()
  
  # 用白色标记箱子的中位数线
  dat <- ggplot_build(p_bot)$data[[1]]
  p_bot <- p_bot + geom_segment(data = dat, 
                                aes(x = xmin, xend = xmax, y = middle, yend = middle), 
                                color = "white", inherit.aes = F)
  
  # 拼图：顶部密度图 + 底部箱线图
  p <- p_top %>% insert_bottom(p_bot, height = 0.4)
  
  # 保存PDF（每个药物单独一个文件）
  file_name <- paste0("drug_plots/", drug_name, "_boxdensity.pdf")
  pdf(file = file_name, width = 6, height = 3)
  print(p)
  dev.off()
  
  cat("已保存：", file_name, "\n")
}

cat("\n批量绘制完成！共处理", length(drug_list), "个药物。\n")


#绘制单个药物的AUC密度图
library(ggplot2)
library(data.table)
library(aplot)
library(ggpubr)
library(dplyr)

# 读取数据
All <- read.csv("tcga.drug.socre1.csv", header = TRUE, row.names = 1)
colnames(All)
# 指定要绘制的药物名称
# AKT.inhibitor.VIII  Cisplatin Docetaxel Doxorubicin Elesclomol Gefitinib Sorafenib
drug_name <- "Doxorubicin"  # 替换为您想绘制的药物名称

# 设置颜色方案
green <- "#1B90BE"
cyan <- "#C7EAB2"
blue <- "#1B90BE"
color_palette <- c(green, cyan, blue)

# 创建输出文件夹
if (!dir.exists("drug_plots")) {
  dir.create("drug_plots")
  cat("创建了drug_plots文件夹\n")
}

# 准备数据
df <- All %>%
  select(AUC = !!drug_name, Subtype = risk) %>%
  mutate(Drug = drug_name) %>%
  select(Drug, everything())

# 计算p值
p.val <- t.test(AUC ~ Subtype, data = df)
p.lab <- ifelse(p.val$p.value < 0.001, "P < 0.001", 
                paste0("P = ", round(p.val$p.value, 3)))

# 绘制上半部分密度图
p_top <- ggplot(df, aes(x = AUC, color = Subtype, fill = Subtype)) +
  geom_density() +
  # 让箱子的所有位置都颜色统一，如例文所示
  scale_color_manual(values = c(alpha(green,0.7),alpha(cyan,0.7),alpha(blue,0.7))) + # 设置透明色
  scale_fill_manual(values = c(alpha(green,0.7),alpha(cyan,0.7),alpha(blue,0.7))) +
  theme_classic() + # 如果显示采用这一行
  
  # 这里提取输入文件的第一列药物名称，写入x轴标签
  xlab(paste0("Estimated AUC of ", unique(df$Drug))) + 
  # 第一列非必需，可以像下面这样直接写xlab
  #xlab("Estimated AUC of Cisplatin") +
  
  ylab(NULL) + 
  theme(legend.position = "none", 
        legend.title = element_blank(),
        axis.text.x = element_text(size = 12,color = "black"),
        axis.text.y = element_blank(), # 原文不显示纵轴的密度
        #axis.text.y = element_text(size = 12,color = "black"), # 如果要显示采用这一行
        axis.ticks.y = element_blank(),
        axis.line.y = element_blank(),
        panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) +
  geom_rug()
p_top
# 画box plot
p_bot <- ggplot(df, aes(Subtype, AUC, fill = Subtype)) + 
  geom_boxplot(aes(col = Subtype)) + 
  scale_fill_manual(values = c(green, cyan, blue)) + 
  scale_color_manual(values = c(green, cyan, blue)) + 
  xlab(NULL) + ylab("Estimated AUC") + 
  theme_void() +
  theme(legend.position = "right",
        legend.title = element_blank(),
        axis.text.x = element_blank(), # 原文不显示箱线图的x轴
        #axis.text.x = element_text(size = 12,color = "black"), # 如要显示箱线图x轴采用这一行
        axis.text.y = element_text(size = 11,color = "black"),
        panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank()) + 
  annotate(geom="text",
           x = 1.5,
           hjust = 1,
           y = max(df$AUC),
           size = 4, angle = 270, fontface = "bold",
           label = p.lab) +
  coord_flip() # 翻转图像

# 用白色标记箱子的基本统计量
dat <- ggplot_build(p_bot)$data[[1]]
p_bot <- p_bot + geom_segment(data=dat, aes(x=xmin, xend=xmax, y=middle, yend=middle), color="white", inherit.aes = F)
p_bot
# 使用aplot拼图，底部箱型图稍微小一些
p <- p_top %>% insert_bottom(p_bot, height = 0.4)

# 保存为带药物名称的PDF文件
file_name <- paste0("drug_plots/", drug_name, "_boxdensity.pdf")
pdf(file = file_name, width = 6, height = 3)
print(p)
dev.off()



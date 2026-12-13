#细胞通讯分析 cellchat
#https://mp.weixin.qq.com/s/csdUsCCWVO-uYwnGw29N6w
#https://mp.weixin.qq.com/s/dJnHROkrJ6bCHgxKjSYwZQ 单细胞全流程之CellChat
#https://mp.weixin.qq.com/s/TIogU5rIshhXhmxyFo-NfQ
#https://mp.weixin.qq.com/s/BzmSrMfG_n7mH0zYiuzS4g  #提取特定基因细胞亚群后富集分析-细胞相互作用
#https://mp.weixin.qq.com/s/Ou6KmGmk2ZS_yK4J3S1kqA   NK细胞耗竭和肿瘤细胞进化轨迹
# 
# devtools::install_github("sqjin/CellChat")
gc()
getwd()
rm(list=ls()) 
.libPaths(c(.libPaths(), "/data/t001/R/migrated-R-4.3-20261126"))
{library(ggplot2) 
  library(cowplot) 
  library(paletteer)  
  library(gplots)
  library(ggpubr)    
  library(ggsci) 
  library(stringr)
  library(Seurat)
  library(patchwork)
  library(tidyverse)
  library(dplyr)
  library(CCA)
  library(qs)
  library(tidydr)
  library(clustree)
  mycolors <-c('#E64A35','#4DBBD4' ,'#01A187', '#8491B6','#739B57', '#3C5588'  ,'#F29F80'  ,
               '#91D0C1','#AF9E85','#7F5F48','#4F4FFF','#CE3D33',
               '#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
  )
}
# 2.设置工作路径 ----
setwd("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/5.分组后上皮与其他细胞通讯/")
getwd()

##细胞通讯分析-------------------------------
library(Seurat)
library(BiocGenerics)
library(monocle)
library(tidyverse)
library(patchwork)
library(CellChat)

sce=qread("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/1.单细胞多种评分/GSE149614.celltype_NT_scoring.qs")

table(sce$celltype)
table(sce$tissue)

# #提取肿瘤细胞
# sce=sce[,sce$tissue %in% c("T")]

# 计算 Scoring 的中位数
median_value <- median(sce$Scoring, na.rm = TRUE)
# 根据中位数将样本分组
sce$Group <- ifelse(sce$Scoring > median_value, "High", "Low")
table(sce$Group)

#提取分组信息：
sce_High<-subset(sce,Group=="High")
table(sce_High$celltype)

sce_Low<-subset(sce,Group=="Low")
table(sce_Low$celltype)
saveRDS(sce_High,file = 'sce_High.RDS')
saveRDS(sce_Low,file = 'sce_Low.RDS')



#分别进行cellchat
library(Seurat)
library(BiocGenerics)
library(monocle)
library(tidyverse)
library(patchwork)
library(CellChat)
##首先对High分组进行分析
# Step1.创建cellchat对象
sce_High<-readRDS("sce_High.RDS")
cellchat <- createCellChat(object=sce_High@assays$RNA@data,
                           meta = sce_High@meta.data,
                           group.by='celltype')
levels(cellchat@idents) #展示以下现在的细胞分组
groupSize <- as.numeric(table(cellchat@idents)) #细胞亚群各组数量

# # #设置配体受体交互数据库 
cellchatDB <- CellChatDB.human  
#showDatabaseCategory(CellChatDB) #查看描述该数据库组成的饼状图
#使用所有集合进行细胞通讯分析
CellChatDB.use = cellchatDB
cellchat@DB = CellChatDB.use
#只使用 CellChatDB 的一个子集进行细胞间通信分析 
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")#选择特定的信号来进行分析，这里还可以选择ECM-receptor和Cell-Cell Contact。 
#cellchat@DB <CellChatDB.use 
# Step3.处理表达数据
cellchat <- subsetData(cellchat)
# 使用future包调用多核并行运算，根据计算机实际情况调整
future::plan("multisession", workers = 30) # do parallel
# 识别marker基因
cellchat <- identifyOverExpressedGenes(cellchat)
# 识别细胞类型交互marker基因
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- CellChat::smoothData(cellchat, adj = PPI.human)
# Step4.计算通讯概率，推断细胞通讯网络
##细胞通信网络的推断 
cellchat <- CellChat::computeCommunProb(cellchat, raw.use = FALSE)
#这里还是不要过滤了，不然有些细胞亚群细胞数量过少被过滤掉之后会造成数据不一致而无法进行后续分析
#cellchat <- filterCommunication(cellchat, min.cells = 10)
# Step5. 提取预测的细胞通讯网络为data frame
df.net <- subsetCommunication(cellchat)
#在信号通路级别推断细胞-细胞通信 
cellchat <- computeCommunProbPathway(cellchat)
#计算整合的细胞通信网络 
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat,file = 'cellchat_High.RDS')

##再对Low分组进行分析
# Step1.创建cellchat对象
rm(list=ls()) 
gc()
library(Seurat)
library(BiocGenerics)
library(monocle)
library(tidyverse)
library(patchwork)
library(CellChat)
sce_Low<-readRDS("sce_Low.RDS")
cellchat <- createCellChat(object=sce_Low@assays$RNA@data,
                           meta = sce_Low@meta.data,
                           group.by='celltype')
levels(cellchat@idents) #展示以下现在的细胞分组
groupSize <- as.numeric(table(cellchat@idents)) #细胞亚群各组数量

# # #设置配体受体交互数据库 
cellchatDB <- CellChatDB.human  
#showDatabaseCategory(CellChatDB) #查看描述该数据库组成的饼状图
#使用所有集合进行细胞通讯分析
CellChatDB.use = cellchatDB
cellchat@DB = CellChatDB.use
#只使用 CellChatDB 的一个子集进行细胞间通信分析 
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")#选择特定的信号来进行分析，这里还可以选择ECM-receptor和Cell-Cell Contact。 
#cellchat@DB <CellChatDB.use 
# Step3.处理表达数据
cellchat <- subsetData(cellchat)
# 使用future包调用多核并行运算，根据计算机实际情况调整
future::plan("multisession", workers = 30) # do parallel
# 识别marker基因
cellchat <- identifyOverExpressedGenes(cellchat)
# 识别细胞类型交互marker基因
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- CellChat::smoothData(cellchat, adj = PPI.human)
# Step4.计算通讯概率，推断细胞通讯网络
##细胞通信网络的推断 
cellchat <- CellChat::computeCommunProb(cellchat, raw.use = FALSE)
#这里还是不要过滤了，不然有些细胞亚群细胞数量过少被过滤掉之后会造成数据不一致而无法进行后续分析
#cellchat <- filterCommunication(cellchat, min.cells = 10)
# Step5. 提取预测的细胞通讯网络为data frame
df.net <- subsetCommunication(cellchat)
#在信号通路级别推断细胞-细胞通信 
cellchat <- computeCommunProbPathway(cellchat)
#计算整合的细胞通信网络 
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat,file = 'cellchat_Low.RDS')

gc()
rm(list=ls()) 
{library(ggplot2) 
  library(cowplot) 
  library(paletteer)  
  library(gplots)
  library(ggpubr)    
  library(ggsci) 
  library(stringr)
  library(Seurat)
  library(patchwork)
  library(tidyverse)
  library(dplyr)
  library(CCA)
  library(tidydr)
  library(clustree)
  mycolors <-c('#E64A35','#4DBBD4' ,'#01A187', '#8491B6','#739B57', '#3C5588'  ,'#F29F80'  ,
               '#91D0C1','#AF9E85','#7F5F48','#4F4FFF','#CE3D33',
               '#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
  )
}
# 2.设置工作路径 ----
setwd("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/5.分组后上皮与其他细胞通讯/")

sce.all=qread("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/1.单细胞多种评分/GSE149614.celltype_NT_scoring.qs")

table(sce.all$celltype)
table(sce.all$tissue)

#提取上皮细胞
table(sce.all$celltype)
sce.epi=sce.all[,sce.all$celltype %in% c("Epithelial")]

# 计算 Scoring 的中位数
median_value <- median(sce.epi$Scoring, na.rm = TRUE)
# 根据中位数将样本分组
sce.epi$Group <- ifelse(sce.epi$Scoring > median_value, "SUhighmc", "SUlowmc")
table(sce.epi$Group)

#将CNV分完组的上皮细胞注释回总群
sce.epi$new_celltype<-sce.epi$Group
table(sce.epi$new_celltype)
colnames(sce.epi@meta.data)
sce.epi_meta=sce.epi@meta.data[,c("orig.ident","nCount_RNA","nFeature_RNA","patients","stage","tissue","new_celltype")]  #Barcode是细胞名
sce.epi@meta.data<-sce.epi_meta

#读取全部细胞文件
table(sce.all$celltype)
sce.all$Major_celltype<-sce.all$celltype
sce.all_meta=sce.all@meta.data[,c("orig.ident","nCount_RNA","nFeature_RNA","patients","stage","tissue","Major_celltype")]  #Barcode是细胞名
sce.all@meta.data<-sce.all_meta

Idents(sce.epi)='new_celltype'
Idents(sce.all)='Major_celltype'
Idents(sce.all,cells=colnames(sce.epi))<-Idents(sce.epi)
#把新的起个名字
sce.all$New_celltype<-Idents(sce.all)
table(sce.all$New_celltype)
sce.all$celltype<-sce.all$New_celltype
sce.all$New_celltype<-NULL
sce.all$Major_celltype<-NULL
table(sce.all$celltype)

# ##总群不分组细胞通讯分析-------------------------------
library(Seurat)
library(BiocGenerics)
library(monocle)
library(tidyverse)
library(patchwork)
library(CellChat)

# Step1.创建cellchat对象
cellchat <- createCellChat(object=sce.all@assays$RNA@data,
                           meta = sce.all@meta.data,
                           group.by='celltype')
levels(cellchat@idents) #展示以下现在的细胞分组
groupSize <- as.numeric(table(cellchat@idents)) #细胞亚群各组数量

# # #设置配体受体交互数据库 
cellchatDB <- CellChatDB.human  
#showDatabaseCategory(CellChatDB) #查看描述该数据库组成的饼状图
#使用所有集合进行细胞通讯分析
CellChatDB.use = cellchatDB
cellchat@DB = CellChatDB.use
#只使用 CellChatDB 的一个子集进行细胞间通信分析 
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")#选择特定的信号来进行分析，这里还可以选择ECM-receptor和Cell-Cell Contact。 
#cellchat@DB <CellChatDB.use 
# Step3.处理表达数据
cellchat <- subsetData(cellchat)
# 使用future包调用多核并行运算，根据计算机实际情况调整
future::plan("multisession", workers = 30) # do parallel
# 识别marker基因
cellchat <- identifyOverExpressedGenes(cellchat)
# 识别细胞类型交互marker基因
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- CellChat::smoothData(cellchat, adj = PPI.human)
# Step4.计算通讯概率，推断细胞通讯网络
##细胞通信网络的推断 
cellchat <- CellChat::computeCommunProb(cellchat, raw.use = FALSE)
#这里还是不要过滤了，不然有些细胞亚群细胞数量过少被过滤掉之后会造成数据不一致而无法进行后续分析
#cellchat <- filterCommunication(cellchat, min.cells = 10)
# Step5. 提取预测的细胞通讯网络为data frame
df.net <- subsetCommunication(cellchat)
write.csv(df.net,"df.net.csv")
#在信号通路级别推断细胞-细胞通信 
cellchat <- computeCommunProbPathway(cellchat)
#计算整合的细胞通信网络 
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat,file = 'HLepicellchat.RDS')
saveRDS(sce.all, "sce.all.HLepi.rds")




#https://mp.weixin.qq.com/s/EdH6gBttQReeYYVevWTHPQ 分组cellchat
#https://mp.weixin.qq.com/s/qgz1hpB9Xj8l5mOlY5CQJA

#直接读取两组的分析结果进行分析及可视化
rm(list = ls())
cellchat_High <- readRDS("cellchat_High.RDS")
cellchat_Low <- readRDS("cellchat_Low.RDS")

#查看两个数据集细胞分群，并检查是否一致：
levels(cellchat_High@idents)
levels(cellchat_Low@idents)
identical(levels(cellchat_High@idents),levels(cellchat_Low@idents))

#合并cellchat对象:
object.list <- list(Low=cellchat_Low,High=cellchat_High)#对照组(NL)在前，比较组(LS)在后，注意顺序
cellchat <- mergeCellChat(object.list,add.names = names(object.list))
cellchat

###########################细胞亚群水平的通讯差异#######################
#1.总体比较：通讯数目与通讯强度差异
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))  #通讯数量间的差异
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")#通讯强度间的差异
plotc <- gg1|gg2
plotc
ggsave(plotc, filename='compareInteractions_low——high.pdf',width = 10,height = 8)
dev.off()

#细胞通讯差异网络图
par(mfrow = c(1,2), xpd=TRUE)
#红线表示比较组通讯较强，蓝线表示对照组通讯较强。线越粗表示通讯变化程度越强。
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")

#细胞通讯差异热图
gg1 <- netVisual_heatmap(cellchat,comparison = c(1,2))
gg2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(1,2))
gg1 + gg2

#比较各个信号通路的总体信息流
gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE,comparison = c(1,2))
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE,comparison = c(1,2))
gg1 + gg2
#纵坐标为配体细胞，横坐标为受体细胞，热图颜色代表通讯概率差异，颜色越深，通讯越强。上侧和右侧的柱子是纵轴和横轴通讯概率差异的累积。左图为细胞间配受体对数目差异，右图为通讯概率差异。
plotc <- gg1|gg2
plotc
ggsave(plotc, filename='rankNet_low——high.pdf',width = 15,height = 8)
dev.off()


###########################信号通路水平的通讯差异#######################
#3.1 组间富集信号通路差异条形图
##基于信息流或互作数对信号通路进行排序
p5 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE) #堆叠
p6 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE) #不堆叠
p5 + p6

#3.2 传出信号通路水平热图
i = 1
pathway.union <- union(object.list[[i]]@netP$pathways,
                       object.list[[i+1]]@netP$pathways)
pathway.union
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], 
                                        pattern = "outgoing", #传出
                                        signaling = pathway.union, 
                                        title = names(object.list)[i], 
                                        width = 5, 
                                        height = 6)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], 
                                        pattern = "outgoing", #传出
                                        signaling = pathway.union, 
                                        title = names(object.list)[i+1], 
                                        width = 5, 
                                        height = 6)
ht1 + ht2
plotc<-ht1 + ht2
plotc
ggsave('pathway_low——high.pdf',width = 15,height = 10)
dev.off()

#3.3 传入信号通路水平热图
ht3 = netAnalysis_signalingRole_heatmap(object.list[[i]], 
                                        pattern = "incoming", #传入
                                        signaling = pathway.union, 
                                        title = names(object.list)[i], 
                                        width = 5, height = 6, 
                                        color.heatmap = "GnBu")
ht4 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], 
                                        pattern = "incoming", #传入
                                        signaling = pathway.union, 
                                        title = names(object.list)[i+1], 
                                        width = 5, height = 6, 
                                        color.heatmap = "GnBu")
ht3 + ht4
draw(ht3 + ht4, ht_gap = unit(0.5, "cm"))
plotc<-ht3 + ht4
ggsave('incoming_low——high.pdf',width = 15,height = 10)
dev.off()

#3.4 总体信号通路水平热图
ht5 = netAnalysis_signalingRole_heatmap(object.list[[i]], 
                                        pattern = "all", #总体
                                        signaling = pathway.union, 
                                        title = names(object.list)[i], 
                                        width = 5, height = 6, 
                                        color.heatmap = "OrRd")
ht6 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], 
                                        pattern = "all", #总体
                                        signaling = pathway.union, 
                                        title = names(object.list)[i+1], 
                                        width = 5, height = 6, 
                                        color.heatmap = "OrRd")
ht5 + ht6
draw(ht5 + ht6, ht_gap = unit(0.5, "cm"))
#纵坐标为信号通路，横坐标为细胞亚群，热图颜色代表信号强度，颜色越深，通讯越强。上侧和右侧的柱子是纵轴和横轴强度的累积。
plotc<-ht5 + ht6
ggsave('all_low——high.pdf',width = 15,height = 10)
dev.off()

#4.配受体对水平通讯差异
#4.1 总配受体对概率差异气泡图
levels(cellchat@idents$joint) #查看细胞亚群
netVisual_bubble(cellchat, 
                 sources.use = 5, 
                 targets.use = c(1:2,4,5,6,7), 
                 comparison = c(1, 2), 
                 angle.x = 45)

#4.2 区分上下调配受体对
p7 <- netVisual_bubble(cellchat, 
                       sources.use = 3, 
                       targets.use = c(1,2,4,5,6,7), 
                       comparison = c(1,2), 
                       max.dataset = 2, 
                       title.name = "Increased signaling in High", 
                       angle.x = 45, 
                       remove.isolate = T) #Increased为比较组通讯概率更强的配受体对信息
p8 <- netVisual_bubble(cellchat, 
                       sources.use = 13,
                       targets.use = c(1,2,4,5,6,7), 
                       comparison = c(1, 2), 
                       max.dataset = 1, 
                       title.name = "Decreased signaling in Low", 
                       angle.x = 45, 
                       remove.isolate = T) #Decreased为对照组通讯概率更强的配受体对信息
p7 + p8

#5.单个/特定信号通路水平差异可视化
#使用网络图：
pathways.show <- c("CXCL")   #选择目标信号通路
weight.max <- getMaxWeight(object.list, 
                           slot.name = c("netP"), 
                           attribute = pathways.show) #控制不同数据集的边权重

par(mfrow = c(1,2), xpd = TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], 
                      signaling = pathways.show, 
                      layout = "circle", 
                      edge.weight.max = weight.max[1], 
                      edge.width.max = 10, 
                      signaling.name = paste(pathways.show, names(object.list)[i]))
}
#使用热图：
pathways.show <- c("CXCL") 
par(mfrow = c(1,2), xpd = TRUE)
ht <- list()
for (i in 1:length(object.list)) {
  ht[[i]] <- netVisual_heatmap(object.list[[i]], 
                               signaling = pathways.show, 
                               color.heatmap = "Reds",
                               title.name = paste(pathways.show, "signaling ",names(object.list)[i]))
}
ComplexHeatmap::draw(ht[[1]] + ht[[2]], ht_gap = unit(0.5, "cm"))

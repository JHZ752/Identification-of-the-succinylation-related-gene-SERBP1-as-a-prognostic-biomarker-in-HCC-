#细胞通讯分析 cellchat
#https://mp.weixin.qq.com/s/csdUsCCWVO-uYwnGw29N6w
#https://mp.weixin.qq.com/s/dJnHROkrJ6bCHgxKjSYwZQ 单细胞全流程之CellChat
#https://mp.weixin.qq.com/s/TIogU5rIshhXhmxyFo-NfQ
#https://mp.weixin.qq.com/s/BzmSrMfG_n7mH0zYiuzS4g  #提取特定基因细胞亚群后富集分析-细胞相互作用
#https://mp.weixin.qq.com/s/Ou6KmGmk2ZS_yK4J3S1kqA   NK细胞耗竭和肿瘤细胞进化轨迹
# 
# devtools::install_github("sqjin/CellChat")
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
setwd("/home/snoopy/MCD/GSE149614单细胞多种评分/4分组后上皮与其他细胞通讯/")

sce.all=readRDS("/home/snoopy/MCD/GSE149614单细胞多种评分/2.提取上皮细胞进行分组差异分析/GSE149614.celltype_NT_scoring.rds")
table(sce.all$celltype)
table(sce.all$tissue)

#提取上皮细胞
table(sce.all$celltype)
sce.epi=sce.all[,sce.all$celltype %in% c("Hepatocyte")]

# 计算 Scoring 的中位数
median_value <- median(sce.epi$Scoring, na.rm = TRUE)
# 根据中位数将样本分组
sce.epi$Group <- ifelse(sce.epi$Scoring > median_value, "High_Epi", "Low_Epi")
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
cellchat <- projectData(cellchat, PPI.human)
# Step4.计算通讯概率，推断细胞通讯网络
##细胞通信网络的推断 
cellchat <- computeCommunProb(object=cellchat,raw.use = TRUE)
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


#直接读取两组的分析结果进行分析及可视化
rm(list = ls())
library(Seurat)
library(BiocGenerics)
library(monocle)
library(tidyverse)
library(patchwork)
library(CellChat)
library(RColorBrewer)
cellchat <- readRDS("HLepicellchat.RDS")
cellchat



#圆圈网络图可视化聚合的细胞间通信网络
cellchatplot<-function(cellchats,layout="circle",file=file){
  groupSize <- as.numeric(table(cellchat@idents))
  par(mfrow = c(1,2), xpd=TRUE) #设置画板
  pdf(paste0(file,"cellchat_num_strength.pdf"),width = 10,height = 5)
  netVisual_circle(cellchat@net$count, vertex.weight = groupSize,
                   weight.scale = T, label.edge= F, 
                   title.name = "Number of interactions")
  netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, 
                   weight.scale = T, label.edge= F, 
                   title.name = "Interaction weights/strength")
  dev.off()
  pathways.show.all<-cellchats@netP$pathways
  dir.create(paste0(file,"/allpathways"))
  for(pathways.show in pathways.show.all){
    vertex.receiver = seq(1,4)# a numeric vector.
    netVisual_aggregate(cellchats, signaling = pathways.show, vertex.receiver = vertex.receiver)
    # Circle plot
    par(mfrow=c(1,1))
    pdf(paste0(file, "/allpathways/", pathways.show, ".pdf"),width = 5,height = 5)
    netVisual_aggregate(cellchats, signaling= pathways.show, layout = layout)
    dev.off()
  }
}
cellchatplot(cellchat, file = "../4分组后上皮与其他细胞通讯/")

#从所有信号通路对聚合细胞-细胞通信网络的信号作用分析 
netAnalysis_signalingRole_heatmap(cellchat, pattern ="incoming",color.heatmap = "GnBu",width = 8,height = 14)

netAnalysis_signalingRole_heatmap(cellchat, pattern ="outgoing",color.heatmap = "OrRd",width = 8,height = 14)




#可视化二维空间中的主要发送者（源）和接收者（目标）
gg1 <- netAnalysis_signalingRole_scatter(cellchat)
gg1 


# 气泡图：关键细胞 vs 其他细胞通讯方向

# 关键细胞发送信号给其他细胞
table(cellchat@idents)
netVisual_bubble(cellchat, 
                 sources.use = which(names(table(cellchat@idents)) == "High_Epi"), 
                 targets.use = which(names(table(cellchat@idents)) != "High_Epi"), 
                 remove.isolate = FALSE)
# 其他细胞发送信号给关键细胞
netVisual_bubble(cellchat, 
                 sources.use = which(names(table(cellchat@idents)) != "High_Epi"),
                 targets.use = which(names(table(cellchat@idents)) == "High_Epi"),
                 remove.isolate = FALSE)



rm(list = ls())
library(Seurat)
library(BiocGenerics)
library(monocle)
library(tidyverse)
library(patchwork)
library(CellChat)
cellchat <- readRDS("HLepicellchat.RDSHLepicellchat.RDS")
cellchat

table(cellchat@idents)
#High_Epi作为配体
High_Epi_ligand <- netVisual_bubble(cellchat, 
                                sources.use = c("High_Epi"), 
                                targets.use = c("T_cell","NK_cell","Monocyte","DC","Marcophage","Endothelial","Fibroblast","B_cell","Plasma"))

table(High_Epi_ligand$data$target)

#Low_Epi作为配体
Low_Epi_ligand <- netVisual_bubble(cellchat, 
                                sources.use = c("Low_Epi"), 
                                targets.use = c("T_cell","NK_cell","Monocyte","DC","Marcophage","Endothelial","Fibroblast","B_cell","Plasma"))

table(Low_Epi_ligand$data$target)


#之后我们分别将ligand和receptor的数据提取合并
####作为配体提供ligand-------------------------------------------------------------
ligand_cellchat <- cbind(as.data.frame(table(High_Epi_ligand$data$target)),
                         as.data.frame(table(Low_Epi_ligand$data$target)))

ligand_cellchat <- ligand_cellchat[,-3]
colnames(ligand_cellchat) <- c('celltype','High_Epi','Low_Epi')
#添加一列计算比例
ligand_cellchat$ratio <- ligand_cellchat$High_Epi/ligand_cellchat$Low_Epi
#取log
ligand_cellchat$ratio <- log2(ligand_cellchat$ratio)

#有了数据就可以作图了，我们使用ggplot2作图
#数据转化一下
library(reshape2)
ligand <-melt(ligand_cellchat, id.vars = c("celltype"), #需保留的不参与聚合的变量列名
              measure.vars = 2:3,#选择需要转化的列
              variable.name = c('group'),#聚合变量的新列名
              value.name = 'number')#聚合值的新列名

#为了区分左右，我们将HC的数据乘以-1
ligand$number <- ifelse(ligand$group=="Low_Epi", ligand$number* -1, ligand$number*1)
ligand$ratio <- c(ligand_cellchat$ratio,ligand_cellchat$ratio)
ligand$ratio_color <- ifelse(ligand$ratio>0, "red", "black")


p_ligand <- ggplot(data=ligand,aes(x=celltype))+
  geom_col(aes(y=number,fill=group))+#柱状图
  geom_point(aes(y=ratio*30,color=ratio_color),shape=16,size=3)+#点，为了坐标轴一致，点乘以30
  theme_bw()+
  scale_y_continuous(name = "# of interaction pairs",#双坐标轴，点的坐标轴是柱子坐标轴/30
                     sec.axis = sec_axis( trans=~./30, name="Log2(# of interaction pairs in High_Epi/\n # of interaction pairs in Low_Epi)"))+
  scale_fill_manual(values = c('#B2182B',"#2166AC"))+
  scale_color_manual(values = c("black",'red'))+#颜色修改
  coord_flip()+#反转
  scale_x_discrete(position = c("top"))+#坐标轴移动
  geom_text(data = ligand[which(ligand$number>0),],aes(y=number,label=abs(number)),
            hjust=1.2, size=4, color='white')+#柱子上添加数字
  geom_text(data = ligand[which(ligand$number<0),],aes(y=number,label=abs(number)),
            hjust=-0.2, size=4, color="white")+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        axis.text = element_text(color="black",size=10),
        legend.position = 'none',
        axis.title.y.right = element_blank())+
  annotate(geom = 'text', label="", x=4, y=-20,size=4,color='#B2182B')+
  annotate(geom = 'text', label="", x=4, y=30,size=4,color='#2166AC')+
  theme(plot.margin = margin(50, 50, 50, 50))
p_ligand 

#左侧添加一个标题，位置需要自己根据实际情况调整
library(grid)
grid.draw(grid.text(label = "Cell types interacting with Malignant\n(providing receptor)", 
                    x = unit(0.05, "npc"), #位置调整
                    y = unit(0.5, "npc"),
                    rot = 90,#角度
                    gp = gpar(fontsize = 12)))#大小

library(ggview)
p_ligand+canvas(width = 8,height = 8)
ggsave("receptor.pdf",width = 8,height = 8)
dev.off()


#-----------------------------------------------------------------------------
#High_Epi作为受体
High_Epi_receptor <- netVisual_bubble(cellchat, 
                                  sources.use = c("T_cell","NK_cell","Monocyte","DC","Marcophage","Endothelial","Fibroblast","B_cell","Plasma"), 
                                  targets.use = c("High_Epi"))
table(High_Epi_receptor$data$source)

#Low_Epi作为受体
Low_Epi_receptor <- netVisual_bubble(cellchat, 
                                  sources.use = c("T_cell","NK_cell","Monocyte","DC","Marcophage","Endothelial","Fibroblast","B_cell","Plasma"), 
                                  targets.use = c("Low_Epi"))
table(Low_Epi_receptor$data$source)

receptor_cellchat <- cbind(as.data.frame(table(High_Epi_receptor$data$source)),
                           as.data.frame(table(Low_Epi_receptor$data$source)))

receptor_cellchat <- receptor_cellchat[,-3]
colnames(receptor_cellchat) <- c('celltype', 'High_Epi','Low_Epi')
#添加一列计算比例
receptor_cellchat$ratio <- receptor_cellchat$High_Epi/receptor_cellchat$Low_Epi
#取log
receptor_cellchat$ratio <- log2(receptor_cellchat$ratio)
#receptor的数据处理和作图与ligand一样，作图注意调整一些细节即可
library(reshape2)
receptor <-melt(receptor_cellchat, id.vars = c("celltype"), #需保留的不参与聚合的变量列名
                measure.vars = 2:3,#选择需要转化的列
                variable.name = c('group'),#聚合变量的新列名
                value.name = 'number')#聚合值的新列名

#为了区分左右，我们将HC的数据乘以-1
receptor$number <- ifelse(receptor$group=="Low_Epi", receptor$number* -1, receptor$number*1)
receptor$ratio <- c(receptor_cellchat$ratio,receptor_cellchat$ratio)
receptor$ratio_color <- ifelse(receptor$ratio>0, "red", "black")


p_receptor <- ggplot(data=receptor,aes(x=celltype))+
  geom_col(aes(y=number,fill=group))+#柱状图
  geom_point(aes(y=ratio*30,color=ratio_color),shape=16,size=3)+#点，为了坐标轴一致，点乘以30
  theme_bw()+
  scale_y_continuous(name = "# of interaction pairs",#双坐标轴，点的坐标轴是柱子坐标轴/30
                     sec.axis = sec_axis( trans=~./30, name="Log2(# of interaction pairs in High_Epi/\n # of interaction pairs in Low_Epi)"))+
  scale_fill_manual(values = c('#B2182B',"#2166AC"))+
  scale_color_manual(values = c("black",'red'))+#颜色修改
  coord_flip()+#反转
  scale_x_discrete(position = c("top"))+#坐标轴移动
  geom_text(data = receptor[which(receptor$number>0),],aes(y=number,label=abs(number)),
            hjust=1.2, size=4, color='white')+#柱子上添加数字
  geom_text(data = receptor[which(receptor$number<0),],aes(y=number,label=abs(number)),
            hjust=-0.2, size=4, color="white")+
  theme(panel.grid.major=element_blank(),
        panel.grid.minor=element_blank(),
        legend.title = element_blank(),
        axis.text = element_text(color="black",size=10),
        legend.position = 'none',
        axis.title.y.right = element_blank())+
  annotate(geom = 'text', label="", x=3, y=-40,size=4,color='#B2182B')+
  annotate(geom = 'text', label="", x=3, y=40,size=4,color='#2166AC')+
  theme(plot.margin = margin(50, 50, 50, 50))
p_receptor
#左侧添加一个标题，位置需要自己根据实际情况调整
library(grid)
grid.draw(grid.text(label = "Cell types interacting with Malignant\n(providing ligand)", 
                    x = unit(0.05, "npc"), #位置调整
                    y = unit(0.5, "npc"),
                    rot = 90,#角度
                    gp = gpar(fontsize = 12)))#大小
library(ggview)
p_receptor+canvas(width = 8,height = 8)

ggsave("providing.pdf",width = 8,height = 8)
dev.off()


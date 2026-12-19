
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


##Cell-cell communication analysis-------------------------------
library(Seurat)
library(BiocGenerics)
library(monocle)
library(tidyverse)
library(patchwork)
library(CellChat)

sce=qread("/GSE149614.celltype_NT_scoring.qs")

table(sce$celltype)
table(sce$tissue)

# #Extract tumor cells.
sce=sce[,sce$tissue %in% c("T")]

# Calculate the median of Scoring.
median_value <- median(sce$Scoring, na.rm = TRUE)
# Assign samples to groups based on the median score.
sce$Group <- ifelse(sce$Scoring > median_value, "High", "Low")
table(sce$Group)

#Extract group assignments.
sce_High<-subset(sce,Group=="High")
table(sce_High$celltype)

sce_Low<-subset(sce,Group=="Low")
table(sce_Low$celltype)
saveRDS(sce_High,file = 'sce_High.RDS')
saveRDS(sce_Low,file = 'sce_Low.RDS')



#Run CellChat separately for each group.
library(Seurat)
library(BiocGenerics)
library(monocle)
library(tidyverse)
library(patchwork)
library(CellChat)
##Analyze the High group first.
# Step 1. Create a CellChat object.
sce_High<-readRDS("sce_High.RDS")
cellchat <- createCellChat(object=sce_High@assays$RNA@data,
                           meta = sce_High@meta.data,
                           group.by='celltype')
levels(cellchat@idents) #Display the current cell groups.
groupSize <- as.numeric(table(cellchat@idents)) #Number of cells in each subpopulation

# # #Set the ligand-receptor interaction database. 
cellchatDB <- CellChatDB.human  
#showDatabaseCategory(CellChatDB) #View the pie chart showing the composition of the database.
#Use all database categories for cell-cell communication analysis.
CellChatDB.use = cellchatDB
cellchat@DB = CellChatDB.use
#Use only a subset of CellChatDB for cell-cell communication analysis. 
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")#Select a signaling category for analysis. Other options include ECM-Receptor and Cell-Cell Contact. 
#cellchat@DB <CellChatDB.use 
# Step 3. Process the expression data.
cellchat <- subsetData(cellchat)
# Use the future package for parallel processing and adjust the number of workers to the available resources.
future::plan("multisession", workers = 30) # do parallel
# Identify marker genes.
cellchat <- identifyOverExpressedGenes(cellchat)
# Identify marker genes involved in interactions between cell types.
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- CellChat::smoothData(cellchat, adj = PPI.human)
# Step 4. Calculate communication probabilities and infer the cell-cell communication network.
##Infer the cell-cell communication network. 
cellchat <- CellChat::computeCommunProb(cellchat, raw.use = FALSE)
#Skip filtering here. Removing small cell subpopulations could make the datasets inconsistent and prevent downstream analysis.
#cellchat <- filterCommunication(cellchat, min.cells = 10)
# Step 5. Extract the predicted cell-cell communication network as a data frame.
df.net <- subsetCommunication(cellchat)
#Infer cell-cell communication at the signaling pathway level. 
cellchat <- computeCommunProbPathway(cellchat)
#Compute the aggregate cell-cell communication network. 
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat,file = 'cellchat_High.RDS')

##Next, analyze the Low group.
# Step 1. Create a CellChat object.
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
levels(cellchat@idents) #Display the current cell groups.
groupSize <- as.numeric(table(cellchat@idents)) #Number of cells in each subpopulation

# # #Set the ligand-receptor interaction database. 
cellchatDB <- CellChatDB.human  
#showDatabaseCategory(CellChatDB) #View the pie chart showing the composition of the database.
#Use all database categories for cell-cell communication analysis.
CellChatDB.use = cellchatDB
cellchat@DB = CellChatDB.use
#Use only a subset of CellChatDB for cell-cell communication analysis. 
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")#Select a signaling category for analysis. Other options include ECM-Receptor and Cell-Cell Contact. 
#cellchat@DB <CellChatDB.use 
# Step 3. Process the expression data.
cellchat <- subsetData(cellchat)
# Use the future package for parallel processing and adjust the number of workers to the available resources.
future::plan("multisession", workers = 30) # do parallel
# Identify marker genes.
cellchat <- identifyOverExpressedGenes(cellchat)
# Identify marker genes involved in interactions between cell types.
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- CellChat::smoothData(cellchat, adj = PPI.human)
# Step 4. Calculate communication probabilities and infer the cell-cell communication network.
##Infer the cell-cell communication network. 
cellchat <- CellChat::computeCommunProb(cellchat, raw.use = FALSE)
#Skip filtering here. Removing small cell subpopulations could make the datasets inconsistent and prevent downstream analysis.
#cellchat <- filterCommunication(cellchat, min.cells = 10)
# Step 5. Extract the predicted cell-cell communication network as a data frame.
df.net <- subsetCommunication(cellchat)
#Infer cell-cell communication at the signaling pathway level. 
cellchat <- computeCommunProbPathway(cellchat)
#Compute the aggregate cell-cell communication network. 
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat,file = 'cellchat_Low.RDS')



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

sce.epi=qread("sce.epi.adjust.qs")
#Extract epithelial cells.

#Transfer the CNV-based epithelial cell group labels back to the full dataset.
sce.epi$new_celltype<-sce.epi$Group
table(sce.epi$new_celltype)
colnames(sce.epi@meta.data)
sce.epi_meta=sce.epi@meta.data[,c("orig.ident","nCount_RNA","nFeature_RNA","patients","stage","tissue","new_celltype")]  #The barcode is the cell name.
sce.epi@meta.data<-sce.epi_meta

#Load the file containing all cells.
table(sce.all$celltype)
sce.all$Major_celltype<-sce.all$celltype
sce.all_meta=sce.all@meta.data[,c("orig.ident","nCount_RNA","nFeature_RNA","patients","stage","tissue","Major_celltype")]  #The barcode is the cell name.
sce.all@meta.data<-sce.all_meta

Idents(sce.epi)='new_celltype'
Idents(sce.all)='Major_celltype'
Idents(sce.all,cells=colnames(sce.epi))<-Idents(sce.epi)
#Assign a new name.
sce.all$New_celltype<-Idents(sce.all)
table(sce.all$New_celltype)
sce.all$celltype<-sce.all$New_celltype
sce.all$New_celltype<-NULL
sce.all$Major_celltype<-NULL
table(sce.all$celltype)

# ##Analyze communication across all cells without splitting the dataset into groups-------------------------------
library(Seurat)
library(BiocGenerics)
library(monocle)
library(tidyverse)
library(patchwork)
library(CellChat)

# Step 1. Create a CellChat object.
cellchat <- createCellChat(object=sce.all@assays$RNA@data,
                           meta = sce.all@meta.data,
                           group.by='celltype')
levels(cellchat@idents) #Display the current cell groups.
groupSize <- as.numeric(table(cellchat@idents)) #Number of cells in each subpopulation

# # #Set the ligand-receptor interaction database. 
cellchatDB <- CellChatDB.human  
#showDatabaseCategory(CellChatDB) #View the pie chart showing the composition of the database.
#Use all database categories for cell-cell communication analysis.
CellChatDB.use = cellchatDB
cellchat@DB = CellChatDB.use
#Use only a subset of CellChatDB for cell-cell communication analysis. 
#CellChatDB.use <- subsetDB(CellChatDB, search = "Secreted Signaling")#Select a signaling category for analysis. Other options include ECM-Receptor and Cell-Cell Contact. 
#cellchat@DB <CellChatDB.use 
# Step 3. Process the expression data.
cellchat <- subsetData(cellchat)
# Use the future package for parallel processing and adjust the number of workers to the available resources.
future::plan("multisession", workers = 30) # do parallel
# Identify marker genes.
cellchat <- identifyOverExpressedGenes(cellchat)
# Identify marker genes involved in interactions between cell types.
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- CellChat::smoothData(cellchat, adj = PPI.human)
# Step 4. Calculate communication probabilities and infer the cell-cell communication network.
##Infer the cell-cell communication network. 
cellchat <- CellChat::computeCommunProb(cellchat, raw.use = FALSE)
#Skip filtering here. Removing small cell subpopulations could make the datasets inconsistent and prevent downstream analysis.
#cellchat <- filterCommunication(cellchat, min.cells = 10)
# Step 5. Extract the predicted cell-cell communication network as a data frame.
df.net <- subsetCommunication(cellchat)
write.csv(df.net,"df.net.csv")
#Infer cell-cell communication at the signaling pathway level. 
cellchat <- computeCommunProbPathway(cellchat)
#Compute the aggregate cell-cell communication network. 
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
saveRDS(cellchat,file = 'HLepicellchat.RDS')
saveRDS(sce.all, "sce.all.HLepi.rds")



#Load the results for both groups for analysis and visualization.
rm(list = ls())
cellchat_High <- readRDS("cellchat_High.RDS")
cellchat_Low <- readRDS("cellchat_Low.RDS")

#Compare the cell group labels in the two datasets and check that they match.
levels(cellchat_High@idents)
levels(cellchat_Low@idents)
identical(levels(cellchat_High@idents),levels(cellchat_Low@idents))

#Merge the CellChat objects.
object.list <- list(Low=cellchat_Low,High=cellchat_High)#Keep the control group (NL) first and the comparison group (LS) second.
cellchat <- mergeCellChat(object.list,add.names = names(object.list))
cellchat

###########################Differences in communication between cell subpopulations#######################
#1. Compare the overall number and strength of interactions.
gg1 <- compareInteractions(cellchat, show.legend = F, group = c(1,2))  #Difference in interaction counts
gg2 <- compareInteractions(cellchat, show.legend = F, group = c(1,2), measure = "weight")#Difference in interaction strength
plotc <- gg1|gg2
plotc
ggsave(plotc, filename='compareInteractions_low——high.pdf',width = 10,height = 8)
dev.off()

#Plot the differential communication network.
par(mfrow = c(1,2), xpd=TRUE)
#Red edges indicate stronger communication in the comparison group and blue edges indicate stronger communication in the control group. Thicker edges indicate larger changes.
netVisual_diffInteraction(cellchat, weight.scale = T)
netVisual_diffInteraction(cellchat, weight.scale = T, measure = "weight")

#Plot a heatmap of differences in cell-cell communication.
gg1 <- netVisual_heatmap(cellchat,comparison = c(1,2))
gg2 <- netVisual_heatmap(cellchat, measure = "weight",comparison = c(1,2))
gg1 + gg2

#Compare the overall information flow of each signaling pathway.
gg1 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE,comparison = c(1,2))
gg2 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE,comparison = c(1,2))
gg1 + gg2
#Rows represent ligand-expressing cells and columns represent receptor-expressing cells. Heatmap colors show differences in communication probability, with darker shades indicating stronger communication. The bars above and to the right summarize the differences by column and row. The left panel compares ligand-receptor pair counts and the right panel compares communication probabilities.
plotc <- gg1|gg2
plotc
ggsave(plotc, filename='rankNet_low——high.pdf',width = 15,height = 8)
dev.off()


###########################Differences in communication at the signaling pathway level#######################
#3.1 Plot differences in signaling pathway enrichment between groups as bar charts.
##Rank signaling pathways by information flow or interaction count.
p5 <- rankNet(cellchat, mode = "comparison", stacked = T, do.stat = TRUE) #Stacked bars
p6 <- rankNet(cellchat, mode = "comparison", stacked = F, do.stat = TRUE) #Unstacked bars
p5 + p6

#3.2 Heatmap of outgoing signaling by pathway
i = 1
pathway.union <- union(object.list[[i]]@netP$pathways,
                       object.list[[i+1]]@netP$pathways)
pathway.union
ht1 = netAnalysis_signalingRole_heatmap(object.list[[i]], 
                                        pattern = "outgoing", #Outgoing signaling
                                        signaling = pathway.union, 
                                        title = names(object.list)[i], 
                                        width = 5, 
                                        height = 6)
ht2 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], 
                                        pattern = "outgoing", #Outgoing signaling
                                        signaling = pathway.union, 
                                        title = names(object.list)[i+1], 
                                        width = 5, 
                                        height = 6)
ht1 + ht2
plotc<-ht1 + ht2
plotc
ggsave('pathway_low——high.pdf',width = 15,height = 10)
dev.off()

#3.3 Heatmap of incoming signaling by pathway
ht3 = netAnalysis_signalingRole_heatmap(object.list[[i]], 
                                        pattern = "incoming", #Incoming signaling
                                        signaling = pathway.union, 
                                        title = names(object.list)[i], 
                                        width = 5, height = 6, 
                                        color.heatmap = "GnBu")
ht4 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], 
                                        pattern = "incoming", #Incoming signaling
                                        signaling = pathway.union, 
                                        title = names(object.list)[i+1], 
                                        width = 5, height = 6, 
                                        color.heatmap = "GnBu")
ht3 + ht4
draw(ht3 + ht4, ht_gap = unit(0.5, "cm"))
plotc<-ht3 + ht4
ggsave('incoming_low——high.pdf',width = 15,height = 10)
dev.off()

#3.4 Heatmap of overall signaling by pathway
ht5 = netAnalysis_signalingRole_heatmap(object.list[[i]], 
                                        pattern = "all", #Overall signaling
                                        signaling = pathway.union, 
                                        title = names(object.list)[i], 
                                        width = 5, height = 6, 
                                        color.heatmap = "OrRd")
ht6 = netAnalysis_signalingRole_heatmap(object.list[[i+1]], 
                                        pattern = "all", #Overall signaling
                                        signaling = pathway.union, 
                                        title = names(object.list)[i+1], 
                                        width = 5, height = 6, 
                                        color.heatmap = "OrRd")
ht5 + ht6
draw(ht5 + ht6, ht_gap = unit(0.5, "cm"))
#Rows represent signaling pathways and columns represent cell subpopulations. Darker colors indicate stronger signaling. The bars above and to the right show total signaling strength by column and row.
plotc<-ht5 + ht6
ggsave('all_low——high.pdf',width = 15,height = 10)
dev.off()

#4. Differences in communication at the ligand-receptor pair level
#4.1 Bubble plot of differences in communication probability across all ligand-receptor pairs
levels(cellchat@idents$joint) #Inspect the cell subpopulations.
netVisual_bubble(cellchat, 
                 sources.use = 5, 
                 targets.use = c(1:2,4,5,6,7), 
                 comparison = c(1, 2), 
                 angle.x = 45)

#4.2 Distinguish upregulated and downregulated ligand-receptor pairs.
p7 <- netVisual_bubble(cellchat, 
                       sources.use = 3, 
                       targets.use = c(1,2,4,5,6,7), 
                       comparison = c(1,2), 
                       max.dataset = 2, 
                       title.name = "Increased signaling in High", 
                       angle.x = 45, 
                       remove.isolate = T) #Increased lists ligand-receptor pairs with higher communication probabilities in the comparison group.
p8 <- netVisual_bubble(cellchat, 
                       sources.use = 13,
                       targets.use = c(1,2,4,5,6,7), 
                       comparison = c(1, 2), 
                       max.dataset = 1, 
                       title.name = "Decreased signaling in Low", 
                       angle.x = 45, 
                       remove.isolate = T) #Decreased lists ligand-receptor pairs with higher communication probabilities in the control group.
p7 + p8

#5. Visualize differences in individual signaling pathways.
#Use network plots.
pathways.show <- c("CXCL")   #Select the signaling pathway of interest.
weight.max <- getMaxWeight(object.list, 
                           slot.name = c("netP"), 
                           attribute = pathways.show) #Set a common edge weight scale across datasets.

par(mfrow = c(1,2), xpd = TRUE)
for (i in 1:length(object.list)) {
  netVisual_aggregate(object.list[[i]], 
                      signaling = pathways.show, 
                      layout = "circle", 
                      edge.weight.max = weight.max[1], 
                      edge.width.max = 10, 
                      signaling.name = paste(pathways.show, names(object.list)[i]))
}
#Use heatmaps.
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

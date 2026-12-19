rm(list = ls())       # Clear the workspace.
gc()  # Run garbage collection to free memory.
getwd()

  library(SeuratObject, lib.loc = .Library)
  library(Seurat, lib.loc = .Library)
  library(tidyverse)
  library(Matrix)
  library(stringr)
  library(dplyr)
  library(patchwork)
  library(ggplot2)
  library(SingleR)
  library(CCA)
  library(clustree)
  library(cowplot)
  library(monocle)
  library(tidyverse)
  library(SCpubr)
  library(UCell)
  library(GSVA)
  library(data.table)
  library(irGSEA)
  library(GSEABase)
  library(harmony)
  library(plyr)
  library(readxl)
  library(AUCell)
  library(clusterProfiler)
  library(randomcoloR)
  library(ggpubr)
  library(DoubletFinder) #For doublet detection
  library(stringr)  
  library(tidydr)
  library(Nebulosa)
  library(qs)

gc()
sce.all=qread("sce.celltype.qs")
table(sce.all$celltype)
table(sce.all$tissue)

# #Plot all cell populations using the SCP package.
# #Activate the SCP environment first.
library(SCP)

p1<-CellDimPlot(
  srt = sce.all,
  group.by = c("celltype"),
  reduction = "UMAP",  theme_use = "theme_blank"
)
p1
library(ggview)
p1+canvas(width = 6,height = 6)
ggsave(p1,filename="celltype_UMAP.pdf",width = 6,height = 6)
dev.off()

sce.all$tissue <- factor(sce.all$tissue, levels = c("N", "T"))
p1 <- SCP::CellDimPlot(
  srt = sce.all,
  group.by = "tissue",
  reduction = "UMAP",
  theme_use = "theme_blank",
  # legend.position = "none"
)
p1+canvas(width = 6,height = 6)
ggsave(p1,filename="celltype_tissue_UMAP.pdf",width = 6,height = 6)
dev.off()

# #Gene expression
# FeatureDimPlot(
#   srt = sce.all, features = c("ALB"),
#   reduction = "TSNE",
#   theme_use = "theme_blank"
# )


### Scoring with five methods---------------------------
### Read the gene list.
geneset=read.table('./71SRGs.txt',header = T,check.names = F,sep = '\t')
geneset=list(geneset$SRGs)
names(geneset)='SRGs'

gc()


## 1. AUCell scoring
cells_rankings <- AUCell_buildRankings(sce.all@assays$RNA@data,  nCores=10, plotStats=TRUE) 

cells_AUC <- AUCell_calcAUC(geneset, cells_rankings,nCores =10, aucMaxRank=nrow(cells_rankings)*0.1)

aucs <- as.numeric(getAUC(cells_AUC)['SRGs', ])
gc()

## 2. UCell and singscore scoring
sce.all <- irGSEA.score(object = sce.all, assay = "RNA",
                        slot = "data", seeds = 123, ncores = 10,
                        msigdb = F,
                        custom = T, geneset = geneset,
                        method = c('UCell','singscore'),
                        kcdf = 'Gaussian')

uc <- as.data.frame(t(SeuratObject::LayerData(
  sce.all, assay = "UCell", layer = "scale.data"
)))
uc<-as.data.frame(t(uc))
singscore <- as.data.frame(t(SeuratObject::LayerData(
  sce.all, assay = "singscore", layer = "scale.data"
)))
singscore<-as.data.frame(t(singscore))
## 3. Run ssGSEA with the updated GSVA package
# Retrieve normalized RNA expression while preserving the sparse matrix format.
exp <- sce.all@assays$RNA@data
invisible(gc())

serial <- BiocParallel::SerialParam()

if ("ondisk" %in% names(formals(GSVA::ssgseaParam))) {
  # Newer versions with on-disk processing support
  param <- GSVA::ssgseaParam(
    exp, geneset, normalize = TRUE, ondisk = "yes"
  )
  scores <- GSVA::gsva(param, BPPARAM = serial)
} else {
  # Versions with the updated interface but no support for on-disk processing
  batch_size <- 300L
  cells <- seq_len(ncol(exp))
  batches <- split(cells, ceiling(cells / batch_size))
  
  score_parts <- lapply(batches, function(i) {
    block <- as.matrix(exp[, i, drop = FALSE])
    param <- GSVA::ssgseaParam(block, geneset, normalize = FALSE)
    GSVA::gsva(param, verbose = FALSE, BPPARAM = serial)
  })
  
  scores <- do.call(cbind, score_parts)
  scores <- scores[, colnames(exp), drop = FALSE]
  
  # Normalize after merging so that all cells share the same scale.
  score_range <- diff(range(scores))
  if (!is.finite(score_range) || score_range <= 0) {
    stop("得分含无效值或没有变异，请检查表达矩阵和基因集。")
  }
  scores <- scores / score_range
}

# After transposition, rows represent cells and columns represent gene sets.
ssgsea <- as.data.frame(t(as.matrix(scores)))
dim(ssgsea)

# 5. Use the built-in AddModuleScore function
sce.all=AddModuleScore(sce.all,features = geneset,name = 'Add')

# Combine the scores.
score=data.frame(AUCell=aucs,UCell=uc$V1,singscore=singscore$V1,ssgsea=ssgsea$SRGs,Add=sce.all$Add1)

# Standardize the scores.
score<- scale(score)

# Rescale each score to the range [0, 1].

normalize=function(x){
  return((x-min(x))/(max(x)-min(x)))}

score=apply(score, 2, normalize)
score=as.data.frame(score)
score$Scoring=rowSums(score)
colnames(sce.all@meta.data)

sce.all$Add1=NULL

# Review how the scores are added to the metadata. 
sce.all@meta.data=cbind(sce.all@meta.data,score)

save(score, file = 'GSE149614score_NT.Rdata')
qsave(sce.all, "GSE149614.celltype_NT_scoring.qs")



###Start plotting
load('GSE149614score_NT.Rdata')
sce.all=qread("GSE149614.celltype_NT_scoring.qs")
library(RColorBrewer) 
library(viridis)
library(wesanderson)
library(ggview)

n <- 10
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
pie(rep(1,n), col=sample(col_vector, n))
color = grDevices::colors()[grep('gr(a|e)y', grDevices::colors(), invert = T)]
pie(rep(6,n), col=sample(color, n))
col_vector
col_vector =c(wes_palette("Darjeeling1"), wes_palette("GrandBudapest1"), wes_palette("Cavalcanti1"), wes_palette("GrandBudapest2"), wes_palette("FantasticFox1"))
pal <- wes_palette("Zissou1", 12, type = "continuous")
pal
pal2 <- wes_palette("Zissou1", 5, type = "continuous")
pal[3:12]
dev.off()



Idents(sce.all) <- sce.all$celltype
p1 <- DotPlot(
  sce.all,
  features = colnames(score)
) +
  RotatedAxis() +
  scale_colour_gradientn(
    colours = rev(brewer.pal(n = 11, name = "RdBu"))
  ) +
  labs(
    title = "SRGs score",
    x = "",
    y = ""
  ) +
  theme(
    axis.text.x = element_text(
      angle = 45,
      face = "italic",
      hjust = 1
    ),
    axis.text.y = element_text(face = "bold"),
    legend.position = "right",
    
    # Add a black border around the plot panel.
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 1
    )
  )
p1
# Preview the plot dimensions.
p1 + canvas(width = 10, height = 5)
# Save the figure.
ggsave(
  filename = "GSE149614score_NT_dotplot.pdf",
  plot = p1,
  width = 10, height = 5
)


p2<-VlnPlot(sce.all,features = colnames(score),split.by = 'tissue')
p2
library(ggview)
p2+canvas(width = 15,height = 12)
ggsave(p2,filename="6score_NT_VlnPlot.pdf",width = 15,height = 12)
dev.off()

library(viridis)
FeaturePlot(sce.all,features = 'Scoring',split.by = 'tissue',
            cols = magma(10),label = T,reduction = 'tsne')


#Custom t-SNE plot
dat<- data.frame(sce.all@meta.data, 
                 sce.all@reductions$tsne@cell.embeddings) #t-SNE coordinates
#colnames(dat)[ncol(dat)]= "celltype"                 
class_avg <- dat %>%
  group_by(celltype) %>%
  summarise(
    tSNE_1 = median(tSNE_1),
    tSNE_2 = median(tSNE_2)
  )##Calculate the center of each cell type for plotting.
library(ggpubr)
library(RColorBrewer)

p3<-ggplot(dat, aes(tSNE_1, tSNE_2))  +
  geom_point(aes(colour  = Scoring)) + 
  scale_colour_gradientn(colours = rev(brewer.pal(n = 10, name = "RdBu")))+
  ggrepel::geom_label_repel(aes(label = celltype),
                            data = class_avg,
                            label.size = 0,
                            segment.color = NA)+
  theme(legend.position = "none") + theme_bw()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())  
p3
ggsave(p3,filename="score_NT_TSNE2.pdf",width = 8,height = 8)
dev.off()




## Test for statistical significance.
rt=sce.all@meta.data

library(ggsci)
library(ggplot2)
library(ggpubr)
p4<-ggviolin(
  rt,
  x = "celltype",
  y = "Scoring",
  color = "black",
  palette = c("#2e74a0","#bf3d3d"), #Violin fill colors
  fill = "tissue",
  xlab = "",
  ylab = "Scoring"
) +
  stat_compare_means(
    aes(group =tissue),
    label = "p.signif", 
    method = "wilcox.test",
    hide.ns = F,
    size = 4.5
  ) +
  theme(axis.text.x = element_text(
    angle = 45,
    hjust = 1,
    vjust = 1
  )) 
p4
ggsave(p4,filename="score_violin_NT.pdf",width = 12,height = 8)
dev.off()


# Calculate the median of Scoring.
median_value <- median(sce.all$Scoring, na.rm = TRUE)

# Group cells by the median score.
sce.all$Group <- ifelse(sce.all$Scoring > median_value, "High", "Low")

#Figure A. t-SNE plot
pdf(file = "TSEN_NT_Scoring.pdf",width =6,height = 5.5)
p2<-DimPlot(sce.all, reduction = "tsne", group.by = "Group",raster=FALSE,label = F, cols =  c("#bf3d3d","#2e74a0"),
            label.size = 3.5,pt.size = 1)+theme_classic()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
p2
dev.off()


gc()
sce.all=qread("GSE149614.celltype_NT_scoring.qs")

#UMAP plot
table(sce.all$celltype)
Idents(sce.all)<-sce.all$celltype
mycolors=c("#1f78b4","#fdbf6f","#fb9a99","#cab2d6","#a6cee3","#b2df8a","#e31a1c","#33a02c","#ff7f00","#6a3d9a")
names(mycolors) <- c('Epithelial','T/NK cell','Macrophage','Monocyte',"Endothelial cell","Fibroblast",'B cell',"DC","Plasma")        
p1<-DimPlot(sce.all, reduction = "umap",group.by = "celltype",cols = mycolors,pt.size = 0.5,
            label = F,label.box = F,label.size = 3,repel = F) + 
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid=element_blank(), # Remove grid lines.
        legend.position = 'right',
        legend.text = element_text(size = 16, color = 'black'),  #Size of the legend labels on the right
        legend.title = element_text(size = 16, color = 'black'),
        #panel.border = element_rect(fill=NA,color="black", size=1, linetype="solid")#Panel border
  )
p1
library(ggview)
p1+canvas(width = 6,height = 5)
ggsave(p1,filename="UMAP_nolabel.pdf",width = 6,height = 5)
dev.off()

#Marker gene plot
#Extract the data for a custom plot.
# Inspect the column names in the Seurat object's metadata.
table(sce.all$celltype)
# Set the cell identities to the values in the 'celltype' column.
Idents(sce.all) <- 'celltype'
# Define the existing marker gene sets.
featureSets <- list(
  'B cell' = c("CD79A", "CD19","MS4A1"),
  DC = c("XCR1","LGALS2","CLEC9A"),
  'Endothelial cell' = c('PECAM1', 'CLDN5', 'CDH5'),
  Fibroblast = c("COL1A2","DCN","ACTA2"),
  Epithelial = c('ALB',"AMBP","ARG1"),
  Macrophage = c('CD68',"CD163" ,'C1QA'),
  Monocyte = c('LYZ', 'S100A9',"S100A8"),
  Plasma = c("JCHAIN", "IGHG1","MZB1"),
  'T/NK cell' = c("CD3D","CD3E","GNLY")
)

# Combine all marker genes into one vector for ordering later.
all_genes <- unlist(featureSets)

# Create a dot plot using DotPlot.
p <- DotPlot(
  sce.all,
  features = featureSets  # Use the gene sets defined above.
) + 
  RotatedAxis() +  # Rotate the x-axis labels.
  theme(axis.text.x = element_text(size = 8))  # Adjust the x-axis text size.
p
dev.off()  # Close the graphics device.

# Extract the dot plot data for custom plotting.
result_data <- p$data  # Extract the data from the ggplot object.

# Inspect the column names.
colnames(result_data)

# Restructure the data frame.
result_data <- data.frame(
  Function = result_data$feature.groups,  # Function or cell type associated with the gene
  Gene = result_data$features.plot,       # Gene name
  Group = result_data$id,                # Sample or cell group
  AvgExpr = result_data$avg.exp.scaled,  # Scaled average expression
  PctExpr = result_data$pct.exp          # Percentage of cells expressing the gene
)

# Check the range of average expression values.
range(result_data$AvgExpr)

# Set the factor levels of Function and Gene to preserve the plotting order.
result_data$Function <- factor(result_data$Function, levels = names(featureSets))
result_data$Gene <- factor(result_data$Gene, levels = rev(all_genes))  # Use rev to reverse the order.

# Inspect the distribution of Group.
table(result_data$Group)

# Print the unique Group names to define the factor levels.
dput(unique(result_data$Group))

# Reorder the cell types using the unique Group names obtained above.
result_data$Group <- factor(result_data$Group, 
                            levels = dput(names(featureSets)))

# Create a custom dot plot with ggplot2.
p1<-ggplot(result_data, aes(
  y = Group,         # Show cell types or groups on the y-axis.
  x = Gene,          # Show genes on the x-axis.
  color = AvgExpr,   # Map average expression to color.
  size = PctExpr     # Map the percentage of expressing cells to point size.
)) +
  geom_point() +  # Draw the points.
  # Set the color gradient using the reversed RdBu palette.
  scale_color_gradientn(
    colours = rev(RColorBrewer::brewer.pal(n = 10, name = "RdBu")),
    guide = guide_colorbar(ticks.colour = "black", frame.colour = "black"),
    name = "Relative\nExpression"  # Legend title
  ) +
  # Set the point size range and legend.
  scale_size_continuous(
    name = "Percentage\nExpressed",  # Legend title
    range = c(0, 6)                 # Point size range
  ) +
  # Arrange facets horizontally by function or cell type.
  facet_grid(
    . ~ Function,          # Horizontal facets
    scales = "free_x",     # Allow each facet to have its own x-axis scale.
    space = "free_x"       # Allow facet widths to vary with the x-axis scale.
  ) +  
  # Use a minimal theme.
  theme_minimal() +
  # Remove axis titles.
  xlab("") + 
  ylab("") +
  # Customize the theme.
  theme(
    axis.text.x = element_text(
      angle = 90,         # Rotate the x-axis labels by 90 degrees.
      hjust = 1,          # Horizontal alignment
      vjust = 0.5         # Vertical alignment
    ),  
    panel.border = element_rect(fill = NA),  # Panel border
    panel.grid.major = element_blank(),  # Remove major grid lines.
    panel.grid.minor = element_blank(),  # Remove minor grid lines.
    # strip.background = element_rect(fill = "white"),  # Facet strip background (commented out)
    strip.background = element_rect(fill = "#1E5FA3"),  # Set the facet strip background to light green.
    strip.text = element_text(face = "bold",color = "white"),  # Use bold text for facet labels.
    panel.background = element_rect(fill = "white"),  # Set the panel background to white.
    plot.background = element_rect(fill = "white")   # Set the plot background to white.
  )
p1
library(ggview)
p1+canvas(width = 10,height = 3.5)
ggsave(p1,filename="maker_dotlpot2.pdf",width = 10,height = 3.5)
# Close the graphics device.
dev.off()


##Cell proportion plots
#Plot cell proportions and counts by patient sample and tissue type.
table(sce.all$patients)
table(sce.all$celltype)
# Order the cell type labels by cell count, from lowest to highest.
sce.all$celltype <- factor(sce.all$celltype, 
                           levels = c("B cell","Plasma","DC","Fibroblast","Monocyte","Endothelial cell","Macrophage","Epithelial","T/NK cell"))

seu_sel <- sce.all
seu_sel$Sample <- seu_sel$patients

spc_freq_df1 <- as.data.frame(prop.table(table(seu_sel$Sample, seu_sel$celltype), margin = 2))
colnames(spc_freq_df1) <- c("Sample", "major_celltype", "Freq")

spc_freq_df2 <- as.data.frame(prop.table(table(seu_sel$tissue, seu_sel$celltype), margin = 2))
colnames(spc_freq_df2) <- c("Tissue", "major_celltype", "Freq")
mycolors <-c('#E64A35','#4DBBD4' ,'#01A187'  ,'#6BD66B','#3C5588'  ,'#F29F80'  ,
             '#8491B6','#91D0C1','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
             '#739B57','#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
)
p1 <- ggplot(spc_freq_df1) +   
  geom_bar(aes(x = major_celltype, y= Freq*100, fill = Sample),stat = "identity",width = 0.7,size = 0.5)+  
  theme_classic() +  
  labs(x='',y = 'Percentage(%)')+  
  coord_flip()+  
  scale_fill_manual(values = mycolors)+  
  theme(axis.text = element_text(size=20,color = "black"),        
        axis.text.x = element_text(angle = 45,hjust = 1),        
        # axis.text.y= element_blank(),        
        # axis.ticks.y = element_blank(),        
        axis.title = element_text(size=22),        
        legend.text = element_text(size = 12))+
  guides(fill=guide_legend(title ="Patients"))
p1
p2 <- ggplot(spc_freq_df2) +   
  geom_bar(aes(x = major_celltype, y= Freq*100, fill = Tissue),
           stat = "identity",width = 0.7,size = 0.5,colour = '#222222')+   
  theme_classic() +  labs(x='',y = 'Percentage(%)')+ 
  coord_flip()+  scale_fill_manual(values = c("brown","#377eb8"))+  
  theme(axis.text = element_text(size=20,color = "black"),       
        axis.text.x = element_text(angle = 45,hjust = 1),        
        axis.text.y= element_blank(),        
        axis.ticks.y = element_blank(),        
        axis.title = element_text(size=22),        
        legend.text = element_text(size = 12))+guides(fill=guide_legend(title ="Tissue"))        
options(repr.plot.width=10)
p2
spc_freq_df3 <- as.data.frame(table(seu_sel$celltype))
spc_freq_df3$Freq <- spc_freq_df3$Freq / 10000  
p3 <- ggplot(spc_freq_df3) + 
  geom_col(aes(x = Var1, y = Freq), fill = "#6baed6") + 
  theme_classic() +  
  labs(x = '', y = 'Number of cells(x10^3)') + 
  coord_flip() +  
  scale_y_continuous(breaks = seq(0, 1.3, 0.4)) +  
  theme(axis.text = element_text(size = 20, color = "black"),       
        axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1),  # Adjusted alignment
        axis.text.y = element_blank(),        
        axis.ticks.y = element_blank(),       
        axis.title = element_text(size = 22),       
        legend.text = element_text(size = 12)) +
  guides(fill = guide_legend(title = "Tissue"))
p3
options(repr.plot.width=15)                                                     
p4<-p1+p2 + p3 + plot_layout(guides = "collect")
p4
library(ggview)
p4+canvas(width = 12,height = 4.5)
ggsave(p4,file='celltype_cellnumber.pdf',width = 13,height = 7)
dev.off()





#Separate score plots for Normal and Tumor cells
library(ggplot2)
library(patchwork)
library(tidydr)

# Align UMAP coordinates and scores by cell name.
umap <- Seurat::Embeddings(sce.all, "umap")[, 1:2, drop = FALSE]
meta <- sce.all[[]][rownames(umap), , drop = FALSE]

tissue_names <- c(N = "Normal", T = "Tumor",
                  Normal = "Normal", Tumor = "Tumor")

plot_df <- data.frame(
  UMAP_1 = umap[, 1],
  UMAP_2 = umap[, 2],
  Scoring = meta$Scoring,
  Tissue = factor(tissue_names[as.character(meta$tissue)],
                  levels = c("Normal", "Tumor"))
)

plot_df <- subset(plot_df, !is.na(Tissue) & is.finite(Scoring))

# As in the original plot, divide the pooled scores from both groups into 10 equal-width bins.
plot_df$Score_bin <- as.integer(cut(plot_df$Scoring, breaks = 10,
                                    include.lowest = TRUE))

# Use the same coordinate limits and color scale for both panels.
x_limits <- range(plot_df$UMAP_1)
y_limits <- range(plot_df$UMAP_2)

draw_panel <- function(group) {
  ggplot(subset(plot_df, Tissue == group),
         aes(UMAP_1, UMAP_2, color = Score_bin)) +
    geom_point(size = 0.25) +
    scale_color_viridis_c(
      option = "magma", limits = c(1, 10),
      breaks = c(2.5, 5, 7.5, 10), name = "Scoring"
    ) +
    coord_fixed(xlim = x_limits, ylim = y_limits) +
    ggtitle(group)
}

p_normal <- draw_panel("Normal") +
  theme_dr(
    xlength = 0.22, ylength = 0.22,
    arrow = grid::arrow(length = grid::unit(0.15, "inches"), type = "closed")
  ) +
  theme(panel.grid = element_blank(),
        axis.text = element_blank(), axis.ticks = element_blank())

p_tumor <- draw_panel("Tumor") +
  theme_void() +
  theme(legend.position = "none")

p2 <- (p_normal + p_tumor + plot_layout(guides = "collect")) &
  theme(plot.title = element_text(hjust = 0.5, size = 16))

p2
ggsave("celltype_scoring_fixed.pdf", plot = p2, width = 9, height = 4.5)



#Plot the high- and low-score groups.
# Calculate the median of Scoring.
median_value <- median(sce.all$Scoring, na.rm = TRUE)
# Group cells by the median score.
sce.all$Group <- ifelse(sce.all$Scoring > median_value, "High", "Low")
#Figure A. t-SNE plot
pdf(file = "UMAP_NT_Scoring.pdf",width =6,height = 5.5)
p2<-DimPlot(sce.all, reduction = "umap", group.by = "Group",raster=FALSE,label = F, cols =  c("#bf3d3d","#2e74a0"),
            label.size = 3.5,pt.size = 1)+theme_classic()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
p2
dev.off()

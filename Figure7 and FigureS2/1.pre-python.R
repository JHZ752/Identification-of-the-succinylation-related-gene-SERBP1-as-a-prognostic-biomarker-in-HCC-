

## Load packages.
library(RColorBrewer) 
library(viridis)
library(wesanderson)

library(Seurat)
library(ggplot2)

col_vector=c('#1F77B4','#F87F13','#359C62','#D32929','#69308E','#8C564C','#F33CA9',
  '#F5E801','#08F7F0','#AFC7E6',"#FFFF99")

n <- 30
qual_col_pals = brewer.pal.info[brewer.pal.info$category == 'qual',]
col_vector = unlist(mapply(brewer.pal, qual_col_pals$maxcolors, rownames(qual_col_pals)))
pie(rep(1,n), col=sample(col_vector, n))
color = grDevices::colors()[grep('gr(a|e)y', grDevices::colors(), invert = T)]
pie(rep(6,n), col=sample(color, n))
col_vector
col_vector =c(wes_palette("Darjeeling1"), wes_palette("GrandBudapest1"), wes_palette("Cavalcanti1"), wes_palette("GrandBudapest2"), wes_palette("FantasticFox1"))
pal <- wes_palette("Zissou1", 12, type = "continuous")
pal2 <- wes_palette("Zissou1", 5, type = "continuous")
pal[3:12]
dev.off()

# doi.org/10.1158/2159-8290.CD-21-0316
# Read the spatial data -------------
stRNA <- Load10X_Spatial(data.dir ="./HCC-2T//", 
                         filename = "filtered_feature_bc_matrix.h5",
                         slice ="HCC2T")
library(Seurat)
library(patchwork)
library(dplyr)


pbc_1 <- SpatialFeaturePlot(stRNA, images = "HCC2T", 
                            features = NULL, alpha = 0) + 
  theme(legend.position = "none") + 
  labs(x = "HCC2T", title = "HCC2T") +   # Set the plot title.
  theme(plot.title.position = "plot",   # Position the title above the plot.
        plot.title = element_text(hjust = 0.5, size = 20)) +  # Set the title alignment and font size.
  labs(x = "HCC2T")
# Increase the font size above for a larger title.
pbc_1
ggsave(pbc_1,filename='Figure_HCC2T_HE.pdf',height = 8,width = 8)
dev.off()

plot1 <- VlnPlot(stRNA, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(stRNA, features = "nCount_Spatial") + theme(legend.position = "right")
plot3 <- wrap_plots(plot1, plot2)
plot3
ggsave(plot3,filename='Figure_HCC2T_ncounts.pdf',height = 6,width = 8)
dev.off()


stRNA[["percent.mt"]] <- PercentageFeatureSet(stRNA, pattern = "^MT[-]")
plot1 <- VlnPlot(stRNA, features = "percent.mt", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(stRNA, features = "percent.mt") + theme(legend.position = "right")
plot3 <-wrap_plots(plot1, plot2)
plot3
ggsave(plot3,filename='Figure_HCC2T_mts.pdf',height = 6,width = 8)
dev.off()

# Remove ribosomal and mitochondrial genes.
mt_genes <- row.names(stRNA)[grepl("^MT-", row.names(stRNA))]
rps_genes <- row.names(stRNA)[grepl("^RPS", row.names(stRNA))]
mrp_genes <- row.names(stRNA)[grepl("^MRP", row.names(stRNA))]
rpl_genes <- row.names(stRNA)[grepl("^RPL", row.names(stRNA))]
rb_genes <- c(rps_genes, mrp_genes, rpl_genes)

stRNA <- stRNA[!rownames(stRNA) %in% c(rb_genes, mt_genes), ]

#Genes expressed in less that 10 spots are filtered
stRNA <- stRNA[rowSums(GetAssayData(stRNA, assay = "Spatial") > 0) > 10, ]


## SCTransform is required for this workflow.
stRNA <- SCTransform(stRNA, assay = "Spatial", verbose = T)

## Dimensionality reduction and clustering -----
stRNA <- RunPCA(stRNA, assay = "SCT", verbose = T)
ElbowPlot(stRNA, ndims=30, reduction="pca") 
dev.off()

stRNA <- FindNeighbors(stRNA, reduction = "pca", dims = 1:30)
stRNA <- FindClusters(stRNA, verbose = T)
stRNA <- RunUMAP(stRNA, reduction = "pca", dims = 1:30)
stRNA <- RunTSNE(stRNA, reduction = "pca", dims = 1:30)


## Visualization ------
library(tidydr)
p1 <- DimPlot(stRNA, reduction = "tsne", label = TRUE,group.by = 'seurat_clusters',pt.size = 1,cols = col_vector[1:20])+theme_classic()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
p1
library(ggview)
p1+canvas(width = 6,height = 6)
ggsave(p1,filename='Figure_HCC2T_tsne.pdf',height = 6,width = 6)
dev.off()

library(tidydr)
p2 <- DimPlot(stRNA, reduction = "umap", label = TRUE,group.by = 'seurat_clusters',pt.size = 1,cols = col_vector[1:20])+theme_classic()+
  theme_dr(xlength = 0.22, ylength = 0.22, arrow = grid::arrow(length = unit(0.15, "inches"), type = "closed"))+
  theme(panel.grid = element_blank())
p2
library(ggview)
p2+canvas(width = 6,height = 6)
ggsave(p2,filename='Figure_HCC2T_UMAP.pdf',height = 6,width = 6)
dev.off()


p2 <- SpatialDimPlot(stRNA,label = T)
p2
ggsave(p2,filename='Figure_HCC2T_spatial.pdf',height = 6,width = 6)
dev.off()

## Save the spatial object.
saveRDS(stRNA,file ='stRNA_HCC2T.RDS')

############### Deconvolution -----
#devtools::install_github("dmcable/spacexr", build_vignettes = FALSE)
#RCTD---------------https://mp.weixin.qq.com/s/jmNw8yxqV3IsMeLAIJpubg

remove(list = ls())
gc()

getwd()

dir.create('HCC2TTCRDresults') # Create the HCC2TTCRDresults directory.

{
  library(Seurat)
  library(tidyverse)
  library(Matrix)
  library(spacexr)
  library(ggplot2)
  library(ggpubr)
  library(gridExtra)
  library(reshape2)
  library(readr)
  library(Seurat)
  library(config)
  library(ggpubr)
  library(gridExtra)
  library(reshape2)
  library(png)
  library(patchwork)
  library(SingleR)
  library(celldex)
  library(Rcpp)
}

### Define asMatrix and as_matrix for fast matrix conversion.

Rcpp::sourceCpp(code='
                
                #include <Rcpp.h>
                
                using namespace Rcpp;
                
                // [[Rcpp::export]]
                
                IntegerMatrix asMatrix(NumericVector rp,
                                       
                                       NumericVector cp,
                                       
                                       NumericVector z,
                                       
                                       int nrows,
                                       
                                       int ncols){
                  
                  int k = z.size() ;
                  
                  IntegerMatrix  mat(nrows, ncols);
                  
                  for (int i = 0; i < k; i++){
                    
                    mat(rp[i],cp[i]) = z[i];
                    
                  }
                  
                  return mat;
                  
                }
                
                ' )

as_matrix <- function(mat){
  row_pos <- mat@i
  col_pos <- findInterval(seq(mat@x)-1,mat@p[-1])
  tmp <- asMatrix(rp = row_pos, cp = col_pos, z = mat@x,
                  nrows =  mat@Dim[1], ncols = mat@Dim[2])
  row.names(tmp) <- mat@Dimnames[[1]]
  colnames(tmp) <- mat@Dimnames[[2]]
  return(tmp)
}


library(spacexr)
library(tidyverse)
library(qs)
## Load the full single-cell dataset with the score-based epithelial cell groups mapped back to it.


sce=qread("sce.allhlmc.qs")
table(sce$celltype)
table(sce$tissue)

# Check the cell type annotations before building the reference.
### Extract the single-cell RNA counts.
sc_counts <- as_matrix(sce[['RNA']]@counts)
sc_nUMI = colSums(sc_counts)
head(sc_nUMI)


## Select the metadata column containing the cell type labels for this dataset.
cellType=data.frame(barcode=colnames(sce), celltype=sce$celltype)

names(cellType) = c('barcode', 'cell_type')

cell_types = cellType$cell_type; names(cell_types) <- cellType$barcode    # create cell_types named list

cell_types =as.factor(cell_types) # convert to factor data type

### Build the single-cell reference.
reference = Reference(sc_counts, cell_types, sc_nUMI)

rm(sc_counts) # Remove the count matrix to free memory.
gc()

# Prepare the spatial data --------------------------
stRNA=readRDS('./stRNA_HCC2T.RDS')
# Extract the components of the spatial transcriptomics dataset.
## Get the spot coordinates.
coords <- GetTissueCoordinates(stRNA,
                               cols = c("row", "col"),
                               scale = NULL) 
colnames(coords)=c('xcoord','ycoord')
## Extract the raw spatial counts.
sp_counts <- as_matrix(stRNA[['Spatial']]@counts)
# Calculate the total UMI count for each spot.
sp_nUMI <- colSums(sp_counts)
# Create a SpatialRNA object for RCTD.
puck <- SpatialRNA(coords, sp_counts, sp_nUMI)

rm(sp_counts)
gc()

### attention: each celltype should contain more than 25 cells
## if error, go back to delete 

# Create the RCTD object from the spatial data and the single-cell reference.
myRCTD <- create.RCTD(puck, reference, max_cores = 10)

# Run RCTD. This step may take about 30 minutes.
# The general guidance suggests 'full' mode for lower-resolution data such as 10x Visium and 'doublet' mode for higher-resolution data. This run uses 'doublet'.
myRCTD <- run.RCTD(myRCTD, doublet_mode = 'doublet') 


stRNA <- AddMetaData(stRNA, metadata = myRCTD@results$results_df)
p1 <- SpatialDimPlot(stRNA, group.by = "first_type")
p2 <- SpatialDimPlot(stRNA, group.by = "second_type")
p1 | p2

## Save the results.
save(myRCTD,file ='RCTD_HCC2T.Rdata')



### Apply the deconvolution results.
load('RCTD_HCC2T.Rdata')

anno=myRCTD@results$results_df 
# For spots classified as doublet_certain, first_type identifies the first of the two inferred cell types.
anno=anno[,'first_type',drop=F]
anno2=as.matrix(myRCTD@results$weights) # The weights represent estimated cell type proportions.
anno2=as.data.frame(anno2)
anno2$celltype=anno$first_type
# anno2 contains the cell type labels and estimated proportions.

# Export the CSV and upload it to the server for subsequent stLearn analysis in Python.
write.csv(anno2,file ='RCTD_decon_mat_HCC2T.csv')





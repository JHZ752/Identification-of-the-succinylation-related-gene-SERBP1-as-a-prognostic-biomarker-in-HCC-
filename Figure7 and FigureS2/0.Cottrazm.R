

#First, enter the following command in FinalShell.
#conda activate TumorBoundary
#Activate the R environment in Conda.

{library(Seurat)
library(magrittr)
library(dplyr)
library(Matrix)
library(ggplot2)
library(stringr)
library(RColorBrewer)
library(patchwork)
library(ggtree)
library(BiocGenerics)
library(readr)
library(rtracklayer)
library(infercnv)
library(phylogram)
library(utils)
library(dendextend)
library(assertthat)
library(reticulate)
library(openxlsx)
library(scatterpie)
library(cowplot)
library(stats)
library(quadprog)
library(data.table)
library(Rfast)
library(ggrepel)
library(tibble)
library(clusterProfiler)
library(utils)
library(org.Hs.eg.db)
#devtools::install_github("Yelab2020/Cottrazm")
library(Cottrazm)
}

#Load the spatial transcriptomics data and perform quality control to generate the standard Seurat QC plots.
InDir = "./HCC-1L/"
Sample = "HCC-1L"
OutDir = paste(getwd(), "/", Sample, "/", sep = "")
TumorST = STPreProcess(InDir = InDir, OutDir = OutDir, Sample = Sample) #The output directory becomes <current working directory>/HCC-1T/.

# Define subpopulations using morphology, then reduce dimensionality and cluster the spatial transcriptomics data. The res parameter in STModiCluster controls clustering resolution.
# If STModiCluster reports an error importing stlearn, downgrade matplotlib and pandas as described above. This step also requires internet access.
res = 1.5 #resolution
#Set the path to the R executable in the Conda environment.
library(reticulate)
use_python("/home/snoopy/anaconda3/envs/TumorBoundary/bin/python", required = TRUE)
py_config()
#The following output indicates successful activation.
# python:         /home/snoopy/anaconda3/envs/TumorBoundary/bin/python
# libpython:      /home/snoopy/anaconda3/envs/TumorBoundary/lib/libpython3.8.so
# pythonhome:     /home/snoopy/anaconda3/envs/TumorBoundary:/home/snoopy/anaconda3/envs/TumorBoundary
# version:        3.8.20 (default, Oct  3 2024, 15:24:27)  [GCC 11.2.0]
# numpy:          /home/snoopy/anaconda3/envs/TumorBoundary/lib/python3.8/site-packages/numpy
# numpy_version:  1.24.4
TumorST = STModiCluster(InDir = InDir, Sample = Sample, OutDir = OutDir, 
                        TumorST = TumorST, res = res)
#This step produces the Seurat cluster plot and a NormalScore plot. A higher NormalScore indicates a closer resemblance to normal tissue.

#Run inferCNV on the spatial transcriptomics data.
#Run the following command to infer copy number variations. This step may take a long time and produces the inferCNV output files.
STInferCNV = STCNV(TumorST = TumorST, OutDir = OutDir, assay = "Spatial")


#Calculate a CNV score for each spatial spot from the inferCNV results and assign a CNV label based on the score.
TumorST = STCNVScore(TumorST = TumorST, assay = "Spatial", Sample = Sample,
                     OutDir = OutDir)

saveRDS(TumorST,file ='HCC-1LTumorST.RDS')



getwd()
TumorST=readRDS('HCC-1LTumorST.RDS')

# Inspect the basic properties of the TumorST object.
#Identify the tumor boundary.
#cnv_observation_vlnplot.pdf
#cnv_label.pdf
#Define the tumor boundary below. In the original example, CNV labels 2 and 3 had the highest CNV scores, so they were treated as tumor regions and supplied to MalLabel.
TumorSTn = BoundaryDefine(TumorST = TumorST, 
                          MalLabel = c(5,6,7,8), 
                          OutDir = OutDir,  #Adjust labels 7 and 8 based on the plot.
                          Sample = Sample)

#Plot the spatial distribution of the tumor boundary.
TumorST = BoundaryPlot(TumorSTn = TumorSTn, 
                       TumorST = TumorST, 
                       OutDir = OutDir,
                       Sample = Sample)
table(TumorST$Location)
saveRDS(TumorST,file ='HCC-1LTumorST_infer.RDS')


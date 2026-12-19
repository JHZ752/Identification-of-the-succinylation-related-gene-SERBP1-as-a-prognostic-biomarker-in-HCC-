# 2. Set the working directory ----
gc()
{ library(Seurat)
  library(monocle)
  library(tidyverse)
  library(ggplot2)
  library(RColorBrewer)
  library(ggpubr)
  library(patchwork)
  library(monocle)
  library(viridis)
  library(scatterpie)
  library(reshape2)
  library(UCell)
  library(qs)
  library(msigdbr)
  library(ggrastr) # Rasterize scatter plots to keep PDFs small and responsive.
  mycolors <-c('#E64A35','#4DBBD4' ,'#01A187'  ,'#6BD66B','#3C5588'  ,'#F29F80'  ,
               '#8491B6','#91D0C1','#7F5F48','#AF9E85','#4F4FFF','#CE3D33',
               '#739B57','#EFE685','#446983','#BB6239','#5DB1DC','#7F2268','#800202','#D8D8CD'
  )
}

# 2. Load the data and extract the cell subset.
# Load the full single-cell object and extract epithelial cells. Following the published approach, split these cells at the median composite score (Scoring) into high (SUhighmc) and low (SUlowmc) radioresistance score groups.

sce.epi<-qread("sce.epi.adjust.qs")

#####CytoTRACE may yield better results.
library(CytoTRACE)
#Extract the RNA count matrix from the sce object and convert it to a standard matrix.
mat <- as.matrix(sce.epi@assays$RNA@counts)
# Use CytoTRACE to assess differentiation potential.
results <- CytoTRACE(mat = mat, ncores = 32)

##############################################################################
# Visualize the CytoTRACE results.
##############################################################################
#Important: Extract the stemness scores for individual cells.
#Save a PDF bar chart of genes associated with the least and most differentiated cells, selected by their correlations with CytoTRACE.
plotCytoGenes(results,
              numOfGenes = 10,
              outputDir = "./")#Figure output directory
dev.off()
#Run plotCytoTRACE to generate two files. The first is a PDF of t-SNE plots
#showing CytoTRACE scores, phenotypes and gene expression.
#The second is a box plot comparing CytoTRACE scores across cell subpopulations to illustrate their differentiation states.
phenotype = as.character(sce.epi$Group)
names(phenotype) <- rownames(sce.epi@meta.data)
plotCytoTRACE(results,
              phenotype = phenotype,#Cell type annotations
              gene = NULL,#Map the expression of specific genes.
              outputDir = "./")#Figure output directory
dev.off()


boxdata <- data.frame(Cell = names(results$CytoTRACE),cytoTRACE=results$CytoTRACE)

phenotype<-sce.epi@meta.data
phenotype$Cell<-rownames(phenotype)
colnames(phenotype)
# phenotype<-phenotype[,c('Cell',"stage",'tissue.x',"cnv_score1","Group","cnv_score2","group2")]

#Extract group assignments.
boxdata <- left_join(boxdata,phenotype[,c('Cell','Group')],by='Cell')
boxdata$Group<-boxdata$Group
table(boxdata$Group)
boxdata$Group <- factor(boxdata$Group,levels = c("SUlowmc","SUhighmc"))
library(ggplot2)
library(dplyr)

############Create a raincloud plot##############
###Define the plotting function.
{
  "%||%" <- function(a, b) {
    if (!is.null(a)) a else b
  }
  geom_flat_violin <- function(mapping = NULL, data = NULL, stat = "ydensity",
                               position = "dodge", trim = TRUE, scale = "area",
                               show.legend = NA, inherit.aes = TRUE, ...) {
    layer(
      data = data,
      mapping = mapping,
      stat = stat,
      geom = GeomFlatViolin,
      position = position,
      show.legend = show.legend,
      inherit.aes = inherit.aes,
      params = list(
        trim = trim,
        scale = scale,
        ...
      )
    )
  }
  
  #' @rdname ggplot2-ggproto
  #' @format NULL
  #' @usage NULL
  #' @export
  GeomFlatViolin <-
    ggproto("GeomFlatViolin", Geom,
            setup_data = function(data, params) {
              data$width <- data$width %||%
                params$width %||% (resolution(data$x, FALSE) * 0.9)
              
              # ymin, ymax, xmin, and xmax define the bounding rectangle for each group
              data %>%
                group_by(group) %>%
                mutate(ymin = min(y),
                       ymax = max(y),
                       xmin = x,
                       xmax = x + width / 2)
              
            },
            
            draw_group = function(data, panel_scales, coord) {
              # Find the points for the line to go all the way around
              data <- transform(data, xminv = x,
                                xmaxv = x + violinwidth * (xmax - x))
              
              # Make sure it's sorted properly to draw the outline
              newdata <- rbind(plyr::arrange(transform(data, x = xminv), y),
                               plyr::arrange(transform(data, x = xmaxv), -y))
              
              # Close the polygon: set first and last point the same
              # Needed for coord_polar and such
              newdata <- rbind(newdata, newdata[1,])
              
              ggplot2:::ggname("geom_flat_violin", GeomPolygon$draw_panel(newdata, panel_scales, coord))
            },
            
            draw_key = draw_key_polygon,
            
            default_aes = aes(weight = 1, colour = "grey20", fill = "white", size = 0.5,
                              alpha = NA, linetype = "solid"),
            
            required_aes = c("x", "y")
    )
}
#Combine all layers in a single ggplot figure.
P1<-ggplot(boxdata, aes(x = Group,     #Group on the x-axis
                        y = cytoTRACE,     #Stemness score on the y-axis
                        fill = Group)) +
  #Violin plot
  geom_flat_violin(aes(fill = Group),position = position_nudge(x = 0.1, y = 0),
                   trim = TRUE, 
                   alpha = .5, 
                   colour = NA)+
  #Scatter plot
  geom_point(aes(x = .55, 
                 y = cytoTRACE, 
                 colour = Group),
             position = position_jitter(width = .05), 
             size = 1, 
             shape = 20)+
  #Box plot
  geom_boxplot(aes(x = Group, 
                   y = cytoTRACE, 
                   fill = Group),
               outlier.shape = NA, 
               alpha = .5, 
               width = .1, 
               colour = "black")+
  #Color palette
  scale_colour_manual(values =  c("#0072b5","#bc3c29"))+
  scale_fill_manual(values = c("#0072b5","#bc3c29"))+
  #Plot theme and background
  theme_classic()+
  #Calculate the P value.
  geom_signif(comparisons = list(c("SUlowmc","SUhighmc")),
              map_signif_level = TRUE,
              test = "wilcox.test")+
  #Adjust font sizes.
  theme(axis.title = element_text(size=15),
        axis.title.x = element_blank(),
        axis.text = element_text(size=12))+
  #Add the y-axis title.
  # ylim(0,1)+
  ylab('CytoTRACE scores')
P1
library(ggview)
P1+canvas(width = 6,height = 5)
ggsave(P1,filename="CytoTRACE_epigroup.pdf",width = 6,height = 5)


#Analyze the correlation between CytoTRACE and LR scores.
boxdata <- data.frame(Cell = names(results$CytoTRACE),cytoTRACE=results$CytoTRACE)

phenotype<-sce.epi@meta.data
phenotype$Cell<-rownames(phenotype)
colnames(phenotype)
phenotype<-phenotype[,c('Cell',"SUscore_adjusted")]
#Extract group assignments.
boxdata <- left_join(boxdata,phenotype[,c('Cell','SUscore_adjusted')],by='Cell')
rownames(boxdata)<-boxdata[,1]
boxdata$Cell<-NULL
boxdata$CytoTRACE <- as.numeric(boxdata$cytoTRACE)
boxdata$SUscore_adjusted <- as.numeric(boxdata$SUscore_adjusted)

#Scatter plot
t <- ggscatter(boxdata, x = "SUscore_adjusted", y = "cytoTRACE",
               size = 1.5,
               color = "#F29F80", # Point color
               add = "reg.line",  # Add a regression line.
               add.params = list(color = "grey", fill = "grey", size = 1),  # Customize the regression line color.
               conf.int = TRUE  # Add a confidence interval.
) +
  stat_cor(method = "spearman", #pearson,
           label.x = 0.25, # X coordinate of the correlation coefficient label
           label.y = 1.2, # Y coordinate of the correlation coefficient label
           size = 6) +  # Size of the correlation coefficient label
  xlab("SUscore") +
  ylab("cytoTRACE") +
  theme(plot.title = element_text(hjust = 0.5))
t
library(ggview)
t+canvas(width = 5.5,height = 5)
ggsave(t,filename="CytoTRACE_score_cor.pdf",width = 5.5,height = 5)
dev.off()


#############################################
#####Pseudotime analysis without CytoTRACE
##############################################
#Mono.cds <- orderCells(Mono.cds)  # This call may raise an error.
#The reported error is Error in if (class(projection) != "matrix") projection <- as.matrix(projection) : the condition has length > 1
#If this error occurs, run the following command.
trace('project2MST', edit = T, where = asNamespace("monocle"))
#In the editor window, locate the following condition on line 35.
#if (elass(projection) != "matrix") Remove this condition, save the change and rerun Mono.cds <- orderCells(Mono.cds).

#Monocle requires three inputs to construct a CDS: the expression matrix expr.matrix, feature data fd and phenotype data pd.
#1. Gene expression matrix
Mono_tj<-sce.epi
Mono_matrix<-as(as.matrix(GetAssayData(Mono_tj,slot = "counts")), 'sparseMatrix')
#2. Phenotype data (pd)
sample_ann<-Mono_tj@meta.data
rownames(sample_ann)<-colnames(Mono_matrix)
Mono_pd<-new("AnnotatedDataFrame", data =sample_ann)

#3. Create featureData with the usual gene_id and gene_short_name columns. Match its row names to those of counts.
feature_ann<-data.frame(gene_id=rownames(Mono_matrix),gene_short_name=rownames(Mono_matrix))
rownames(feature_ann)<-rownames(Mono_matrix)
Mono_fd<-new("AnnotatedDataFrame", data = feature_ann)

## Do not modify the code below.
#Create a CellDataSet object.
Mono.cds<-newCellDataSet(Mono_matrix,
                         phenoData =Mono_pd,
                         featureData =Mono_fd,
                         expressionFamily=negbinomial.size())

#Estimate size factors and dispersions to prepare for differential expression analysis. These steps may take some time.
Mono.cds <- estimateSizeFactors(Mono.cds)
Mono.cds <- estimateDispersions(Mono.cds,cores=4, relative_expr = TRUE)

#Select genes. Specify a subset of interest here if needed.
disp_table <- dispersionTable(Mono.cds)
unsup_clustering_genes <-subset(disp_table, mean_expression >= 0.15 & dispersion_empirical >= 1 * dispersion_fit)$gene_id
Mono.cds <- setOrderingFilter(Mono.cds, unsup_clustering_genes)

#Reduce dimensionality using the key genes.
Mono.cds <- reduceDimension(Mono.cds,
                            max_components = 2,
                            method = 'DDRTree')

#Order cells along the trajectory.
#Calculate pseudotime by ordering cells according to changes in the expression patterns of key genes to reconstruct the developmental trajectory.
orderCells <- local({
  f <- monocle::orderCells
  env <- new.env(parent = environment(f))
  
  project <- getFromNamespace("project2MST", "monocle")
  src <- paste(deparse(body(project), width.cutoff = 500L), collapse = "\n")
  src <- sub("suppressWarnings(nei(", "suppressWarnings(.nei(", src, fixed = TRUE)
  body(project) <- parse(text = src)[[1L]]
  
  env$project2MST <- project
  environment(f) <- env
  f
})

Mono.cds <- orderCells(Mono.cds)

head(Biobase::pData(Mono.cds)[, c("Pseudotime", "State")])

#Visualize the trajectory.
colnames(Mono.cds@phenoData@data)
save(Mono.cds,unsup_clustering_genes,file="Mono.cds.hepato_adj.Rdata")




# Visualize the results.
# ==============================================================================
# 2. Extract the underlying Monocle 2 data to refine the plots in ggplot2 and reproduce Figures 5D and 5E.
# ==============================================================================
# 2.1 Extract two-dimensional cell coordinates and metadata.

library(viridis)
library(scatterpie)
load("Mono.cds.hepato_T.Rdata")

pie_cols <- c("SUhighmc" = "#bc3c29", "SUlowmc" = "#0072b5")
trend_colors <- c("SUhighmc" = "#18927f", "SUlowmc" = "#3e4e7a")
Epi.cds<-Mono.cds
data_df <- t(reducedDimS(Epi.cds)) %>% 
  as.data.frame() %>% 
  dplyr::select(Component_1 = 1, Component_2 = 2) %>% 
  tibble::rownames_to_column("cells") %>% 
  dplyr::mutate(
    State = Biobase::pData(Epi.cds)$State,
    Pseudotime = Biobase::pData(Epi.cds)$Pseudotime,
    Group = Biobase::pData(Epi.cds)$Group
  )

# 2.2 Extract the minimum spanning tree to draw the trajectory in solid black.
dp_mst <- minSpanningTree(Epi.cds)
reduced_dim_coords <- reducedDimK(Epi.cds)
ica_space_df <- Matrix::t(reduced_dim_coords) %>% 
  as.data.frame() %>% 
  select(prin_graph_dim_1 = 1, prin_graph_dim_2 = 2) %>% 
  mutate(sample_name = rownames(.), sample_state = rownames(.))

edge_df <- dp_mst %>% 
  igraph::as_data_frame() %>% 
  dplyr::select(source = "from", target = "to") %>% 
  
  # Join the starting coordinates and call dplyr::rename explicitly.
  dplyr::left_join(ica_space_df, by = c("source" = "sample_name")) %>% 
  dplyr::rename(source_prin_graph_dim_1 = prin_graph_dim_1, 
                source_prin_graph_dim_2 = prin_graph_dim_2) %>%
  
  # Join the ending coordinates and call dplyr::rename explicitly.
  dplyr::left_join(ica_space_df, by = c("target" = "sample_name")) %>%
  dplyr::rename(target_prin_graph_dim_1 = prin_graph_dim_1, 
                target_prin_graph_dim_2 = prin_graph_dim_2)

# Print the result to verify that the data frame contains source, target and four coordinate columns.
head(edge_df)

# 2.3 Prepare pie chart data by locating states 1, 2 and 3 and calculating proportions.
state_centers <- data_df %>% group_by(State) %>% summarise(X = mean(Component_1), Y = mean(Component_2))

# 2.3 Prepare pie chart data using explicit dplyr function names to avoid conflicts.
state_centers <- data_df %>% 
  dplyr::group_by(State) %>% 
  dplyr::summarise(X = mean(Component_1), Y = mean(Component_2))

state_props_wide <- data_df %>%
  dplyr::filter(State %in% c(1, 2, 3)) %>%
  dplyr::group_by(State, Group) %>%
  dplyr::summarise(count = dplyr::n(), .groups = 'drop') %>%  # Key fix: Use dplyr::n() and dplyr::summarise explicitly.
  dplyr::group_by(State) %>%
  dplyr::mutate(prop = count / sum(count)) %>%
  dplyr::select(-count) %>%
  tidyr::pivot_wider(names_from = Group, values_from = prop, values_fill = list(prop=0)) %>%
  dplyr::left_join(state_centers, by = "State") %>%
  # Adjust the pie chart positions to avoid obscuring the main trajectory.
  dplyr::mutate(
    X_pie = dplyr::case_when(State == 1 ~ X - 1.5, State == 2 ~ X + 1.5, State == 3 ~ X + 1.0, TRUE ~ X),
    Y_pie = dplyr::case_when(State == 1 ~ Y + 1.5, State == 2 ~ Y - 1.5, State == 3 ~ Y + 2.0, TRUE ~ Y)
  )

# ==============================================================================
# 3. Draw the pseudotime trajectory plots.
# ==============================================================================
custom_theme <- theme_void() + theme(legend.position = "right", panel.background = element_rect(fill = "white", color = NA))

# Figure 5D. Overlay pie charts on the pseudotime color gradient and black trajectory.
p_fig5D <- ggplot() + 
  geom_point_rast(data = data_df, aes(x = Component_1, y = Component_2, color = Pseudotime), size = 0.8) + 
  scale_color_viridis(option = "D", name = "Pseudotime") +
  geom_segment(data = edge_df, aes(x = source_prin_graph_dim_1, y = source_prin_graph_dim_2, 
                                   xend = target_prin_graph_dim_1, yend = target_prin_graph_dim_2), 
               linewidth = 1, linetype = "solid", color = "black", na.rm = TRUE) +
  geom_scatterpie(data = state_props_wide, aes(x = X_pie, y = Y_pie, group = State, r = 0.8), 
                  cols = c("SUhighmc", "SUlowmc"), color = "black", size = 0.3) +
  scale_fill_manual(values = pie_cols, name = "celltype") +
  custom_theme

print(p_fig5D)
library(ggview)
p_fig5D+canvas(width = 5.5,height = 4)
ggsave(p_fig5D, filename='p_fig5D.pdf',width =5.5,height = 4)
dev.off()

# Figure 5E. Color cells by group and draw the trajectory in black.
p_fig5E <- ggplot() + 
  geom_point_rast(data = data_df, aes(x = Component_1, y = Component_2, color = Group), size = 0.8) + 
  scale_color_manual(values = trend_colors, name = "Group") +
  geom_segment(data = edge_df, aes(x = source_prin_graph_dim_1, y = source_prin_graph_dim_2, 
                                   xend = target_prin_graph_dim_1, yend = target_prin_graph_dim_2), 
               linewidth = 1, color = "black") +
  custom_theme

print(p_fig5E)
library(ggview)
p_fig5E+canvas(width = 5.5,height = 4)
ggsave(p_fig5E, filename='p_fig5E.pdf',width = 5.5,height = 4)
dev.off()

# ==============================================================================
# 5. Plot a heatmap of genes that vary significantly along pseudotime to reproduce Figure 5F.
# ==============================================================================
library(dplyr)
library(viridis)

# 1. Test for differential gene expression along pseudotime. 
sig_genes <- differentialGeneTest(Epi.cds[unsup_clustering_genes, ], 
                                  fullModelFormulaStr = "~sm.ns(Pseudotime)", 
                                  cores = 4) 

# 2. Select the 100 most significant genes to keep the heatmap compact.
# Sort by qval in ascending order and extract the row names of the first 100 rows.
sig_genes_sorted <- sig_genes[order(sig_genes$qval), ]
write.csv(sig_genes_sorted,"sig_genes_sorted.csv")

sig_genes_sorted<-read.csv("sig_genes_sorted.csv",header=T,row.names = 1)
top_genes <- rownames(sig_genes_sorted)[1:38]
top_genes
# 3. Define the dark blue to green to yellow gradient used in the paper.
main_colors <- viridis(100, option = "D") 

p_fig5F <- plot_pseudotime_heatmap(
  Epi.cds[top_genes, ],
  num_clusters = 4,            
  hmcols = main_colors,        
  show_rownames = T,
  cores = 4,
  return_heatmap = T
)
pdf("Fig5F_pseudotime_heatmap.pdf", width = 12, height = 16)
print(p_fig5F)
dev.off()


# ==============================================================================
# 4. Calculate pathway scores and plot smoothed expression trends.
# Use Hallmark gene sets and Seurat's AddModuleScore function.
# ==============================================================================
library(dplyr)
library(tidyr)
library(ggplot2)
library(msigdbr)
library(Seurat)
library(Biobase)
library(reshape2)
library(mgcv)

sce.epi<-qread("/data/t001/snoopy/Succinylation/GSE149614单细胞多种评分/4.提取上皮细胞进行分组富集分析/sce.epi.adjust.qs")


# 4.1 Retrieve the genes in each Hallmark pathway.
m_df <- msigdbr::msigdbr(
  species = "Homo sapiens",
  category = "H"
)
# target_pathways <- c(
#   "HALLMARK_ANGIOGENESIS",
#   "HALLMARK_APOPTOSIS",
#   "HALLMARK_DNA_REPAIR",
#   "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
#   "HALLMARK_PI3K_AKT_MTOR_SIGNALING"
# )
# genes_list <- m_df %>%
#   dplyr::filter(gs_name %in% target_pathways) %>%
#   split(x = .$gene_symbol, f = .$gs_name)
# # Match the order of genes_list exactly to target_pathways.
# genes_list <- genes_list[target_pathways]
# # Keep only genes present in the Seurat object to prevent AddModuleScore errors caused by missing genes.
# genes_list <- lapply(genes_list, function(x) {
#   intersect(x, rownames(sce.epi))
# })
# # Check the number of remaining genes in each pathway.
# gene_count_check <- sapply(genes_list, length)
# print(gene_count_check)
# 
# # If too few genes match a pathway, check the gene identifier format first.
# if (any(gene_count_check < 5)) {
#   warning("Some pathways have fewer than five matching genes in sce.epi. Check that the identifiers are human gene symbols.")
# }

# Retrieve all Hallmark pathway names in a consistent order.
target_pathways <- m_df %>%
  dplyr::distinct(gs_name) %>%
  dplyr::pull(gs_name) %>%
  sort()

message("Hallmark 通路总数：", length(target_pathways))
# Use one gene vector per pathway.
genes_list <- m_df %>%
  dplyr::filter(gs_name %in% target_pathways) %>%
  dplyr::distinct(gs_name, gene_symbol) %>%
  dplyr::group_by(gs_name) %>%
  dplyr::summarise(
    genes = list(unique(gene_symbol)),
    .groups = "drop"
  )
# Build the list in the order specified by target_pathways.
genes_list <- setNames(genes_list$genes, genes_list$gs_name)
genes_list <- genes_list[target_pathways]

# Keep only genes present in the Seurat object.
genes_list <- lapply(genes_list, function(x) {
  intersect(x, rownames(sce.epi))
})

# Check the number of matching genes per pathway.
gene_count_check <- sapply(genes_list, length)
print(gene_count_check)

# Remove pathways with no matching genes to prevent AddModuleScore errors.
valid_pathways <- names(gene_count_check)[gene_count_check > 0]
invalid_pathways <- names(gene_count_check)[gene_count_check == 0]

if (length(invalid_pathways) > 0) {
  warning(
    "以下通路在 sce.epi 中未匹配到基因，已跳过：\n",
    paste(invalid_pathways, collapse = ", ")
  )
}

# Optional: Filter out pathways with too few genes, for example by requiring at least five genes.
min_gene_num <- 5
valid_pathways <- names(gene_count_check)[gene_count_check >= min_gene_num]

excluded_pathways <- setdiff(target_pathways, valid_pathways)

if (length(excluded_pathways) > 0) {
  warning(
    "以下通路匹配基因数少于 ", min_gene_num, "，已跳过：\n",
    paste(excluded_pathways, collapse = ", ")
  )
}

genes_list <- genes_list[valid_pathways]
target_pathways <- valid_pathways

message("最终参与 AddModuleScore 的 Hallmark 通路数：", length(target_pathways))
# ------------------------------------------------------------------------------
# 4.2 Calculate pathway scores using Seurat's AddModuleScore function.
# ------------------------------------------------------------------------------
# Record the existing meta.data columns before calling AddModuleScore.
meta_cols_before <- colnames(sce.epi@meta.data)

sce <- Seurat::AddModuleScore(
  object = sce.epi,
  features = genes_list,
  name = "Hallmark"
)

# Identify the columns added by AddModuleScore.
meta_cols_after <- colnames(sce@meta.data)
new_score_cols <- setdiff(meta_cols_after, meta_cols_before)

print("AddModuleScore 新增的列为：")
print(new_score_cols)

# Check that the number of new columns matches the number of pathways.
if (length(new_score_cols) != length(target_pathways)) {
  stop(
    "AddModuleScore 新生成的分数列数量和 target_pathways 数量不一致。\n",
    "新生成列为：", paste(new_score_cols, collapse = ", ")
  )
}

# Rename the new Hallmark score columns.
score_cols_named <- paste0(target_pathways, "_Score")

colnames(sce@meta.data)[match(new_score_cols, colnames(sce@meta.data))] <- score_cols_named

# Verify the new column names.
print("重命名后的通路分数列为：")
print(score_cols_named)

print("当前 sce@meta.data 中包含的通路相关列：")
print(grep("HALLMARK|Hallmark|Scoring", colnames(sce@meta.data), value = TRUE))

# ------------------------------------------------------------------------------
# Add the Scoring values.
# ------------------------------------------------------------------------------
# Select the columns to transfer to Epi.cds.
score_cols <- c(score_cols_named, "UCell")

# Verify that these columns exist.
missing_score_cols <- setdiff(score_cols, colnames(sce@meta.data))

if (length(missing_score_cols) > 0) {
  stop(
    "以下分数列在 sce@meta.data 中不存在：",
    paste(missing_score_cols, collapse = ", ")
  )
}

print("最终用于绘图的分数列为：")
print(score_cols)

# ------------------------------------------------------------------------------
# 4.3 Transfer the scores from Seurat to Monocle's pData.
# ------------------------------------------------------------------------------
pd <- Biobase::pData(Epi.cds)

common_cells <- intersect(colnames(sce), rownames(pd))

if (length(common_cells) == 0) {
  stop("sce 和 Epi.cds 没有匹配到共同细胞，请检查细胞名是否一致。")
}

message("匹配到共同细胞数：", length(common_cells))

# Verify that the required rows and columns are present.
if (!all(common_cells %in% rownames(sce@meta.data))) {
  stop("部分 common_cells 不在 sce@meta.data 的行名中。")
}

if (!all(score_cols %in% colnames(sce@meta.data))) {
  stop(
    "以下列不在 sce@meta.data 中：",
    paste(setdiff(score_cols, colnames(sce@meta.data)), collapse = ", ")
  )
}

# Assign the values to pd.
pd[common_cells, score_cols] <- sce@meta.data[common_cells, score_cols, drop = FALSE]

# Write the updated data back to Epi.cds.
Biobase::pData(Epi.cds) <- pd

# Verify that the data were saved in the object.
print("写入 Epi.cds 后的分数列检查：")
print(head(Biobase::pData(Epi.cds)[common_cells, score_cols, drop = FALSE]))
# ------------------------------------------------------------------------------
# 4.4 Prepare the plotting data.
# ------------------------------------------------------------------------------
data_g <- Biobase::pData(Epi.cds) %>%
  dplyr::select(
    Group,
    Pseudotime,
    dplyr::all_of(score_cols)
  ) %>%
  tidyr::drop_na()

data_long_g <- reshape2::melt(
  data_g,
  id.vars = c("Group", "Pseudotime"),
  measure.vars = score_cols,
  variable.name = "Pathway",
  value.name = "Relative_expression"
) %>%
  dplyr::mutate(
    Pathway = gsub("^HALLMARK_|_Score$", "", Pathway)
  ) %>%
  dplyr::mutate(
    Pathway = dplyr::if_else(Pathway == "UCell", "Scoring", Pathway)
  )

# Keep the original Hallmark order and place MCD last.
pathway_order <- c(
  gsub("^HALLMARK_", "", target_pathways),
  "Scoring"
)

data_long_g$Pathway <- factor(
  data_long_g$Pathway,
  levels = pathway_order
)
data_long_g$Pathway
# ------------------------------------------------------------------------------
# 4.5 Plot pseudotime trends in the style of Figure 5G.
# ------------------------------------------------------------------------------
n_pathways <- length(unique(data_long_g$Pathway))
facet_ncol <- 4
facet_nrow <- ceiling(n_pathways / facet_ncol)

p_fig5G <- ggplot2::ggplot(
  data_long_g,
  ggplot2::aes(
    x = Pseudotime,
    y = Relative_expression,
    color = Group
  )
) +
  ggplot2::geom_smooth(
    ggplot2::aes(fill = Group),
    method = "gam",
    formula = y ~ s(x, bs = "cs"),
    linewidth = 0.7,
    se = TRUE,
    alpha = 0.2
  ) +
  ggplot2::scale_color_manual(values = trend_colors) +
  ggplot2::scale_fill_manual(values = trend_colors) +
  ggplot2::facet_wrap(
    ~Pathway,
    scales = "free_y",
    ncol = facet_ncol
  ) +
  ggplot2::labs(
    x = "Pseudotime",
    y = "Relative expression"
  ) +
  ggplot2::theme_bw() +
  ggplot2::theme(
    strip.text = ggplot2::element_text(size = 8),
    axis.title = ggplot2::element_text(size = 11),
    axis.text = ggplot2::element_text(size = 8),
    legend.position = "top"
  )

print(p_fig5G)

# Adjust the figure height to the number of pathways.
ggplot2::ggsave(
  "Figure_5G_All_Hallmark_Trends.pdf",
  plot = p_fig5G,
  width = 16,
  height = max(8, facet_nrow * 3.2),
  device = cairo_pdf
)
dev.off()

# Combine all panels and save the figure.
library(patchwork)
library(ggplotify)

# 1. Ensure that the heatmap is a ggplot object.
p_fig5F_ggplot <- as.ggplot(p_fig5F)

# 2. Lay out the panels on a grid 16 columns wide.
# Row 1. Panels A and B each span five columns. Panel C spans six to leave room for the P value.
# Row 2. Panel D spans nine columns to accommodate the pie charts. Panel E spans seven.
# Row 3. The heatmap in panel F spans all 16 columns.
# Row 4. The trend plot in panel G spans all 16 columns.
layout_design <- "
  AAAAABBBBBCCCCCC
  DDDDDDDDDEEEEEEE
  FFFFFFFFFFFFFFFF
  GGGGGGGGGGGGGGGG
"

# 3. Combine the seven plots in order and apply the grid layout.
final_figure_5 <-  p_fig5D + p_fig5E + p_fig5F_ggplot  +
  plot_layout(design = layout_design, heights = c(1, 1.2, 1.5, 1.5)) +
  plot_annotation(tag_levels = 'A') & 
  theme(plot.tag = element_text(size = 24, face = 'bold'))

# 4. Export a high-resolution PDF.
ggsave("Figure_5.pdf", 
       plot = final_figure_5, 
       width = 20,      # Increase the width slightly to leave enough room for the P value in panel C.
       height = 24,     
       device = cairo_pdf) 

ggsave("Figure_5G_Trends.pdf", plot = p_fig5G, width = 16, height = 6, device = cairo_pdf)

#Distribution of cell states along the trajectory
#Color the plots by cell state, time, cell type and cell source, respectively.
p1 <- plot_cell_trajectory(Mono.cds, color_by = "State",cell_size = 1) 
p1
table(Mono.cds$Group)
#Facet by inferred cell state to show the location of each state clearly.
#Facet by inferred cell state to show the location of each state clearly.
p2 <- plot_cell_trajectory(Mono.cds, color_by = "Pseudotime",cell_size = 1)  #Color cells by Monocle 2 pseudotime.
p2
p3 <- plot_cell_trajectory(Mono.cds, color_by = "Group",cell_size = 1)+ scale_color_manual(
  values = c(
    "SUlowmc" = "#0072b5",
    "SUhighmc" = "#bc3c29"
  ))
p3
##Combine the plots.
plotc <- p1|p2|p3
plotc
library(ggview)
plotc+canvas(width = 10,height = 4)
ggsave(plotc, filename='monocle.pdf',width = 10,height = 4)
dev.off()

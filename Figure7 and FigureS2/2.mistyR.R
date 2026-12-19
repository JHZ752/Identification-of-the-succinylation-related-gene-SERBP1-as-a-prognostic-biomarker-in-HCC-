
#' Run MISTy for spatial interactions between slides
library(mistyR)

stRNA=readRDS('./stRNA_ICC1L.RDS')

library(tidyverse)
library(Seurat)
library(mistyR)
library(RColorBrewer)


#Define the colocalization analysis function.
run_colocalization <- function(slide, 
                               assay, 
                               useful_features, 
                               out_label, 
                               misty_out_alias = "./results/") {
  # Define assay of each view ---------------
  view_assays <- list("main" = assay,
                      "juxta" = assay,
                      "para" = assay)
  # Define features of each view ------------
  view_features <- list("main" = useful_features, 
                        "juxta" = useful_features,
                        "para" = useful_features)
  # Define spatial context of each view -----
  view_types <- list("main" = "intra", 
                     "juxta" = "juxta",
                     "para" = "para")
  # Define additional parameters (l in case of paraview,
  # n of neighbors in case of juxta) --------
  view_params <- list("main" = NULL, 
                      "juxta" = 5,
                      "para" = 15)
  #Define the spatial distances used for colocalization. The main view covers each spot, the juxta view covers five surrounding rings of spots, and the para view extends to 15 rings.  
  misty_out <- paste0(misty_out_alias, 
                      out_label, "_", assay)
  
  run_misty_seurat(visium.slide = slide,
                   view.assays = view_assays,
                   view.features = view_features,
                   view.types = view_types,
                   view.params = view_params,
                   spot.ids = NULL,
                   out.alias = misty_out)
  
  return(misty_out)
}

# Start the analysis ------------------------------------------------------------------------
# read spatial data and RCTD result
# Getting sample annotations (proportion)--------------------------------------------------
prop=as.matrix(myRCTD@results$weights) #Spatial cell type proportion weights are required.
dim(prop)
dim(stRNA)

library(SPOTlight)
#Inspect the data briefly.
plotCorrelationMatrix(prop)
plotInteractions(prop, "heatmap")
plotInteractions(prop, "network")
#Add the proportions in prop to stRNA as an assay named RCTD_props.
stRNA[["RCTD_props"]] <- CreateAssayObject(t(prop))
#Assign a name.
assay_label <- "RCTD_props"
slide=stRNA #Here stRNA contains the results of the integrated single-cell and spatial analysis.
#Assign names.
slide_file ='stRNA_ICC1L.RDS' #Update the names.

# set label
assay <- assay_label
DefaultAssay(slide) <- assay  #Set RCTD_props as the default assay.
#Subsequent analyses use cell type proportions instead of gene expression levels.
useful_features <- rownames(slide)

# Create a directory named misty.
dir.create('misty')
#Clear previously defined functions before calling run_colocalization to avoid errors.
mout <- run_colocalization(slide = slide,
                           useful_features = useful_features,
                           out_label = slide_id,
                           assay = assay,
                           misty_out_alias = "./misty/")

misty_res_slide <- collect_results(mout)
save(misty_res_slide,file ='misty_cell.Rdata')


pdf(file = "ICC1LTCRDresults/fig1.pdf",height = 6,width = 8)
mistyR::plot_improvement_stats(misty_res_slide)
dev.off()

pdf(file = "ICC1LTCRDresults/fig2.pdf",height = 6,width = 8)
mistyR::plot_view_contributions(misty_res_slide)
dev.off()


df <- misty_res_slide$importances.aggregated %>%
  filter(view == "intra") %>%
  mutate(Importance = ifelse(is.na(Importance) | Importance < 0, 0, Importance))
p1 <- ggplot(df, aes(Target, Predictor, fill = Importance)) +
  geom_tile(color = "grey65", linewidth = 0.8) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradientn(
    colours = c("white", "#d9f0d3", "#78c679", "#238443"),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    oob = scales::squish,
    na.value = "white",
    name = "Median\nimportance"
  ) +
  coord_fixed() +
  theme_bw() +
  labs(
    x = "Target",
    y = "Predictor",
    title = "Colocation"
  ) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.8),
    axis.text.x = element_text(angle = 90, size = 12, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 18, color = "black"),
    axis.title.y = element_text(size = 18, color = "black"),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5, color = "black")
  )

p1
ggsave(p1,filename='ICC1LTCRDresults/intra.pdf',height = 6,width = 8)
dev.off()

pdf(file = "ICC1LTCRDresults/fig4.pdf",height = 6,width = 8)
mistyR::plot_interaction_communities(misty_res_slide, "intra", cutoff = 0.5)
dev.off()

mistyR::plot_interaction_heatmap(misty_res_slide, "juxta_5", cutoff = 0)

#Extract the data and redraw the plot.
library(dplyr)
library(ggplot2)
table(misty_res_slide$importances.aggregated$view)

df <- misty_res_slide$importances.aggregated %>%
  filter(view == "juxta_5") %>%
  mutate(Importance = ifelse(is.na(Importance) | Importance < 0, 0, Importance))
p1 <- ggplot(df, aes(Target, Predictor, fill = Importance)) +
  geom_tile(color = "grey65", linewidth = 0.8) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradientn(
    colours = brewer.pal(9, "BuGn"),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    oob = scales::squish,
    na.value = "white",
    name = "Median\nimportance"
  ) +
  coord_fixed() +
  theme_bw() +
  labs(
    x = "Target",
    y = "Predictor",
    title = "immediate neighborhood"
  ) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.8),
    axis.text.x = element_text(angle = 90, size = 12, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 18, color = "black"),
    axis.title.y = element_text(size = 18, color = "black"),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5, color = "black")
  )
p1
ggsave(p1,filename='ICC1LTCRDresults/juxta_5.pdf',height = 6,width = 8)
dev.off()

pdf(file = "ICC1LTCRDresults/fig6.pdf",height = 6,width = 8)
mistyR::plot_interaction_communities(misty_res_slide, "juxta_5", cutoff = 0.5)
dev.off()


library(RColorBrewer)
df <- misty_res_slide$importances.aggregated %>%
  filter(view == "para_15") %>%
  mutate(Importance = ifelse(is.na(Importance) | Importance < 0, 0, Importance))
p1 <- ggplot(df, aes(Target, Predictor, fill = Importance)) +
  geom_tile(color = "grey65", linewidth = 0.8) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_fill_gradientn(
    colours = brewer.pal(9, "GnBu"),
    limits = c(0, 1),
    breaks = seq(0, 1, 0.2),
    oob = scales::squish,
    na.value = "white",
    name = "Median\nimportance"
  ) +
  coord_fixed() +
  theme_bw() +
  labs(
    x = "Target",
    y = "Predictor",
    title = "extended neighborhood (15 spots)"
  ) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(color = "grey40", fill = NA, linewidth = 0.8),
    axis.text.x = element_text(angle = 90, size = 12, hjust = 1, vjust = 0.5, color = "black"),
    axis.text.y = element_text(size = 12, color = "black"),
    axis.title.x = element_text(size = 18, color = "black"),
    axis.title.y = element_text(size = 18, color = "black"),
    plot.title = element_text(size = 20, face = "bold", hjust = 0.5, color = "black")
  )
p1
ggsave(p1,filename='ICC1LTCRDresults/para_15.pdf',height = 6,width = 8)
dev.off()

pdf(file = "ICC1LTCRDresults/fig8.pdf",height = 6,width = 8)
mistyR::plot_interaction_communities(misty_res_slide, "para_15", cutoff = 0.5)
dev.off()






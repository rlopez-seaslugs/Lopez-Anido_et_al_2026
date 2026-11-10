######################################################
# Neighbor-joining cell tree  
#
# GOAL: look at cell cluster similarities using approach from Musser et al. 2021
######################################################



# ================= LIBRARIES ==========================
library(Seurat)
library(dplyr)
library(ape)
library(pvclust) 
library(RColorBrewer)  

# ================= DATE =================================
st=format(Sys.time(), "%Y-%m-%d") 
st

# ================= LOAD DATA ==========================

seu_20_08 <- readRDS('sobj_dims20_res0.8cellann.rds')


# ================= COLORS ==========================

color_palette <- c("#80DEEA", "#D1D1D1", "#FF8989", "#FF5D00", "#AED581",#4
                   "#9E9D24", "#80DEEA", "#FFCC80", "#AED581", "#9E9D24",#9
                   "#80DEEA", "#9E9D24", "#1F8F99", "#D1D1D1", "#D1D1D1",#14
                   "#1F8F99", "#9E9D24", "#AED581", "#1F8F99", "#FF5D00",#19
                   "#C29DFF", "#D1D1D1", "#AED581", "#1F8F99", "#FF8989",#24
                   "#D1D1D1", "#1F8F99", "#1F8F99", "#1F8F99", "#9E9D24",#29
                   "#9E9D24", "#1F8F99", "#1F8F99", "#D1D1D1", "#FF8989",#34
                   "#FF8989", "#1F8F99", "#D1D1D1", "#D1D1D1", "#1F8F99",#39
                   "#AED581", "#80DEEA", "#80DEEA", "#D1D1D1", "#D1D1D1") #44

color_palette_cellann <- c("#80DEEA", "#C29DFF", "#AED581", "#FF8989",#4
                           "#FF5D00", "#9E9D24", "#80DEEA", "#FFCC80", "#D1D1D1") #9

# ================= VARIABLE GENES PCs 1:20 res 0.8 ==================

var_genes_20_08 <- VariableFeatures(seu_20_08, assay = "SCT")
head(var_genes_20_08) # check that it worked
class(var_genes_20_08) # check that it worked
length(var_genes_20_08) # check that it worked

## Calculate average expression matrices

cluster_averages_20_08 <- AggregateExpression(
  seu_20_08,
  assays = "SCT",
  return.seurat = TRUE
) # aggregating gene expression based on cell cluster the cell is in (so genes from all cells in one cluster is grouped together) 

cluster_averages_matrix_20_08 <- AggregateExpression(
  seu_20_08,
  assays = "SCT",
  return.seurat = FALSE) # aggregating gene expression based on cell cluster the cell is in (so genes from all cells in one cluster is grouped together)

types_average_norm_20_08 <- as.matrix(GetAssayData(cluster_averages_20_08, assay = "SCT", layer = "data")) #expression matrix


# ================= Tree construction PCs 1:20 res 0.8 ==================


var_genes_matrix_20_08 <- t(types_average_norm_20_08[var_genes_20_08,]) # creating a matrix with the av gene expression per cluster but only looking at the top 3000 variable genes from SCTransform and now rows are the cells and columns are each gene 

var_genes_matrix_dist_20_08 <- dist(var_genes_matrix_20_08, method = "euclidean")  # calculate distances between averge expression across clusters using euclidean methods 
var_genes_matrix_tree_20_08 <- njs(var_genes_matrix_dist_20_08) # neighbor-joinning tree based on distances 
var_genes_matrix_tree_boot_20_08 <- boot.phylo(var_genes_matrix_tree_20_08, var_genes_matrix_20_08, FUN = function(xx) nj(dist(xx)), B = 10000) # run 10,000 bootstraps
var_genes_matrix_tree_20_08$node.label <- var_genes_matrix_tree_boot_20_08/100 # turn bootstraps into 0-100 value
var_genes_matrix_tree_20_08$node.label <- round(var_genes_matrix_tree_20_08$node.label) # add bootstraps as node labels 

plot.phylo(var_genes_matrix_tree_20_08, type = "unrooted", show.node.label = TRUE)
plot.phylo(var_genes_matrix_tree_20_08, type = "unrooted")


write.tree(var_genes_matrix_tree_20_08, file = "fig4/bsc_sobj_3sct_dims20_08_var_genes_matrix_tree.nwk")


















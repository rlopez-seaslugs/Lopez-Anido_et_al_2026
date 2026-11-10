# ================= Introduction ===============================================
# Modified from: https://github.com/0x644BE25/schizocardium_single-cell/blob/main/code/neighbor_joining.R
# Script originally made by Dr. Carolyn Brewster (Bioinformaticist in the Sánchez Alvarado lab) 
# Bump et al. 2026 

######################################################
# NEIGHBOR JOINING 
#
# GOAL: Use cluster centroids in PC space to perform
# neighbor joining.
######################################################

# ================= IMPORTS ====================================================
library(Seurat)
library(ggplot2)
library(ape)
#BiocManager::install("ggtree")
library(ggtree)


# ================= INIT DATA ==================================================

seu_20_08 <- readRDS('sobj_dims20_res0.8cellann.rds')


## ================= Get Centroids =============================================
#seu_20_08

cents_20_08 <- sapply(levels(seu_20_08$seurat_clusters),function(cl){
  cells_20_08 <- Cells(seu_20_08)[seu_20_08$seurat_clusters==cl] # changing global_clusters to seurat_clusters
  return(colMeans(Embeddings(seu_20_08,reduction='pca')[cells_20_08,]))#calculates mean of each pc across all cells in each cluster 
})
colnames(cents_20_08) <- levels(seu_20_08$seurat_clusters) # for the colnames in the cetnroids, it is adding the seruate clusters

## ================= Centroid Distances ========================================

cent_distance_20_08 <- dist(t(cents_20_08))

## ================= NJ Tree ===================================================
nj_tree_20_08 <- nj(dist(t(cents_20_08))) #clusters become rows and distances between centroids is calculated then a neighbor joining tree is built

#nj_tree$tissue <- sapply(nj_tree$tip.label,function(cl){ unname(seu$seurat_clusters==cl[1]) })
plot.phylo(nj_tree_20_08)
plot.phylo(nj_tree_20_08, type = "unrooted", show.node.label = TRUE)

write.tree(nj_tree_20_08, file = "fig4/bsc_sobj_3sct_dims20_resolution0.8_centroiddistances_NJtree_unrooted.nwk")


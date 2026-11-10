################################################################################
# BsILN8A  
#
# In this file I will import and process the successful mapping of the B. stephanieae whole animal spatial
# transcriptomics sample 8A which was mapped to the updated ncbi genome with improved annotations 
# I follow the vignette from Seurat (https://satijalab.org/seurat/articles/spatial_vignette)
#################################################################################

# ================= LIBRARIES ==================================================
library(Seurat)
library(SeuratData)
library(ggplot2)
library(patchwork)
library(dplyr)
library(viridis)
library(clustree)
library(scCustomize)


# ================= LOAD DATA ==================================================
data.dir <- "outs"
image.dir <- "outs/spatial"

BsILN8A_lowresimage <- Read10X_Image(
  image.dir,
  image.name = "tissue_lowres_image.png",
  filter.matrix = TRUE)

img = Read10X_Image(image.dir, image.name = "tissue_hires_image.png")
img@scale.factors$lowres = img@scale.factors$hires 

BsILN8A <- Load10X_Spatial(
  data.dir,
  filename = "filtered_feature_bc_matrix.h5",
  assay = "Spatial",
  slice = "slice1",
  filter.matrix = TRUE,
  to.upper = FALSE,
  image = BsILN8A_lowresimage
)

st=format(Sys.time(), "%Y-%m-%d") 
st

# ================= PRE-PROCESSING =============================================
## "The initial preprocessing steps that we perform on the spot by gene expression data are similar to a typical scRNA-seq experiment.
## We first need to normalize the data in order to account for variance in sequencing depth across data points. We note that the 
## variance in molecular counts / spot can be substantial for spatial datasets, particularly if there are differences in cell density 
## across the tissue. We see substantial heterogeneity here, which requires effective normalization." 
## https://satijalab.org/seurat/articles/spatial_vignette


plot1 <- VlnPlot(BsILN8A, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(BsILN8A, features = "nCount_Spatial", pt.size.factor = 2) + theme(legend.position = "right")
plot3 <- SpatialFeaturePlot(BsILN8A, features = "nFeature_Spatial") + theme(legend.position = "right") +scale_fill_viridis()
wrap_plots(plot1, plot2)
ggsave(paste("BsILN8A/BsILN8A-summary-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

wrap_plots(plot1, plot2, plot3)
ggsave(paste("BsILN8A/BsILN8A-summaryplus-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

plot3
ggsave(paste("BsILN8A/BsILN8A-features-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

plot4 <- VlnPlot(BsILN8A, features = "nFeature_Spatial", pt.size = 0.1) + NoLegend()
plot4
wrap_plots(plot4, plot2, plot3)
ggsave(paste("BsILN8A/BsILN8A-summaryplus-features-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


BsILN8A <- subset(BsILN8A, nCount_Spatial>0) 


# ================= SCTransform  ===============================================
## "Note that this single command replaces NormalizeData(), ScaleData(), and FindVariableFeatures()"
## 3,000 variable features by default


BsILN8A <- SCTransform(BsILN8A, assay = "Spatial", verbose = FALSE)

saveRDS(BsILN8A, file = "BsILN8A_sct.rds")

BsILN8A <-readRDS("BsILN8A_sct.rds")

# ================= GENE EXPRESSION VISUALIZATION  =============================
## "In Seurat, we have functionality to explore and interact with the inherently visual nature of spatial
## data. The SpatialFeaturePlot() function in Seurat extends FeaturePlot(), and can overlay molecular 
## data on top of tissue histology."

top2 <- VariableFeatures(BsILN8A)[1:2]
top2

SpatialFeaturePlot(BsILN8A, features = c("LOC144956982", "LOC144956151"))
ggsave(paste("BsILN8A/BsILN8Atop2vargenes-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

y## Visualize with smaller spots and increased histology visible ---- 
### alpha is adjusting transparency with low expression more transparent and high expression more bold 

p1 <- SpatialFeaturePlot(BsILN8A, features =  c("LOC144956982", "LOC144956151"), pt.size.factor = 1)
p2 <- SpatialFeaturePlot(BsILN8A, features =  c("LOC144956982", "LOC144956151"), alpha = c(0.1, 1))
p1 + p2

ggsave(paste("BsILN8A/BsILN8Atop2vargenes-parametercheck",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

## Check for cnidophage genes ----

SpatialFeaturePlot(BsILN8A, features = c("LOC144958377", "LOC144975168", "LOC144955852"))
ggsave(paste("BsILN8A/BsILN8A-cnidophage-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## Check for digestive cell genes ---- 

SpatialFeaturePlot(BsILN8A, features = c("LOC144967390", "LOC144974507", "LOC144968587"))
ggsave(paste("BsILN8A/BsILN8A-digestive-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## Check for hemocyte genes 
SpatialFeaturePlot(BsILN8A, features = c("LOC144977027","LOC144959451", "LOC144976705"))
ggsave(paste("BsILN8A/BsILN8A-hemocyte-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


# ================= PCA ANALYSIS  ==============================================
BsILN8A <- RunPCA(BsILN8A, features = VariableFeatures(object = BsILN8A), npcs=100) #shows top contributing features for the PCs
VizDimLoadings(BsILN8A, dims = 1:2, reduction = "pca") #shows the weightings of top contributing features to pcs 1 and 2
DimHeatmap(BsILN8A, dims = 1, cells = 500, balanced = TRUE) #plots heatmap of top 500 mist variable cells for PC1, with relative gene expression

ElbowPlot(BsILN8A, ndims = 100)
ElbowPlot(BsILN8A, ndims = 50) #ranks PCs by percentage of variation. A clear dropoff is sometimes seen.


ggsave("/BsILN8A/BsILN8A_elbowplot50_SCT.pdf")


# ================= CLUSTERING ANALYSIS  =======================================
BsILN8A <- RunPCA(BsILN8A, features = VariableFeatures(object = BsILN8A), npcs=20) #shows top contributing features for the PCs
BsILN8A <- FindNeighbors(BsILN8A, dims = 1:20)
BsILN8A <- FindClusters(BsILN8A, resolution = 1) 
resolution.range <- seq(from = 0, to = 1, by = 0.1)

# Find clusters using a range of resolutions
BsILN8A <- Seurat::FindClusters(object = BsILN8A, resolution = resolution.range)

clustree(BsILN8A)
ggsave("BsILN8A/BsILN8A.clust_20PC_0_to_1_tree_SCT.pdf", width = 40, height = 30, units = c('cm'))


BsILN8A <- FindNeighbors(BsILN8A, dims = 1:20) #here construct k-nearst neighbours graoh based on euclidean distance in PCA space, then refine edge weights based on Jaccard similarity. this takes the number of PCs previously determined as important (here 10 PCs_)
BsILN8A <- FindClusters(BsILN8A, resolution = 0.8) #this iteratively groups cells using Louvain algorithm (default). Resolution sets the granularity. 0.4-1.2 gives good results for ~3K cells, with larger number suiting larger datasets.
BsILN8A <- RunUMAP(BsILN8A, dims = 1:20) #runs umap to visualize the clusters. Need to set the number of PCs
DimPlot(BsILN8A, reduction = "umap") #visulaises the UMAP
ggsave("BsILN8A/BsILN8Aclust_20PC_0.8res_SCT.pdf")


p1 <- DimPlot(BsILN8A, reduction = "umap", label = TRUE)
p2 <- SpatialDimPlot(BsILN8A, label = TRUE, label.size = 3)
p1 + p2
ggsave(paste("BsILN8A/BsILN8A-umapAndSpatial-15PC-res0.8",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))




# ================= SPATIALLY VARIABLE GENES  ===================================

BsILN8A <- FindSpatiallyVariableFeatures(BsILN8A, assay = "SCT", features = VariableFeatures(BsILN8A)[1:1000], selection.method = "moransi")


# ================= TOP FEATURES PER CLUSTER  ===================================

top.features = rownames(
  dplyr::slice_min(
    BsILN8A[["SCT"]]@meta.features,
    moransi.spatially.variable.rank,
    n = 12
  )
)
SpatialFeaturePlot(BsILN8A, features = top.features, ncol = 3, alpha = c(0.1, 1))
ggsave(paste("BsILN8A/BsILN8A-top6-spatiallyvariable-",st, ".pdf", sep = ""), width = 25, height = 35, units = c('cm'))
top.features

BsILN8A.markers_roc_no_lbls <- FindAllMarkers(BsILN8A, assay = "SCT", only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.2, test.use = "roc", return.thresh = 0.2)
BsILN8A.top5_roc_no_lbls=BsILN8A.markers_roc_no_lbls %>% group_by(cluster) %>% slice_max(myAUC, n = 5)# groups the markers by cluster, then picks the top 5 most differentially expressed markers

write.csv(BsILN8A.markers_roc_no_lbls, file = "BsILN8A/BsILN8A.markers_roc_no_lbls_res0.8.csv", row.names = TRUE)

saveRDS(BsILN8A, file = "BsILN8A_sct_20PC-res0.8.rds")


# ================= ID clusters  ===================================

# cell type markers 
cnido <- c("LOC144958377", "LOC144975168","LOC144965353", "LOC144966031", "LOC144965549", "LOC144965353" ) 
hemo <- c("LOC144959451","LOC144976705")
dg<- c("LOC144967390","LOC144974507","LOC144975235","LOC144974395","LOC144974393") 
muscle <- c("LOC144981108", "LOC144971545")
cilia <- c("LOC144979624", "LOC144959723")
mucus <- c("LOC144966212")
prolif <- c("LOC144974890", "LOC144977464")

## cnidophage markers 
Stacked_VlnPlot(seurat_object = BsILN8A, features = cnido, x_lab_rotate = TRUE) # cluster 0 cnidophages
FeaturePlot(BsILN8A, features = cnido, order= TRUE)
SpatialFeaturePlot(BsILN8A, features = cnido)
SpatialFeaturePlot(BsILN8A, features = c("LOC144975168","LOC144965353", "LOC144966031"), alpha = c(0.1, 1), pt.size.factor = 2)
ggsave(paste("BsILN8A/BsILN8A-cnido-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## cilia
Stacked_VlnPlot(seurat_object = BsILN8A, features = cilia, x_lab_rotate = TRUE)
SpatialFeaturePlot(BsILN8A, features = cilia)
## digestive markers 
Stacked_VlnPlot(seurat_object = BsILN8A, features = dg, x_lab_rotate = TRUE) # all clusters have digestive markers
FeaturePlot(BsILN8A, features = dg)
SpatialFeaturePlot(BsILN8A, features = dg)
SpatialFeaturePlot(BsILN8A, features = c("LOC144967390","LOC144974600", "LOC144974393"), alpha = c(0.1, 1), pt.size.factor = 2)
ggsave(paste("BsILN8A/BsILN8A-dig-",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))

## hemo markers 
Stacked_VlnPlot(seurat_object = BsILN8A, features = hemo, x_lab_rotate = TRUE)
FeaturePlot(BsILN8A, features = hemo)
SpatialFeaturePlot(BsILN8A, features = hemo)
## muscle markers 
Stacked_VlnPlot(seurat_object = BsILN8A, features = muscle, x_lab_rotate = TRUE)
FeaturePlot(BsILN8A, features = muscle, order= TRUE)
SpatialFeaturePlot(BsILN8A, features = muscle)

ggsave(paste("BsILN8A/BsILN8A-muscle-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

## mucus markers 
Stacked_VlnPlot(seurat_object = BsILN8A, features = mucus, x_lab_rotate = TRUE)
SpatialFeaturePlot(BsILN8A, features = mucus)
ggsave(paste("BsILN8A/BsILN8A-mucus-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## prolif markers 
Stacked_VlnPlot(seurat_object = BsILN8A, features = prolif, x_lab_rotate = TRUE)
FeaturePlot(BsILN8A, features = prolif)
SpatialFeaturePlot(BsILN8A, features = prolif)



################################################################################
# BsILN8D  
#
# In this file I will import and process the successful mapping of the B. stephanieae whole animal spatial
# transcriptomics sample 8D which was mapped to the updated ncbi genome with improved annotations 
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

BsILN8D_lowresimage <- Read10X_Image(
  image.dir,
  image.name = "tissue_lowres_image.png",
  filter.matrix = TRUE)

img = Read10X_Image(image.dir, image.name = "tissue_hires_image.png")
img@scale.factors$lowres = img@scale.factors$hires 

BsILN8D <- Load10X_Spatial(
  data.dir,
  filename = "filtered_feature_bc_matrix.h5",
  assay = "Spatial",
  slice = "slice1",
  filter.matrix = TRUE,
  to.upper = FALSE,
  image = BsILN8D_lowresimage
)

st=format(Sys.time(), "%Y-%m-%d") 
st

# ================= PRE-PROCESSING =============================================
## "The initial preprocessing steps that we perform on the spot by gene expression data are similar to a typical scRNA-seq experiment.
## We first need to normalize the data in order to account for variance in sequencing depth across data points. We note that the 
## variance in molecular counts / spot can be substantial for spatial datasets, particularly if there are differences in cell density 
## across the tissue. We see substantial heterogeneity here, which requires effective normalization." 
## https://satijalab.org/seurat/articles/spatial_vignette


plot1 <- VlnPlot(BsILN8D, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(BsILN8D, features = "nCount_Spatial", pt.size.factor = 2) + theme(legend.position = "right")
plot3 <- SpatialFeaturePlot(BsILN8D, features = "nFeature_Spatial") + theme(legend.position = "right") +scale_fill_viridis()
wrap_plots(plot1, plot2)
ggsave(paste("BsILN8D/BsILN8D-summary-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

wrap_plots(plot1, plot2, plot3)
ggsave(paste("BsILN8D/BsILN8D-summaryplus-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

plot3
ggsave(paste("BsILN8D/BsILN8D-features-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

plot4 <- VlnPlot(BsILN8D, features = "nFeature_Spatial", pt.size = 0.1) + NoLegend()
plot4
wrap_plots(plot4, plot2, plot3)
ggsave(paste("BsILN8D/BsILN8D-summaryplus-features-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


BsILN8D <- subset(BsILN8D, nCount_Spatial>0) 


# ================= SCTransform  ===============================================
## "Note that this single command replaces NormalizeData(), ScaleData(), and FindVariableFeatures()"
## 3,000 variable features by default


BsILN8D <- SCTransform(BsILN8D, assay = "Spatial", verbose = FALSE)

saveRDS(BsILN8D, file = "BsILN8D_sct.rds")

BsILN8D <-readRDS("BsILN8D_sct.rds")

# ================= GENE EXPRESSION VISUALIZATION  =============================
## "In Seurat, we have functionality to explore and interact with the inherently visual nature of spatial
## data. The SpatialFeaturePlot() function in Seurat extends FeaturePlot(), and can overlay molecular 
## data on top of tissue histology."

top2 <- VariableFeatures(BsILN8D)[1:2]
top2

SpatialFeaturePlot(BsILN8D, features = c("LOC144956982", "LOC144956151"))
ggsave(paste("BsILN8D/BsILN8Dtop2vargenes-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

## Visualize with smaller spots and increased histology visible ---- 
### alpha is adjusting transparency with low expression more transparent and high expression more bold 

p1 <- SpatialFeaturePlot(BsILN8D, features =  c("LOC144956982", "LOC144956151"), pt.size.factor = 1)
p2 <- SpatialFeaturePlot(BsILN8D, features =  c("LOC144956982", "LOC144956151"), alpha = c(0.1, 1))
p1 + p2

ggsave(paste("BsILN8D/BsILN8Dtop2vargenes-parametercheck",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

## Check for cnidophage genes ----

SpatialFeaturePlot(BsILN8D, features = c("LOC144958377", "LOC144975168", "LOC144955852"))
ggsave(paste("BsILN8D/BsILN8D-cnidophage-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## Check for digestive cell genes ---- 

SpatialFeaturePlot(BsILN8D, features = c("LOC144967390", "LOC144974507", "LOC144968587"))
ggsave(paste("BsILN8D/BsILN8D-digestive-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## Check for hemocyte genes 
SpatialFeaturePlot(BsILN8D, features = c("LOC144977027","LOC144959451", "LOC144976705"))
ggsave(paste("BsILN8D/BsILN8D-hemocyte-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))
SpatialFeaturePlot(BsILN8C, features = c("LOC144977027","LOC144959451", "LOC144976705"))


# ================= PCA ANALYSIS  ==============================================
BsILN8D <- RunPCA(BsILN8D, features = VariableFeatures(object = BsILN8D), npcs=100) #shows top contributing features for the PCs
VizDimLoadings(BsILN8D, dims = 1:2, reduction = "pca") #shows the weightings of top contributing features to pcs 1 and 2
DimHeatmap(BsILN8D, dims = 1, cells = 500, balanced = TRUE) #plots heatmap of top 500 mist variable cells for PC1, with relative gene expression

ElbowPlot(BsILN8D, ndims = 100)
ElbowPlot(BsILN8D, ndims = 50) #ranks PCs by percentage of variation. A clear dropoff is sometimes seen.


ggsave("BsILN8D/BsILN8D_elbowplot50_SCT.pdf")


# ================= CLUSTERING ANALYSIS  =======================================
BsILN8D <- RunPCA(BsILN8D, features = VariableFeatures(object = BsILN8D), npcs=20) #shows top contributing features for the PCs
BsILN8D <- FindNeighbors(BsILN8D, dims = 1:20)
BsILN8D <- FindClusters(BsILN8D, resolution = 1) 
resolution.range <- seq(from = 0, to = 1, by = 0.1)

# Find clusters using a range of resolutions
BsILN8D <- Seurat::FindClusters(object = BsILN8D, resolution = resolution.range)

clustree(BsILN8D)
ggsave("BsILN8D/BsILN8D.clust_20PC_0_to_1_tree_SCT.pdf", width = 40, height = 30, units = c('cm'))


BsILN8D <- FindNeighbors(BsILN8D, dims = 1:20) #here construct k-nearst neighbours graoh based on euclidean distance in PCA space, then refine edge weights based on Jaccard similarity. this takes the number of PCs previously determined as important (here 10 PCs_)
BsILN8D <- FindClusters(BsILN8D, resolution = 0.5) #this iteratively groups cells using Louvain algorithm (default). Resolution sets the granularity. 0.4-1.2 gives good results for ~3K cells, with larger number suiting larger datasets.
BsILN8D <- RunUMAP(BsILN8D, dims = 1:20) #runs umap to visualize the clusters. Need to set the number of PCs
DimPlot(BsILN8D, reduction = "umap") #visulaises the UMAP
ggsave("BsILN8D/BsILN8Dclust_20PC_0.5res_SCT.pdf")


p1 <- DimPlot(BsILN8D, reduction = "umap", label = TRUE)
p2 <- SpatialDimPlot(BsILN8D, label = TRUE, label.size = 3)
p1 + p2
ggsave(paste("BsILN8D/BsILN8D-umapAndSpatial-20PC-res0.5",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))




# ================= SPATIALLY VARIABLE GENES  ===================================

BsILN8D <- FindSpatiallyVariableFeatures(BsILN8D, assay = "SCT", features = VariableFeatures(BsILN8D)[1:1000], selection.method = "moransi")


# ================= TOP FEATURES PER CLUSTER  ===================================

top.features = rownames(
  dplyr::slice_min(
    BsILN8D[["SCT"]]@meta.features,
    moransi.spatially.variable.rank,
    n = 12
  )
)
SpatialFeaturePlot(BsILN8D, features = top.features, ncol = 3, alpha = c(0.1, 1))
ggsave(paste("BsILN8D/BsILN8D-top6-spatiallyvariable-",st, ".pdf", sep = ""), width = 25, height = 35, units = c('cm'))
top.features

BsILN8D.markers_roc_no_lbls <- FindAllMarkers(BsILN8D, assay = "SCT", only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.2, test.use = "roc", return.thresh = 0.2)
BsILN8D.top5_roc_no_lbls=BsILN8D.markers_roc_no_lbls %>% group_by(cluster) %>% slice_max(myAUC, n = 5)# groups the markers by cluster, then picks the top 5 most differentially expressed markers

write.csv(BsILN8D.markers_roc_no_lbls, file = "BsILN8D/BsILN8D.markers_roc_no_lbls_res03.csv", row.names = TRUE)

saveRDS(BsILN8D, file = "BsILN8D_sct_20PC-res0.3.rds")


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
Stacked_VlnPlot(seurat_object = BsILN8D, features = cnido, x_lab_rotate = TRUE) # cluster 0 cnidophages
FeaturePlot(BsILN8D, features = cnido, order= TRUE)
SpatialFeaturePlot(BsILN8D, features = cnido)
SpatialFeaturePlot(BsILN8D, features = c("LOC144975168","LOC144965353", "LOC144966031"), alpha = c(0.1, 1), pt.size.factor = 2)
ggsave(paste("BsILN8D/BsILN8D-cnido-",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))


## cilia
Stacked_VlnPlot(seurat_object = BsILN8D, features = cilia, x_lab_rotate = TRUE)
SpatialFeaturePlot(BsILN8D, features = cilia)
## digestive markers 
Stacked_VlnPlot(seurat_object = BsILN8D, features = dg, x_lab_rotate = TRUE) # all clusters have digestive markers
FeaturePlot(BsILN8D, features = dg)
SpatialFeaturePlot(BsILN8D, features = dg)
SpatialFeaturePlot(BsILN8D, features = c("LOC144967390","LOC144974600", "LOC144974393"), alpha = c(0.1, 1), pt.size.factor = 2)
ggsave(paste("BsILN8D/BsILN8D-dig-",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))

## hemo markers 
Stacked_VlnPlot(seurat_object = BsILN8D, features = hemo, x_lab_rotate = TRUE)
FeaturePlot(BsILN8D, features = hemo)
SpatialFeaturePlot(BsILN8D, features = hemo)
ggsave(paste("BsILN8D/BsILN8D-hemo-",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))

## muscle markers 
Stacked_VlnPlot(seurat_object = BsILN8D, features = muscle, x_lab_rotate = TRUE)
FeaturePlot(BsILN8D, features = muscle, order= TRUE)
SpatialFeaturePlot(BsILN8D, features = muscle)

ggsave(paste("BsILN8D/BsILN8D-muscle-",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))


## muscle & cnido markers 
SpatialFeaturePlot(BsILN8D, features = c( "LOC144966031", "LOC144981108", "LOC144971545"), alpha = c(0.1, 1), pt.size.factor = 2)
ggsave(paste("BsILN8D/BsILN8D-muscle_cnido-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## mucus markers 
Stacked_VlnPlot(seurat_object = BsILN8D, features = mucus, x_lab_rotate = TRUE)
SpatialFeaturePlot(BsILN8D, features = mucus)
ggsave(paste("BsILN8D/BsILN8D-mucus-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


















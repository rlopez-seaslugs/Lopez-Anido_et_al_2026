################################################################################
# BsILN10A  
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

BsILN10A_lowresimage <- Read10X_Image(
  image.dir,
  image.name = "tissue_lowres_image.png",
  filter.matrix = TRUE)

img = Read10X_Image(image.dir, image.name = "tissue_hires_image.png")
img@scale.factors$lowres = img@scale.factors$hires 

BsILN10A <- Load10X_Spatial(
  data.dir,
  filename = "filtered_feature_bc_matrix.h5",
  assay = "Spatial",
  slice = "slice1",
  filter.matrix = TRUE,
  to.upper = FALSE,
  image = BsILN10A_lowresimage
)

st=format(Sys.time(), "%Y-%m-%d") 
st

# ================= PRE-PROCESSING =============================================
## "The initial preprocessing steps that we perform on the spot by gene expression data are similar to a typical scRNA-seq experiment.
## We first need to normalize the data in order to account for variance in sequencing depth across data points. We note that the 
## variance in molecular counts / spot can be substantial for spatial datasets, particularly if there are differences in cell density 
## across the tissue. We see substantial heterogeneity here, which requires effective normalization." 
## https://satijalab.org/seurat/articles/spatial_vignette


plot1 <- VlnPlot(BsILN10A, features = "nCount_Spatial", pt.size = 0.1) + NoLegend()
plot2 <- SpatialFeaturePlot(BsILN10A, features = "nCount_Spatial", pt.size.factor = 2) + theme(legend.position = "right")
plot3 <- SpatialFeaturePlot(BsILN10A, features = "nFeature_Spatial") + theme(legend.position = "right") +scale_fill_viridis()
wrap_plots(plot1, plot2)
ggsave(paste("BsILN10A/BsILN10A-summary-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

wrap_plots(plot1, plot2, plot3)
ggsave(paste("BsILN10A/BsILN10A-summaryplus-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

plot3
ggsave(paste("BsILN10A/BsILN10A-features-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

plot4 <- VlnPlot(BsILN10A, features = "nFeature_Spatial", pt.size = 0.1) + NoLegend()
plot4
wrap_plots(plot4, plot2, plot3)
ggsave(paste("BsILN10A/BsILN10A-summaryplus-features-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


BsILN10A <- subset(BsILN10A, nCount_Spatial>0) 


# ================= SCTransform  ===============================================
## "Note that this single command replaces NormalizeData(), ScaleData(), and FindVariableFeatures()"
## 3,000 variable features by default


BsILN10A <- SCTransform(BsILN10A, assay = "Spatial", verbose = FALSE)

saveRDS(BsILN10A, file = "BsILN10A_sct.rds")

BsILN10A <-readRDS("BsILN10A_sct.rds")

# ================= GENE EXPRESSION VISUALIZATION  =============================
## "In Seurat, we have functionality to explore and interact with the inherently visual nature of spatial
## data. The SpatialFeaturePlot() function in Seurat extends FeaturePlot(), and can overlay molecular 
## data on top of tissue histology."

top2 <- VariableFeatures(BsILN10A)[1:2]
top2

SpatialFeaturePlot(BsILN10A, features = c("LOC144956982", "LOC144956151"))
ggsave(paste("BsILN10A/BsILN10Atop2vargenes-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

y## Visualize with smaller spots and increased histology visible ---- 
### alpha is adjusting transparency with low expression more transparent and high expression more bold 

p1 <- SpatialFeaturePlot(BsILN10A, features =  c("LOC144956982", "LOC144956151"), pt.size.factor = 1)
p2 <- SpatialFeaturePlot(BsILN10A, features =  c("LOC144956982", "LOC144956151"), alpha = c(0.1, 1))
p1 + p2

ggsave(paste("BsILN10A/BsILN10Atop2vargenes-parametercheck",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

## Check for cnidophage genes ----

SpatialFeaturePlot(BsILN10A, features = c("LOC144958377", "LOC144975168", "LOC144955852"))
ggsave(paste("BsILN10A/BsILN10A-cnidophage-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## Check for digestive cell genes ---- 

SpatialFeaturePlot(BsILN10A, features = c("LOC144967390", "LOC144974507", "LOC144968587"))
ggsave(paste("BsILN10A/BsILN10A-digestive-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## Check for hemocyte genes 
SpatialFeaturePlot(BsILN10A, features = c("LOC144977027","LOC144959451", "LOC144976705"))
ggsave(paste("BsILN10A/BsILN10A-hemocyte-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


# ================= PCA ANALYSIS  ==============================================
BsILN10A <- RunPCA(BsILN10A, features = VariableFeatures(object = BsILN10A), npcs=100) #shows top contributing features for the PCs
VizDimLoadings(BsILN10A, dims = 1:2, reduction = "pca") #shows the weightings of top contributing features to pcs 1 and 2
DimHeatmap(BsILN10A, dims = 1, cells = 500, balanced = TRUE) #plots heatmap of top 500 mist variable cells for PC1, with relative gene expression

ElbowPlot(BsILN10A, ndims = 100)
ElbowPlot(BsILN10A, ndims = 50) #ranks PCs by percentage of variation. A clear dropoff is sometimes seen.
ggsave("BsILN10A/BsILN10A_elbowplot50_SCT.pdf")


# ================= CLUSTERING ANALYSIS  =======================================
BsILN10A <- RunPCA(BsILN10A,npcs=15)
BsILN10A <- FindNeighbors(BsILN10A, dims = 1:15)
BsILN10A <- FindClusters(BsILN10A, resolution = 1) 
resolution.range <- seq(from = 0, to = 1, by = 0.1)

# Find clusters using a range of resolutions
BsILN10A <- Seurat::FindClusters(object = BsILN10A, resolution = resolution.range)

clustree(BsILN10A)
ggsave("BsILN10A/BsILN10A.clust_15PC_0_to_1_tree_SCT.pdf", width = 40, height = 30, units = c('cm'))

BsILN10A <- RunPCA(BsILN10A,npcs=15)
BsILN10A <- FindNeighbors(BsILN10A, dims = 1:15) #here construct k-nearst neighbours graoh based on euclidean distance in PCA space, then refine edge weights based on Jaccard similarity. this takes the number of PCs previously determined as important (here 10 PCs_)
BsILN10A <- FindClusters(BsILN10A, resolution = 0.3) #this iteratively groups cells using Louvain algorithm (default). Resolution sets the granularity. 0.4-1.2 gives good results for ~3K cells, with larger number suiting larger datasets.
BsILN10A <- RunUMAP(BsILN10A, dims = 1:15) #runs umap to visualize the clusters. Need to set the number of PCs
DimPlot(BsILN10A, reduction = "umap") #visulaises the UMAP
ggsave("BsILN10A/BsILN10Aclust_15PC_0.3res_SCT.tiff")


p1 <- DimPlot(BsILN10A, reduction = "umap", label = TRUE)
p2 <- SpatialDimPlot(BsILN10A, label = TRUE, label.size = 3)
p1 + p2
p2
p1
ggsave(paste("BsILN10A/BsILN10A-umap-15PC-res0.3",st, ".tiff", sep = ""), width = 25, height = 25, units = c('cm'))



saveRDS(BsILN10A, file = "BsILN10A_sct_15pcao.3res.rds")

# ================= SPATIALLY VARIABLE GENES  ===================================

BsILN10A <- FindSpatiallyVariableFeatures(BsILN10A, assay = "SCT", features = VariableFeatures(BsILN10A)[1:1000], selection.method = "moransi")


# ================= TOP FEATURES PER CLUSTER  ===================================

top.features = rownames(
  dplyr::slice_min(
    BsILN10A[["SCT"]]@meta.features,
    moransi.spatially.variable.rank,
    n = 12
  )
)
SpatialFeaturePlot(BsILN10A, features = top.features, ncol = 3, alpha = c(0.1, 1))
ggsave(paste("BsILN10A/BsILN10A-top6-spatiallyvariable-",st, ".pdf", sep = ""), width = 25, height = 35, units = c('cm'))
top.features

BsILN10A.markers_roc_no_lbls <- FindAllMarkers(BsILN10A, assay = "SCT", only.pos = TRUE, min.pct = 0.2, logfc.threshold = 0.2, test.use = "roc", return.thresh = 0.2)
BsILN10A.top5_roc_no_lbls=BsILN10A.markers_roc_no_lbls %>% group_by(cluster) %>% slice_max(myAUC, n = 5)# groups the markers by cluster, then picks the top 5 most differentially expressed markers

write.csv(BsILN10A.markers_roc_no_lbls, file = "BsILN10A/BsILN10A.markers_roc_no_lbls_res0.8.csv", row.names = TRUE)

# ================= ID clusters  ===================================

# cell type markers 
cnido <- c( "LOC144975168","LOC144965353", "LOC144966031", "LOC144965549", "LOC144965353" ) 
hemo <- c("LOC144959451","LOC144976705")
dg<- c("LOC144967390","LOC144974507","LOC144975235","LOC144974395","LOC144974393") 
muscle <- c("LOC144981108", "LOC144971545")
cilia <- c("LOC144979624", "LOC144959723")
mucus <- c("LOC144966212")
prolif <- c("LOC144974890", "LOC144977464")

## cnidophage markers 
Stacked_VlnPlot(seurat_object = BsILN10A, features = "LOC144975168", x_lab_rotate = TRUE) # cluster 0 cnidophages
FeaturePlot(BsILN10A, features = cnido, order= TRUE)
SpatialFeaturePlot(BsILN10A, features = cnido)
SpatialFeaturePlot(BsILN10A, features = c("LOC144975168","LOC144965353", "LOC144975168"), alpha = c(0.1, 1), pt.size.factor = 2)
ggsave(paste("BsILN10A/BsILN10A-cnido-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))
SpatialFeaturePlot(BsILN10A, features = c("LOC144965353"), alpha = c(0.1, 1), pt.size.factor = 2)
FeaturePlot(BsILN10A, features = "LOC144965353")
ggsave(paste("BsILN10A/BsILN10A-LOC144965353-",st, ".tiff", sep = ""), width = 25, height = 25, units = c('cm'))

FeaturePlot(BsILN10A, features = "LOC144974507")
ggsave(paste("BsILN10A/BsILN10A-LOC144974507-",st, ".tiff", sep = ""), width = 25, height = 25, units = c('cm'))



## cilia
Stacked_VlnPlot(seurat_object = BsILN10A, features = cilia, x_lab_rotate = TRUE)
SpatialFeaturePlot(BsILN10A, features = cilia)
## digestive markers 
Stacked_VlnPlot(seurat_object = BsILN10A, features = dg, x_lab_rotate = TRUE) # all clusters have digestive markers
FeaturePlot(BsILN10A, features = dg)
SpatialFeaturePlot(BsILN10A, features = dg)
SpatialFeaturePlot(BsILN10A, features = c("LOC144967390","LOC144974600", "LOC144974393"), alpha = c(0.1, 1), pt.size.factor = 2)
ggsave(paste("BsILN10A/BsILN10A-dig-",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))

## hemo markers 
Stacked_VlnPlot(seurat_object = BsILN10A, features = hemo, x_lab_rotate = TRUE)
FeaturePlot(BsILN10A, features = hemo)
SpatialFeaturePlot(BsILN10A, features = hemo)
## muscle markers 
Stacked_VlnPlot(seurat_object = BsILN10A, features = muscle, x_lab_rotate = TRUE)
FeaturePlot(BsILN10A, features = muscle, order= TRUE)
SpatialFeaturePlot(BsILN10A, features = muscle)
## mucus markers 
Stacked_VlnPlot(seurat_object = BsILN10A, features = mucus, x_lab_rotate = TRUE)
SpatialFeaturePlot(BsILN10A, features = mucus)
## prolif markers 
Stacked_VlnPlot(seurat_object = BsILN10A, features = prolif, x_lab_rotate = TRUE)
FeaturePlot(BsILN10A, features = prolif)
SpatialFeaturePlot(BsILN10A, features = prolif)

# ================= C-TYPE LECTINS EXPLORATION  ================================
## for figure 
SpatialFeaturePlot(BsILN10A, features = c("LOC144976540", "LOC144968594", "LOC144976766", "LOC144975582", "LOC144969607", "LOC144955984", "LOC144974504"), ncol = 2)

SpatialFeaturePlot(BsILN10A, features = c("LOC144976540")) #"LOC144968594", "LOC144976766", "LOC144975582", "LOC144969607", "LOC144955984", "LOC144974504"))
ggsave(paste("BsILN10A/BsILN10A-LOC144976540-",st, ".pdf", sep = ""), width = 20, height = 20, units = c('cm'))

SpatialFeaturePlot(BsILN10A, features = c("LOC144968594")) #"LOC144976766", "LOC144975582", "LOC144969607", "LOC144955984", "LOC144974504"), ncol = 2)
ggsave(paste("BsILN10A/BsILN10A-LOC144968594-",st, ".pdf", sep = ""), width = 20, height = 20, units = c('cm'))

SpatialFeaturePlot(BsILN10A, features = c("LOC144976766")) #"LOC144975582", "LOC144969607", "LOC144955984", "LOC144974504"), ncol = 2)
ggsave(paste("BsILN10A/BsILN10A-LOC144976766-",st, ".pdf", sep = ""), width = 20, height = 20, units = c('cm'))

SpatialFeaturePlot(BsILN10A, features = c("LOC144975582")) #"LOC144969607", "LOC144955984", "LOC144974504"), ncol = 2)
ggsave(paste("BsILN10A/BsILN10A-LOC144975582-",st, ".pdf", sep = ""), width = 20, height = 20, units = c('cm'))

SpatialFeaturePlot(BsILN10A, features = c("LOC144974507")) #"LOC144955984", "LOC144974504"), ncol = 2)
ggsave(paste("BsILN10A/BsILN10A-LOC144974507-",st, ".pdf", sep = ""), width = 20, height = 20, units = c('cm'))

SpatialFeaturePlot(BsILN10A, features = c("LOC144969607"))
ggsave(paste("BsILN10A/BsILN10A-LOC144969607-",st, ".pdf", sep = ""), width = 20, height = 20, units = c('cm'))


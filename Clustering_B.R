######################################################
# SCTRANSFORM and CLUSTERING 
#
# GOAL: Redoing clustering to actually test out different PCs
######################################################

# ================= LIBRARIES ==========================
library(Seurat) #version 5.3.0
library(tidyr)
library(dplyr)
library(tibble)
library(stringr)
library(SingleCellExperiment)
library(ggplot2)
library(DropletUtils)
library(hdf5r)
library(BiocParallel)
library(scCustomize)
library(clustree)
library(ComplexHeatmap)

# ================= DATE =================================
st=format(Sys.time(), "%Y-%m-%d") 
st
# ================= LOAD DATA ==========================
sobj <- readRDS("sobj_filtered_doublets.rds")


# ================= SCTransform ==============
sobj <- SCTransform(sobj, verbose = FALSE)
saveRDS(sobj, file = "sobj_filtered_doublets_SCT.rds")



# ================= REDUCTIONS FIRST PASS ==============
sobj <- RunPCA(sobj, verbose = FALSE)

# ================= DIMENSTIONALITY =====================
## elbow plot
ElbowPlot(sobj, ndims = 50)

ggsave(paste("clustering/ElbowPlot",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


sobj <- RunPCA(sobj, verbose = FALSE, npcs = 20)

# ================= CLUSTERING EXPLORATION =====================

sobj <- FindNeighbors(sobj, reduction = "pca", dims=1:20)
sobj <- FindClusters(sobj, resolution = 1) 
resolution.range <- seq(from = 0, to = 2, by = 0.2)
sobj <- Seurat::FindClusters(object = sobj, resolution = resolution.range)
clustree(sobj) # resolution 0.8 looks the most stable

ggsave(paste("clustering/clustree",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))



# ================= FindNeightbors, FindClusters, RunUMAP  =====================

sobj <- FindNeighbors(sobj, dims = 1:20) 
sobj <- FindClusters(sobj, resolution = 0.8) 
sobj <- RunUMAP(sobj, dims = 1:20) 
DimPlot(sobj, reduction = "umap", label = TRUE) 
DimPlot(sobj, reduction = "pca")

saveRDS(sobj, file = "sobj_filtered_doublets_SCT_dims20_res0.8.rds")

# ================= IDENTIFYING CLUSTERS ================================== 

# Cnidophages - CLuster 20 
FeaturePlot(sobj, features = "LOC144958377", order = TRUE) # Mannose macrophage c-type lectin receptor
FeaturePlot(sobj, features = "LOC144975168", order = TRUE) # Collagen 8 alpha chain 

# Hemocytes 2, 24, 34, 35 
VlnPlot(sobj, features = c("LOC144977027"))  
FeaturePlot(sobj, features = "LOC144977027", order = TRUE) # friend leukaemia integration 1
FeaturePlot(sobj, features = "LOC144959451", order = TRUE) # Hemicentin 2
VlnPlot(sobj, features = c("LOC144959451"))  
FeaturePlot(sobj, features = "LOC144966089", order = TRUE) # NK2 Homeobox 5
VlnPlot(sobj, features = c("LOC144966089"))  
FeaturePlot(sobj, features = "LOC144976705", order = TRUE) # Macrophage mannose receptor 2-like
VlnPlot(sobj, features = c("LOC144976705"))  


# Digestive gland cells --> cluster 8, 17, 22, 4, 40 
FeaturePlot(sobj, features = "LOC144967390", order = TRUE) # Ferritin soma 
VlnPlot(sobj, features = c("LOC144967390"))  
FeaturePlot(sobj, features = "LOC144974507", order = TRUE) # C-type lectin-like receptor
VlnPlot(sobj, features = c("LOC144974507"))  
FeaturePlot(sobj, features = "LOC144975235", order = TRUE) # C-type lectin domain family 4 member G 
VlnPlot(sobj, features = c("LOC144975235"))  
FeaturePlot(sobj, features = "LOC144974393", order = TRUE)  # C-type lectin and zinc metallopeptidases containing
VlnPlot(sobj, features = c("LOC144974393"))  

# Muscle cells --> clusters 3, 19 
FeaturePlot(sobj, features = "LOC144981108", order = TRUE) # Collagen alpha-6(IV) chain
VlnPlot(sobj, features = c("LOC144981108"))  
FeaturePlot(sobj, features = "LOC144971545", order = TRUE) # Paramyosin-like
VlnPlot(sobj, features = c("LOC144971545"))  

# Neural cells --> clusters 12, 15, 18, 23, 26, 27, 28, 31, 32, 36, 39 
FeaturePlot(sobj, features = "LOC144965321", order = TRUE) # Synaptotagmin-11 
VlnPlot(sobj, features = c("LOC144965321"))  

# Proliferating cells --> cluster 7 
FeaturePlot(sobj, features = "LOC144974890", order = TRUE) # Mcm2
VlnPlot(sobj, features = c("LOC144974890"))  
FeaturePlot(sobj, features = "LOC144977464", order = TRUE) # Mcm4
VlnPlot(sobj, features = c("LOC144977464"))  

# Mucus cells 5, 9, 11, 16, 28, 29, 42
FeaturePlot(sobj, features = "LOC144966212", order = TRUE) # Mucin2
VlnPlot(sobj, features = c("LOC144966212"))  
FeaturePlot(sobj, features = "LOC144960423", order = TRUE) # C-type lectin receptor
VlnPlot(sobj, features = c("LOC144960423"))  


# Ciliated cells --> clusters 0, 6, 10, 12, 15, 27, 31, 32, 36, 39, 41, 42
FeaturePlot(sobj, features = "LOC144973134", order = TRUE) # stereocilin
VlnPlot(sobj, features = c("LOC144973134"))  
FeaturePlot(sobj, features = "LOC144979624", order = TRUE) # DBH-like monooxygenase protein 1
VlnPlot(sobj, features = c("LOC144979624"))  

"Unknown"

# ================= CLUSTER ANNOTATIONS ================================== 

cluster_cellannotations <- c(
  "0" = "Ciliated cells",
  "1" = "Unknown",
  "2" = "Hemocytes",
  "3" = "Muscle cells",
  "4" = "Digestive cells",
  "5" = "Mucus cells",
  "6" = "Ciliated cells",
  "7" = "Proliferating cells",
  "8" = "Digestive cells",
  "9" = "Mucus cells",
  "10" = "Ciliated cells",
  "11" = "Mucus cells",
  "12" = "Neural cells",
  "13" = "Unknown",
  "14" = "Unknown",
  "15" = "Neural cells",
  "16" = "Mucus cells",
  "17" = "Digestive cells",
  "18" = "Neural cells",
  "19" = "Muscle cells",
  "20" = "Cnidophages",
  "21" = "Unknown",
  "22" = "Digestive cells",
  "23" = "Neural cells",
  "24" = "Hemocytes",
  "25" = "Unknown",
  "26" = "Neural cells",
  "27" = "Neural cells",
  "28" = "Neural cells",
  "29" = "Mucus cells",
  "30" = "Mucus cells",
  "31" = "Neural cells",
  "32" = "Neural cells",
  "33" = "Unknown",
  "34" = "Hemocytes",
  "35" = "Hemocytes",
  "36" = "Neural cells",
  "37" = "Unknown",
  "38" = "Unknown",
  "39" = "Neural cells",
  "40" = "Digestive cells",
  "41" = "Ciliated cells",
  "42" = "Ciliated cells",
  "43" = "Unknown", 
  "44" = "Unknown"
)

clusters <- sobj$seurat_clusters
annotations <- cluster_cellannotations[as.character(clusters)]
sobj@meta.data$cell_annotation <- annotations

saveRDS(sobj, file = 'sobj_dims20_res0.8cellann.rds')

# ================= FindAllMarkers ================================== 
sobj_markers <- FindAllMarkers(sobj, only.pos = TRUE)
filteredsobj <- sobj_markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1.5) %>%
  dplyr::filter(p_val_adj < 0.0001) 
write.csv(filteredsobj, "sobj_sct_dims20_res0.8markers_log2FC2pval0.0001.csv")



# ================= BEAUTIFICATION FOR MANUSCRIPT ================================== 
## Adding color scheme to sobj_dims20_res0.8 for manuscript figures  ----



color_palette2 <- c("#80DEEA", "#D1D1D1", "#FF8989", "#FF5D00", "#AED581",#4
                   "#9E9D24", "#80DEEA", "#FFCC80", "#AED581", "#9E9D24",#9
                   "#80DEEA", "#9E9D24", "#1F8F99", "#D1D1D1", "#D1D1D1",#14
                   "#1F8F99", "#9E9D24", "#AED581", "#1F8F99", "#FF5D00",#19
                   "#C29DFF", "#D1D1D1", "#AED581", "#1F8F99", "#FF8989",#24
                   "#D1D1D1", "#1F8F99", "#1F8F99", "#1F8F99", "#9E9D24",#29
                   "#9E9D24", "#1F8F99", "#1F8F99", "#D1D1D1", "#FF8989",#34
                   "#FF8989", "#1F8F99", "#D1D1D1", "#D1D1D1", "#1F8F99",#39
                   "#AED581", "#80DEEA", "#80DEEA", "#D1D1D1", "#D1D1D1") #4





## Feature plots
cluster8_tfs <- c("LOC144968167", "LOC144981008", "LOC144957689") #LOC144968167 is not signficantly upregulated in cluster 8 
FeaturePlot(sobj, features = cluster8_tfs, order = TRUE) 
ggsave(paste("s_figs/cluster8_tfs",st, ".pdf", sep = ""), width = 25, height = 20, units = c('cm'))

# prolif_markers 

FeaturePlot(sobj, features = "LOC144977464", order = TRUE) 
ggsave(paste("fig5/prolif_markers_LOC144977464",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))
FeaturePlot(sobj, features = "LOC144974890", order = TRUE) 
ggsave(paste("fig5/prolif_markers_LOC144974890",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))
FeaturePlot(sobj, features = "LOC144980980", order = TRUE) 
ggsave(paste("fig5/prolif_markers_LOC144980980",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))
FeaturePlot(sobj, features = "LOC144964541", order = TRUE) 
ggsave(paste("fig5/prolif_markers_LOC144964541",st, ".tiff", sep = ""), width = 25, height = 15, units = c('cm'))


## Feature plots

subset_phagocytes <- subset(sobj, idents = c("20", "2","24", "34", "35", "8", "17", "22", "4", "40" ))
FeaturePlot(subset_phagocytes, features = "LOC144958377", order = TRUE) # Mannose macrophage c-type lectin receptor
ggsave(paste("fig1/featureplot_LOC144958377",st, ".pdf", sep = ""), width = 25, height = 20, units = c('cm'))
FeaturePlot(subset_phagocytes, features = "LOC144958377", order = TRUE) # Mannose macrophage c-type lectin receptor

FeaturePlot(sobj, features = "LOC144967390", order = TRUE) # Ferritin soma 
ggsave(paste("fig1/featureplot_LOC144967390B",st, ".pdf", sep = ""), width = 25, height = 20, units = c('cm'))

FeaturePlot(subset_phagocytes, features = "LOC144959451", order = TRUE) # Hemicentin 2
ggsave(paste("fig1/featureplot_LOC144959451",st, ".pdf", sep = ""), width = 25, height = 20, units = c('cm'))

FeaturePlot(subset_phagocytes, features = "LOC144974507", order = TRUE) # C-type lectin-like receptor
ggsave(paste("fig1/featureplot_LOC144974507",st, ".pdf", sep = ""), width = 25, height = 20, units = c('cm'))



## New umap ----
p <- DimPlot(object = sobj, 
             reduction = "umap",
             label = TRUE, 
             label.size = 3,
             cols = color_palette2[1:45],
             label.box = TRUE,
             pt.size = 1)


p

ggsave(paste("clustering/umap_sobj_dims20_res0.8",st, ".pdf", sep = ""), width = 25, height = 20, units = c('cm'))





Stacked_VlnPlot(seurat_object = sobj, features = c("LOC144974600", "LOC144967390"), x_lab_rotate = TRUE, colors_use = color_palette)




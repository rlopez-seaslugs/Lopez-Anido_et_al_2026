######################################################
# Exploration of subclustering 
#
# GOAL: Test to see if we can identify populations or subpopulations in the cnidophage cluster by reclustering cluster 22 (cnidopahges) 
######################################################

# ================= LIBRARIES ==========================
library(Seurat) #version 5.3.0
library(tidyr)
library(dplyr)
library(tibble)
library(stringr)
library(ggplot2)
library(DropletUtils)
library(BiocParallel)
library(scCustomize)

# ================= DATE =================================
st=format(Sys.time(), "%Y-%m-%d") 
st

# ================= LOAD DATA ==========================
sobj <- readRDS("sobj_dims20_res0.8cellann.rds")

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


color_2 <- c("#80DEEA", "#D1D1D1","#80DEEA","#9E9D24", "#1F8F99", "#D1D1D1", "#D1D1D1",
             "#1F8F99", "#9E9D24", "#AED581", "#1F8F99", "#FF5D00","#FF8989", "#C29DFF", "#C29DFF", 
             "#C29DFF", "#D1D1D1", "#AED581", "#1F8F99", "#FF8989", "#D1D1D1", "#1F8F99", "#1F8F99", "#1F8F99", "#9E9D24",
             "#FF5D00", "#9E9D24", "#1F8F99", "#1F8F99", "#D1D1D1", "#FF8989", "#FF8989", "#1F8F99", "#D1D1D1", "#D1D1D1", "#1F8F99", 
             "#AED581", "#AED581", "#80DEEA", "#80DEEA", "#D1D1D1", "#D1D1D1", "#9E9D24", "#80DEEA", "#FFCC80", "#AED581", "#9E9D24")

             
             
             
color_3 <- c("#80DEEA", "#D1D1D1", "#FF8989", "#FF5D00", "#AED581",#4
             "#9E9D24", "#80DEEA", "#FFCC80", "#AED581", "#9E9D24",#9
             "#80DEEA", "#9E9D24", "#1F8F99", "#D1D1D1", "#D1D1D1",#14
             "#1F8F99", "#9E9D24", "#AED581", "#1F8F99", "#FF5D00",#19
             "#C29DFF", "#C29DFF", "#C29DFF", "#D1D1D1", "#AED581", "#1F8F99", "#FF8989",#24
             "#D1D1D1", "#1F8F99", "#1F8F99", "#1F8F99", "#9E9D24",#29
             "#9E9D24", "#1F8F99", "#1F8F99", "#D1D1D1", "#FF8989",#34
             "#FF8989", "#1F8F99", "#D1D1D1", "#D1D1D1", "#1F8F99",#39
             "#AED581", "#80DEEA", "#80DEEA", "#D1D1D1", "#D1D1D1") #44
            
             
          



# ================= FindSubCluster  ==========================
## Resolution 0.1
subcluster20 <- FindSubCluster(
  sobj,
  20,
  "SCT_snn",
  subcluster.name = "sub20",
  resolution = 0.4,
  algorithm = 1
)


saveRDS(subcluster20, file = "subcluster20.rds")



p <- DimPlot(object = subcluster20, 
             reduction = "umap",
             label = TRUE, 
             group.by = "sub20",
             label.size = 3,
             label.box = TRUE,
             pt.size = 1,
             cols = color_2 [1:49])

p

ggsave(paste("s_figs/subcluster22_umap",st, ".pdf", sep = ""), width = 25, height = 20, units = c('cm'))


subcluster20 <- SetIdent(subcluster20, value = subcluster20@meta.data$sub20)

subcluster20_markers <- FindAllMarkers(subcluster20, only.pos = TRUE)


subcluster20_markers <- subcluster20_markers %>%
  group_by(cluster) %>%
  dplyr::filter(avg_log2FC > 1.5) %>%
  dplyr::filter(p_val_adj < 0.0001) 
write.csv(subcluster20_markers, "/Users/rlopez-anido/RGGS/21_Chapters/Chapter1/0_NewGTF_Oct2026/R_spreadsheets/subcluster20_markers_log2FC2pval0.0001.csv")


# cnidophage subcluster specifically 
order <- c("0", "1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "11", "12", "13", "14", "15", "16", "17", 
           "18", "19", "20_0", "20_1", "20_2", "21", "22", "23", "24", "25", "26", "27", 
           "28", "29", "30", "31", "32", "33", "34", "35", "36", "37", "38", "39", "40", "41", "42", "43", "44")


levels(subcluster20) <- order
genes <- c("LOC144956165", "LOC144968620", "LOC144976899", "LOC144958106", "LOC144967492", "LOC144966471", "LOC144967511", "LOC144959349", "LOC144962581", "LOC144965353", "LOC144975168", "LOC144965549", "LOC144955818", "LOC144955852", "LOC144973389")
Stacked_VlnPlot(seurat_object = subcluster20, features = genes, x_lab_rotate = TRUE,
                colors_use = color_3)

ggsave(paste("s_figs/subcluster20violinplot",st, ".pdf", sep = ""), width = 27, height = 27, units = c('cm'))

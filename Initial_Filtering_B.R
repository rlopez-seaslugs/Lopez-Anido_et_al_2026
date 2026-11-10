# ================= LIBRARIES =============================
library(Seurat) #version 5.3.0
library(tidyr)
library(dplyr)
library(tibble)
library(stringr)
library(scDblFinder)
library(SingleCellExperiment)
library(ggplot2)
library(DropletUtils)
library(hdf5r)
library(BiocParallel)
library(patchwork)
library(rtracklayer)

# ================= DATE =================================
st=format(Sys.time(), "%Y-%m-%d") 
st
# ================= DATA =================================
### Set working directory 
setwd("/Volumes/MyPassport_Lopez/4_bssc_cerata_Oct2026/outs")
### Read count matrix from 10X CellRanger hdf5 file
sobj.data <- Read10X_h5("filtered_feature_bc_matrix.h5")

# ================= SEURAT OBJECT =================================
sobj <- CreateSeuratObject(counts = sobj.data, project = "cerata")

## Pre-filtering number of genes and cells 
dim(sobj) # [1] 24817 16858

# ================= QUALITY CONTROL VISUALIZATION  =================================
## Quality control visualizations based on http://barc.wi.mit.edu/education/hot_topics/scRNAseq_2021/SingleCell_Seurat_2021.html 
## Looking at gene counts 
minFeatures <- 200
maxFeatures <- 4000
minCounts <- 1000
maxCounts <- 30000

nFeatures <- data.frame(
  index = 1:ncol(sobj),
  nFeature_RNA = sobj@meta.data$nFeature_RNA
)


nFeatures <- sobj@meta.data |>
  as.data.frame() |>
  select(nFeature_RNA) |>
  arrange(nFeature_RNA) |>
  mutate(index=1:n())
p1 <- ggplot(nFeatures, aes(x=index, y=nFeature_RNA)) +
  geom_point() +
  geom_hline(yintercept=minFeatures, color="magenta") +
  geom_hline(yintercept=maxFeatures, color="gold") +
  ggtitle("Features") +
  xlab("cell") +
  ylab("nFeatures (log10 scale)") +
  scale_y_continuous(trans='log10', labels = scales::comma_format()) +
  theme_minimal() 

## Looking at gene counts 
nCounts <- sobj@meta.data |>
  as.data.frame() |>
  select(nCount_RNA) |>
  arrange(nCount_RNA) |>
  mutate(index=1:n())
p2 <- ggplot(nCounts, aes(x=index, y=nCount_RNA)) +
  geom_point() +
  geom_hline(yintercept=minCounts, color="magenta") +
  geom_hline(yintercept=maxCounts, color="gold") +
  ggtitle("counts") +
  xlab("cell") +
  ylab("nCounts (log10 scale)") +
  scale_y_continuous(trans='log10', labels = scales::comma_format()) +
  theme_minimal()

p <- p1 + p2
p
setwd("/Users/rlopez-anido/RGGS/21_Chapters/Chapter1/0_NewGTF_Oct2026/R_plots")
ggsave(paste("QC/Bssccerata_b_qcplots",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


## Quality control visualizations based on Seurat pipeline

## mitochondrial genes 
### get all mitochondrial genes from genome 

bste_extended_filtered.gtf <- import("/Users/rlopez-anido/RGGS/21_Chapters/Bste_1.3/Oct_2026_GTF_troy/gtf/bste_extended_isoquant_filtered.gtf")

mito.genes <- bste_extended_filtered.gtf[
  bste_extended_filtered.gtf$type == "gene" &
    seqnames(bste_extended_filtered.gtf) == "Mito"
]$gene_id

mito.genes <- sub("^MT-", "", mito.genes)


sobj[["percent.mt"]] <- PercentageFeatureSet(sobj, features = intersect(mito.genes, rownames(sobj)))

summary(sobj$percent.mt)

## visualizations
VlnPlot(
  sobj,
  features = c("nFeature_RNA", "nCount_RNA", "percent.mt"),
  ncol = 3
)

ggsave(paste("QC/Bssccerata_b_seuratqcplots",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))


plot1 <- FeatureScatter(sobj, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(sobj, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot1 + plot2

ggsave(paste("QC/Bssccerata_b_seuratqcplots",st, ".pdf", sep = ""), width = 25, height = 15, units = c('cm'))



# ================= FILTERING  =================================
# Filtering based on genes & UMI & mitochondrial gene expression
sobj <- subset(sobj, subset = nFeature_RNA > 200 & nFeature_RNA < 4000 & nCount_RNA > 1000 & nCount_RNA < 30000 & percent.mt < 30) # modified for filtering outliers
dim(sobj) #24817 10414 
saveRDS(sobj, file = "sobj_filtered.rds")



# ================= DOUBLETS  =================================
# Remove doublets with scDblFinder
## set random seed 
SEED <- 42
set.seed(SEED)

# SerialParam is used to define that tasks should be run serially
# RNGseed=SEED sets the random number generator to the specific value in SEED 
bp <- SerialParam(RNGseed=SEED)

## Function to add doublets
getDoublets <- function(sobj, dbr_per1k = 0.004, BPPARAM = bp) {
  
  # Get counts matrix in a way compatible with Assay v5
  
  counts_matrix <- GetAssayData(sobj, layer = "counts")
  
  sce <- SingleCellExperiment(
    assays = list(counts = counts_matrix),
    colData = S4Vectors::DataFrame(lane = sobj$orig.ident)
  )
  
  sce <- scDblFinder(sce, samples = "lane", dbr.per1k = dbr_per1k, BPPARAM = BPPARAM)
  
  
  # Add doublet info back to Seurat object
  sobj$doublets <- sce$scDblFinder.class
  
  return(sobj)
}

sobj <- getDoublets(sobj, dbr_per1k = 0.004, BPPARAM = bp)

### Check the results
table(sobj$doublets) #doublet 929

## Filtering Doublets
removeDoublets <- function(sobj, ident="doublets", toRemove="doublet") {
  sobj <- SetIdent(sobj, value=ident)
  singlets <- WhichCells(sobj, idents=c(toRemove), invert=T)
  sobj <- subset(sobj, cells=singlets)
  return(sobj)
}

sobj <- removeDoublets(sobj)

dim(sobj) #[1] 24817  9485


# ================= SAVE RDS  =================================
saveRDS(sobj, file = "sobj_filtered_doublets.rds")










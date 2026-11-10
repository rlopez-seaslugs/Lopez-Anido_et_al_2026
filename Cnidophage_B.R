
######################################################
# CNIDOPHAGE CHARACTERIZATION 
#
# GOAL: Identify top genes in cnidophage cluster 
######################################################

# ================= LIBRARIES ==========================
library(Seurat) #version 5.3.0
library(tidyr)
library(dplyr)
library(stringr)
library(ggplot2)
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

# ================= Count number of cells in cnidophage cluster ==================
table(Idents(sobj)) #187 cells in cnidohage cluster


# ================= Top 10 most overexpressed (highest log2FC) ==================
top10_log2fc <- c("LOC144967447","LOC144963680", "LOC144965465", "LOC144955851", "LOC144970126", "LOC144959709", "LOC144969992", "LOC144963320", "LOC144958777", "LOC144956166")
Stacked_VlnPlot(seurat_object = sobj, features = top10_log2fc, x_lab_rotate = TRUE, group.by = "cell_annotation", colors_use = color_palette_cellann)

# ================= Top 20 most overexpressed (highest log2FC) ==================

top20_log2fc <- c("LOC144967447", #organic cation transporter protein-like
                  "LOC144965465", # Unchar680 (no clear homologs)
                  "LOC144963680", # serine beta-lactamase-like 
                  "LOC144955851",# Unchar851 (no clear homologs)
                  "LOC144970126",# allene oxide synthase-lipoxygenase protein-like 
                  "LOC144969992",# patatin-like phospholipase domain-containing 
                  "LOC144963320",# Ependymin-related protein 1
                  "LOC144959709",# Unchar709 (no clear homologs)
                  "LOC144958777",# ShK toxin domain-containing
                  "LOC144976258",#  adenosylhomocysteinase A-like (Ahcyl1-like)
                  "LOC144956166",# Unchar166(no clear homologs)
                  "LOC144955818",# actin-like
                  "LOC144975168",# collagen alpha-1(VIII) chain
                  "LOC144959485",# Unchar485 (no clear homologs)
                  "LOC144962581",# Unchar581 (no clear homologs
                  "LOC144976706",# solute carrier family 22 member 4-like
                  "LOC144958377",# macrophage mannose receptor 1-like
                  "LOC144965549",# Unchar549
                  "LOC144974473",# Unchar473 (no clear homologs)
                  "LOC144965353"# von willebrand factor type C domain-containing
)
top20_log2fc <- unique(top20_log2fc) # Remove redundant gene ids 


# =================  phagocytosis-related genes of interest ==================

# "#" didn't make the adjusted pvalue or log fc cutoffs 
phagocytosis <- c ( "LOC144958377", # macrophage mannose receptor 1-like 
                    "LOC144965353", # von willebrand factor type C domain-containing
                    "LOC144955818", # cell membrane remodeling
                    "LOC144959889", # cell membrane remodeling
                    "LOC144957300", # cell membrane remodeling
                    "LOC144971208", # cell membrane remodeling 
                    "LOC144975168", # cell membrane remodeling (collagen alpha chain) 
                    #"LOC144956720", # dnaJ homolog subfamily C member 27-like (GTPase)
                   # "LOC144976699", # GTPase-activating protein
                   # "LOC144976941", # exocyst complex component 2-like (phagosome formation importance )
                    "LOC144967447", # transmembrane transporter genes (Slc22)
                    "LOC144976706", # transmembrane transporter genes (Slc22a4)
                    "LOC144974473", # transmembrane transporter genes (Mfs-domain)
                    "LOC144975783", # transmembrane transporter genes (Slc22-like)
                    "LOC144964724", # transmembrane transporter genes (Slc5a8)
                    "LOC144981014", # transmembrane transporter genes (Mfs-domain)
                   # "LOC144981155", # transmembrane transporter genes (Mfs-domain)
                    #"LOC144958397", # transmembrane transporter genes (Slc25a21)
                   # "LOC144965640", # transmembrane transporter genes (Slc7a9)
                    "LOC144964830", # lysosomal transporter (battenin-like)
                    #"LOC144968008", # lysosomal transporter proton-coupled steroid conjugate and bile acid symporter SLC46A3-like
                    #"LOC144977658", # transporter ( b(0,+)-type amino acid transporter 1-like)
                    #"LOC144977532", # abc transport (multidrug resistance-associated protein 1-like)
                   # "LOC144957765", # abc transport (ATP-binding cassette sub-family B member 10, mitochondrial)
                    "LOC144967381", # vesicle-mediated protein trafficking (vacuolar protein sorting-associated protein 8 homolog)
                    "LOC144969992") # lipid metabolism related (lipid acyl hydrolase domain containing)
                   # "LOC144976924"  # lipid metabolism related (protein VAC14 homolog


phagocytosis <- unique(phagocytosis) # Remove redundant gene ids 

## ================= FIGURES FOR MANUSCRIPT  ==================
Stacked_VlnPlot(seurat_object = sobj, features = top20_log2fc, x_lab_rotate = TRUE, group.by = "cell_annotation", colors_use = color_palette_cellann)
ggsave(paste("fig2/cnido_top20_log2fc",st, ".pdf", sep = ""), width = 22, height = 25, units = c('cm'))


### specify SCpubr v1.1.2 

renv::init()
renv::install("SCpubr@1.1.2")
library(SCpubr) 

SCpubr::do_DotPlot(sample = sobj, 
                   features = phagocytosis,
                   group.by = "cell_annotation",
                   flip = TRUE,
                   plot.title = "phagocytosis genes of interest") + theme(axis.text.x = element_text(size = 6))
ggsave(paste("fig2/cnido_phagocytosis",st, ".pdf", sep = ""), width = 22, height = 27, units = c('cm'))




# ================= Top 10 most cnidophage specific (highest dif between pct1 and pct 2) ==================
cnido_specific <- c("LOC144966031", "LOC144958377", "LOC144955852", "LOC144975168", "LOC144965353", "LOC144962581", "LOC144965549", "LOC144959889", "LOC144974520", "LOC144955818") #based on differences between pct 1 and pct 2
Stacked_VlnPlot(seurat_object = sobj_3sct, features = cnido_specific, x_lab_rotate = TRUE, group.by = "cell_annotation", colors_use = color_palette)
FeaturePlot(sobj_3sct, features = cnido_specific)



# ================= TRANSCRIPTION FACTORS UPREGULATED IN CNIDOPHAGES ==================
# upregulated in cluster 22
# LOC144970881 - mitotic spindle assembly checkpoint protein MAD2B-like, GO term transcription DNA binding
# LOC144979467 - LIM homeobox transcription factor 1-beta-like
# LOC144959195 - GO term transcription factor - NP_000391.1 | ERCC2 | general transcription and DNA repair factor IIH helicase subunit XPD isoform 1 [Homo sapiens]
# 








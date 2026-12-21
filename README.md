# Lopez-Anido_et_al_2026

[The molecular underpinnings of a novel phagocyte in the nudibranch _Berghia stephanieae_ (Á. Valdés, 2005)](https://www.biorxiv.org/content/10.64898/2026.12.18.774921v1)

Rebecca N. Lopez-Anido, Luiza de Oliveira Saad, Chloe McGibbon, Teresa Attenborough, Kate A. Rawlinson, Peter W. Reddien, Jessica A. Goodheart


## sbatch scripts for space ranger (spatial transcriptomic analysis) 
scripts based on pipeline from [10X genomics](https://www.10xgenomics.com/support/software/space-ranger/latest)

- **spaceranger_mkref.sh** : generates reference for space ranger using _B. stephanieae_ improved GTF file and genome fasta file
- **submit_spaceranger_count_BsILN8A_manual_Bste_1_3_Oct2026**: mapping BsILN8A (whole animal section 1) to reference 
- **submit_spaceranger_count_BsILN8B_manual_Bste_1_3_Oct2026**: mapping BsILN8B (whole animal section 2) to reference 
- **submit_spaceranger_count_BsILN8C_manual_Bste_1_3_Oct2026**: mapping BsILN8C (whole animal section 3) to reference 
- **submit_spaceranger_count_BsILN8D_manual_Bste_1_3_Oct2026**: mapping BsILN8D (whole animal section 4) to reference 
- **submit_spaceranger_count_BsILN10A_manual_Bste_1_3_Oct2026**: mapping BsILN10A (cerata only section 1) to reference 


## sbatch scripts for cell ranger (single-cell analysis) 
scripts based on pipeline from [10X genomics](https://www.10xgenomics.com/support/software/cell-ranger/latest)


- **submit_cellranger_ref_Oct2026.sh** : generates reference for space ranger using _B. stephanieae_ improved GTF file and genome fasta file
- **submit_cellranger_count_cerata_oct2026.sh**: mapping of cerata single-cell reads to reference


## R scripts for single-cell and spatial transcriptomic analyses 

- **Initial_Filtering_B.R** : preprocessing and filtering of single-cell data
- **Clustering_B.R** : SCTransform, FindNeightbors, FindClusters, RunUMAP, and cluster identification
- **Cnidophage_B.R** : identificaiton and visualization of genes enriched in the cnidophage cluster
- **Cluster_NeighborJoining.R**: cell cluster neighbor-joining tree analysis based on methods from Musser et al. 2021
- **Cluster_tree_centroid.R** : cell cluster centroid analysis based on methods from Musser et al. 2021 and Bump et al. 2026
- **Clectins_B.R** : analysis of c-type lectins expressed in different cell types
- **20subclusters.R** : subcluster analysis of cnidophages (cluster 20)
- **BsILN8A_oct2026.R** : preprocessing, SCTransform, FindNeightbors, FindClusters, RunUMAP, and cluster identification for spatial sample BsILN8A (whole animal section 1)
- **BsILN8B_oct2026.R** : preprocessing, SCTransform, FindNeightbors, FindClusters, RunUMAP, and cluster identification for spatial sample BsILN8B (whole animal section 2)
- **BsILN8C_oct2026.R** : preprocessing, SCTransform, FindNeightbors, FindClusters, RunUMAP, and cluster identification for spatial sample BsILN8C (whole animal section 3)
- **BsILN8D_oct2026.R** : preprocessing, SCTransform, FindNeightbors, FindClusters, RunUMAP, and cluster identification for spatial sample BsILN8D (whole animal section 4)
- **BsILN10A_oct2026.R** : preprocessing, SCTransform, FindNeightbors, FindClusters, RunUMAP, and cluster identification for spatial sample BsILN10A (cerata only section 1)

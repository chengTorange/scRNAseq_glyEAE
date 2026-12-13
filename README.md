# scRNAseq_glyEAE

# Single-Cell Transcriptomic and UK Biobank Cohort Analyses

This project contains code for mouse single-cell RNA sequencing (scRNA-seq) analysis and a separate retrospective UK Biobank (UKB) cohort analysis. The single-cell analyses cover quality control, cell type annotation, subpopulation analysis, inference of cell–cell communication, and comparisons of cell type composition. The UKB analysis examines the association between exposure to prescribed muscarinic acetylcholine receptor (mAChR) antagonists and multiple sclerosis (MS).

## Files

| File | Description |
| --- | --- |
| `00` (`mseu1.rds`) | Provides the cell type–annotated Seurat object. Load it as `mseu1` for downstream analyses. |
| `01_create_seurat_object.R` | Reads the 10x gene expression matrix for each sample, performs quality control and doublet filtering, and saves the merged Seurat object as `mseu1_count.rds`. |
| `02_Reduction_Clustering.R` | Normalizes expression data, selects highly variable genes, performs PCA, UMAP, and clustering, and exports cluster marker genes. |
| `03_Clustering and Annotation.R` | Annotates major cell types by cluster ID, generates UMAP and marker gene plots, and saves `mseu1.rds` and `mseu1.pca.seu.rds`. |
| `04_MDM_subgroup.R` | Annotates monocyte-derived macrophage (MDM) subpopulations, summarizes their proportions, and performs differential expression and GO/KEGG enrichment analyses. |
| `05_Microglia_subgroup.R` | Annotates microglial subpopulations, summarizes their proportions, and performs differential expression and GO enrichment analyses. |
| `06_Oligodendrocyte_subgroup.R` | Annotates oligodendrocyte subpopulations, summarizes their proportions, and performs differential expression and GO/KEGG enrichment analyses. |
| `07_CellChat.R` | Uses a mouse ligand–receptor database to infer and compare cell–cell communication between `con1` and `thr1`. Exports interaction tables and generates network plots. |
| `08_UKB_retrospective_cohort_analysis.R` | Prepares UKB prescription, diagnosis, and covariate data. Uses propensity score matching and conditional logistic regression to produce a covariate balance plot, odds ratios, and 95% confidence intervals. |
| `09_sccomp.R` | Uses sccomp to model sample-level cell type composition and compare groups. Saves result tables and figures in `Result/`. |
| `10_mseu1scCODA_analysis.ipynb` | Uses Pertpy's scCODA implementation to aggregate cell type counts by sample and estimate differences in composition between groups. The notebook subsamples 1% of the input cells. |

The name `subgroupmseu` refers to subpopulation objects extracted from `mseu1`.

## Software and Data Requirements

- **R 4.4.2**. Key dependencies include Seurat v5 (for `JoinLayers()`), scDblFinder, CellChat, clusterProfiler, org.Mm.eg.db, sccomp, MatchIt, survival, cobalt, and ggplot2. See the `library()` and `package::function` calls in each script for additional dependencies.
- **Python**. The notebook records Python 3.10.13 as its original environment. It requires Jupyter, Pertpy, OmicVerse, Scanpy, scVelo, NumPy, pandas, Matplotlib, and seaborn.
- **Input data**. Script `01` reads 10x matrices from `gly_data/<sample_name>/filtered_feature_bc_matrix/`. Script `08` requires data exports from an approved UKB project.

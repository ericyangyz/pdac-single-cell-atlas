
# remotes::install_version("Seurat", version = "5.2.0")
# packageVersion("SingleR")
# install.packages("BiocManager")
# BiocManager::install(version = "3.18")
# BiocManager::install("SingleR")  
# remotes::install_github("jr-leary7/SCISSORS", force = TRUE)
# devtools::install_github("laurapeng/decoderr")

library(ggplot2)       # pretty plots
library(Seurat)
library(VAM)           # single cell GSEA
library(dplyr)         # tidy data 
library(SingleR)       # cell type assignment
library(janitor)       # clean data
library(magrittr)      # pipes
library(decoderr)      # de novo deconvolution
library(SCISSORS)      # our package
library(mixtools)      # Gaussian mixture model estimation
library(ggsignif)      # significance bars
library(patchwork)     # align plots
library(latex2exp)     # LaTeX
library(paletteer)     # color palettes
library(reticulate)    # Python interface
library(kableExtra)    # pretty tables
library(wesanderson)   # more color palettesa
library(SingleCellExperiment)
library(pals)
library(gridExtra)
library(remotes)
library(ROCR)
library(glue)

library(SeuratDisk)
#library(anndataR)
#remotes::install_github("mojaveazure/seurat-disk")
#if (!require("BiocManager", quietly = TRUE))
#  install.packages("BiocManager")
#BiocManager::install("anndataR")
gc()

author_name = "Hwang"
GSE_number = "202051"

# set dir for loading and saving data-------------------------------------------
fig_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/figure/")
matrix_data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data_raw/GSE{GSE_number}_RAW_{author_name}/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data/")

dataset_name <- glue("{author_name}_GSE{GSE_number}")


# create seurat object from h5ad file -----------------------------------------

## unzip h5ad.gz
setwd(glue("{matrix_data_dir}"))
system("gunzip -k GSE202051.h5ad.gz")

## use temp dir to convert h5ad to h5seurat
options(tmpdir = "/work/users/y/a/yangy23/tmp")

Convert(
  "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Hwang/data_raw/GSE202051_RAW_Hwang/GSE202051.h5ad",
  dest = "h5seurat",
  assay = "RNA",           # explicitly set assay name
  overwrite = TRUE,
  verbose = TRUE
)

seuratObject <- LoadH5Seurat(glue("{matrix_data_dir}/GSE202051.h5seurat"), 
                             assays = "RNA",
                             reductions = FALSE,
                             graphs = FALSE
                             )

# make column names same as ones in seuratObject processed from matrix data ----
seuratObject@meta.data$orig.ident <- seuratObject@meta.data$sampleid
seuratObject@meta.data$nCount_RNA <- seuratObject@meta.data$n_counts
seuratObject@meta.data$nFeature_RNA <- seuratObject@meta.data$n_genes
seuratObject@meta.data$percent_MT <- seuratObject@meta.data$percent_mito
merged_seurat_final <- seuratObject


merged_seurat_final$sample_name <- merged_seurat_final$sampleid


# save data---------------------------------------------------------------------
saveRDS(merged_seurat_final,paste0(data_dir,"01_seurat_object_AddMeta.rds"))

# optional ---------------------------------------------------------------------
# sc@meta.data$sample_type <- ifelse(
#   grepl("^T", sc@meta.data$pid), "PDAC_Treated",
#   ifelse(grepl("^U", sc@meta.data$pid), "PDAC_Untreated", "Other")
# )

## Count cells per sample type (T vs U)
table(sc@merged_seurat_final$sample_type)

# save data---------------------------------------------------------------------
saveRDS(merged_seurat_final,paste0(data_dir,"01_seurat_object_AddMeta.rds"))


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
library(tibble)

gc()

author_name = "UNC-sc"

# --- PROVENANCE / how this dataset differs from the others --------------------
# no raw matrix; started with available seurat object in data_raw folder

# set dir for loading and saving data-------------------------------------------
rds_path <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data_raw/{author_name}.rds")
fig_dir  <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/merged+bySample/{author_name}/figure/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/merged+bySample/{author_name}/data/")

dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

dataset_name <- glue("{author_name}")

# load count data---------------------------------------------------------------
# UNC-sc starts with processed seurat object
sc_all <- readRDS(rds_path)

stopifnot("sample.name" %in% colnames(sc_all@meta.data))
table(sc_all@meta.data$sample.name)

# create seruat object---------------------------------------------------------
counts <- GetAssayData(sc_all, assay = "RNA", layer = "counts")
meta   <- sc_all@meta.data
meta <- meta[, !colnames(meta) %in% c("nCount_RNA", "nFeature_RNA",
                                      "nCount_SCT", "nFeature_SCT", "seurat_clusters")]

# cells were already filtered upstream
seurat_obj <- CreateSeuratObject(
  counts    = counts,
  meta.data = meta,
  project   = dataset_name
)
seurat_obj@meta.data$sample_name <- seurat_obj@meta.data$sample.name # match the pipeline convention

stopifnot(ncol(seurat_obj) == ncol(sc_all))
table(seurat_obj@meta.data$sample_name)

# add percent_MT----------------------------------------------------------------
seurat_obj[["percent_MT"]] <- PercentageFeatureSet(seurat_obj, pattern = "^MT-|^mt-")

# save data---------------------------------------------------------------------
saveRDS(seurat_obj, paste0(data_dir, "01_seurat_object_AddMeta.rds"))

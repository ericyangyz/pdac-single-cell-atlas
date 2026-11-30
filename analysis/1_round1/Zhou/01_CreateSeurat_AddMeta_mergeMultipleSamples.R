# WERBA #

# remotes::install_version("Seurat", version = "5.2.0")
# packageVersion("SingleR")
# install.packages("BiocManager")
# BiocManager::install(version = "3.18")
# BiocManager::install("SingleR")  
# remotes::install_github("jr-leary7/SCISSORS", force = TRUE)


devtools::install_github("laurapeng/decoderr")

library(stringr)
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
#library(tibble)

gc()

author_name <- "Zhou"

fig_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/figure/")
matrix_data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data_raw/HTAN_RAW_{author_name}/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data/")
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

dataset_name <- "Zhou_HTAN"

# load and read count data------------------------------------------------------
dir_list <- list.dirs(path = matrix_data_dir, recursive = FALSE)
folders_names <- basename(dir_list)

# exclude samples not used in Zhou paper ---------------------------------------
folders_names <- folders_names[!grepl("^TWCE", folders_names)]     # not in paper
folders_names <- folders_names[!grepl("^HT077B1", folders_names)]  # not in paper
folders_names <- folders_names[!grepl("^HT185B1", folders_names)]  # not in paper



# manually keep zhou scrnaseq cohort (HT056-HT204); HT224+ are snrnaseq samples
scRNA_patients <- c("HT056P", "HT060P1", "HT061P1", "HT064P1", "HT071P1",
                    "HT085P1", "HT115P1", "HT121P1", "HT122P1", "HT123P1",
                    "HT124P1", "HT125P1", "HT138P1", "HT140P1", "HT166P1",
                    "HT168P1", "HT185P1", "HT190P1", "HT191P1", "HT200P1",
                    "HT204P1")
folders_names <- folders_names[sapply(folders_names, function(f) {
  any(sapply(scRNA_patients, function(p) startsWith(f, p)))
})]

cat("Folders to load:", length(folders_names), "\n")

# helper function to extract patient id
get_patient_id <- function(folder_name) {
  patient <- str_split(folder_name, "-")[[1]][1]
  if (!grepl("1$", patient)) patient <- paste0(patient, "1")
  return(patient)
}

raw_couts_list <- list()
for (dataset in folders_names) {
  base_path <- paste0(matrix_data_dir, "/", dataset, "/")
  barcodes_file <- paste0(base_path, "barcodes.tsv.gz")
  matrix_file   <- paste0(base_path, "matrix.mtx.gz")
  features_file <- paste0(base_path, "features.tsv.gz")
  
  cat("Reading:", dataset, "\n")
  raw_couts_list[[dataset]] <- ReadMtx(
    mtx = matrix_file,
    features = features_file,
    cells = barcodes_file
  )
}

saveRDS(raw_couts_list,paste0(data_dir,"00_raw_count.Rds"))

# create seruat object---------------------------------------------------------
data_seurat_object <- list()
for (name in names(raw_couts_list)) {
  raw_counts_tmp <- raw_couts_list[[name]]
  patient_id <- get_patient_id(name)
  
  seurat_tmp <- CreateSeuratObject(raw_counts_tmp,
                                   min.cells = 3,
                                   min.features = 200,
                                   project = paste0(dataset_name, "_", patient_id))
  seurat_tmp@meta.data$sample_name <- patient_id    # patient-level
  seurat_tmp@meta.data$spatial_sample <- name        # original name spatial sample info
  data_seurat_object[[name]] <- seurat_tmp
}

# merge the seurat objects-------------------------------------------------------
merged_seurat <- merge(
  x = data_seurat_object[[1]],
  y = data_seurat_object[-1],
  add.cell.ids = names(data_seurat_object),
  project = dataset_name
)

merged_seurat_final <- JoinLayers(merged_seurat)

cat("\nCells per patient:\n")
print(table(merged_seurat_final@meta.data$sample_name))
cat("\nCells per spatial sample:\n")
print(table(merged_seurat_final@meta.data$spatial_sample))


# add meta data (no series_matrix for HTAN, add manually)-----------------------
merged_seurat_final$sample_type <- "PDAC"
merged_seurat_final$sample_organism <- "Homo sapiens"

# add percent_MT----------------------------------------------------------------
merged_seurat_final[["percent_MT"]] <- PercentageFeatureSet(merged_seurat_final, pattern = "^MT-|^mt-")

# save data---------------------------------------------------------------------
saveRDS(merged_seurat_final, paste0(data_dir, "01_seurat_object_AddMeta.rds"))
cat("\nDone!", ncol(merged_seurat_final), "cells,", nrow(merged_seurat_final), "genes\n")
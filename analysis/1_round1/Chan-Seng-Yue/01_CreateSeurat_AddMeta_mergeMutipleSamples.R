
# remotes::install_version("Seurat", version = "5.2.0")
# packageVersion("SingleR")
# install.packages("BiocManager")
# BiocManager::install(version = "3.18")  # upgrade Bioconductor
# BiocManager::install("SingleR")  
# remotes::install_github("jr-leary7/SCISSORS")

library(ggplot2)       # pretty plots
library(Seurat)
library(VAM)           # single cell GSEA)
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
library(hdf5r)
gc()

author_name = "Chan-seng-yue"
EGA_number = "00001002543"

# set dir for loading and saving data-------------------------------------------
fig_dir <- glue("/work/users/q/i/qianlinc/YehLab/{author_name}/resectable/figure/")
matrix_data_dir <- glue("/work/users/q/i/qianlinc/YehLab/{author_name}/resectable/data_raw/")
data_dir <- glue("/work/users/q/i/qianlinc/YehLab/{author_name}/resectable/data/")

dataset_name <- glue("{author_name}_EGA{EGA_number}")

# load and read count data------------------------------------------------------
dir_list <- list.dirs(path =matrix_data_dir, recursive = FALSE)
folders_names <- basename(dir_list)
raw_couts_list <- list()

for (dataset in folders_names) {
  dpath <- file.path(matrix_data_dir, dataset)
  h5    <- list.files(dpath, pattern = "\\.h5$", full.names = TRUE, ignore.case = TRUE)[1]
  raw_couts_list[[dataset]] <- Read10X_h5(h5)
}

saveRDS(raw_couts_list,paste0(data_dir,"00_raw_count.Rds"))


# create seruat object---------------------------------------------------------
data_seurat_object <- list()
for (name in names(raw_couts_list)) {
  raw_counts_tmp <- raw_couts_list[[name]]
  seurat_tmp <- CreateSeuratObject(raw_counts_tmp,
                                   min.cells = 5,
                                   min.features = 200,
                                   project = paste0(dataset_name,"_",name))
  seurat_tmp@meta.data$sample_name <- name # add the sample name to the meta data
  data_seurat_object[[name]] <- seurat_tmp

}


# merge the serat objects-------------------------------------------------------
merged_seurat <- merge(
  x = data_seurat_object[[1]],              # First object
  y = data_seurat_object[-1],               # The rest of the objects in the list
  add.cell.ids = names(data_seurat_object), # Prefix cell barcodes with sample ID
  project = dataset_name
)

merged_seurat_final <- JoinLayers(merged_seurat)
table(merged_seurat_final@meta.data$sample_name)

# add meta data----------------------------------------------------------

# add percent_MT----------------------------------------------------------------
merged_seurat_final[["percent_MT"]] <- PercentageFeatureSet(merged_seurat_final, pattern = "^MT-|^mt-")

# save data---------------------------------------------------------------------
saveRDS(merged_seurat_final,paste0(data_dir,"01_seurat_object_AddMeta.rds"))
# saveRDS(SeuratObject,paste0(data_dir,"01_seurat_object_AddMeta.rds"))





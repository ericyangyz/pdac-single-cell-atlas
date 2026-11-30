
# remotes::install_version("Seurat", version = "5.2.0")
# packageVersion("SingleR")
# install.packages("BiocManager")
# BiocManager::install(version = "3.18")
# BiocManager::install("SingleR")  
# remotes::install_github("jr-leary7/SCISSORS", force = TRUE)


devtools::install_github("laurapeng/decoderr")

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

author_name = "Lin"
GSE_number = "154778"

# set dir for loading and saving data-------------------------------------------
fig_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/PDAC_subset/figure/")
matrix_data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/PDAC_subset/data_raw/GSE{GSE_number}_RAW_{author_name}/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/PDAC_subset/data/")

dataset_name <- glue("{author_name}_GSE{GSE_number}")

# load and read count data------------------------------------------------------
dir_list <- list.dirs(path =matrix_data_dir, recursive = FALSE)
folders_names <- basename(dir_list)
raw_couts_list <- list()

for (dataset in folders_names) {
  base_path <- paste0(matrix_data_dir, "/", dataset, "/")
  barcodes_file <- paste0(base_path, dataset, "-barcodes.tsv.gz")
  matrix_file   <- paste0(base_path, dataset, "-matrix.mtx.gz")
  features_file   <- paste0(base_path, dataset, "-features.tsv.gz")
  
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
  seurat_tmp <- CreateSeuratObject(raw_counts_tmp,
                                   min.cells = 3,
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
## prepare meta info

# locate metadata, trim to what we need, and read in table form
txt_path <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Lin/data_raw/GSE{GSE_number}_series_matrix.txt")
all_lines <- readLines(txt_path)
start_i <- grep("^!Sample_title", all_lines)[1]
end_i   <- grep("^!series_matrix_table_end", all_lines, ignore.case = TRUE)[1] - 1
meta_lines <- all_lines[start_i:end_i]

Meta_info <- read.table(
  text           = meta_lines,
  sep            = "\t",
  header         = FALSE,
  stringsAsFactors = FALSE,
  quote          = "",
  fill           = TRUE
)
names(Meta_info)
Meta_info <- Meta_info[c(2, 8, 9, 10), ]
rownames(Meta_info) <- NULL
Meta_info <- tibble::column_to_rownames(Meta_info, var = "V1")


Meta_info[] <- lapply(Meta_info, function(col) {
  gsub('^"|"$', '', col)
})

Meta_info <- Meta_info %>%
  t() %>%
  as.data.frame() %>%
  dplyr::rename(sample_name = `!Sample_geo_accession`) %>%
  dplyr::rename(sample_type = `!Sample_source_name_ch1`) %>%
  dplyr::rename(sample_organism = `!Sample_organism_ch1`) %>%
  dplyr::rename(sample_characteristic = `!Sample_characteristics_ch1`)

## add meta data to seurat object
meta_seurat <- merged_seurat_final@meta.data
meta_seurat$CellID <- rownames(merged_seurat_final@meta.data)

all(meta_seurat$sample_name %in% Meta_info$sample_name)  # check should be TRUE

meta_seurat_addmeta <- meta_seurat %>%
  left_join(.,Meta_info, by = "sample_name")
rownames(meta_seurat_addmeta) <- meta_seurat_addmeta$CellID

all(rownames(meta_seurat_addmeta) == rownames(merged_seurat_final@meta.data) )  # check should be TRUE

merged_seurat_final@meta.data <- meta_seurat_addmeta

# add percent_MT----------------------------------------------------------------
merged_seurat_final[["percent_MT"]] <- PercentageFeatureSet(merged_seurat_final, pattern = "^MT-|^mt-")

unique(merged_seurat_final@meta.data$sample_characteristic)
merged_seurat_final <- subset(
  merged_seurat_final,
  subset = sample_characteristic == "tissue type: Primary"
)
unique(merged_seurat_final@meta.data$sample_characteristic)

# save data---------------------------------------------------------------------
saveRDS(merged_seurat_final,paste0(data_dir,"01_seurat_object_AddMeta.rds"))
# saveRDS(SeuratObject,paste0(data_dir,"01_seurat_object_AddMeta.rds"))





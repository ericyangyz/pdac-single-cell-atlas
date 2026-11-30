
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

author_name = "Lee"
GSE_number = "156405"

# set dir for loading and saving data-------------------------------------------
fig_dir <- glue("/work/users/q/i/qianlinc/YehLab/{author_name}/Primary_subset/figure/")
matrix_data_dir <- glue("/work/users/q/i/qianlinc/YehLab/{author_name}/Primary_subset/data_raw/GSE156405_RAW_unzip/")
data_dir <- glue("/work/users/q/i/qianlinc/YehLab/{author_name}/Primary_subset/data/")

dataset_name <- glue("{author_name}_GSE{GSE_number}")

# load and read count data------------------------------------------------------
dir_list <- list.dirs(path =matrix_data_dir, recursive = FALSE)
folders_names <- basename(dir_list)
raw_couts_list <- list()

for (dataset in folders_names) {
  raw_couts_list[[dataset]] <- Read10X(data.dir = paste0(matrix_data_dir,dataset))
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
txt_path <- glue("/work/users/q/i/qianlinc/YehLab/Lee/Primary_subset/data_raw/GSE{GSE_number}_series_matrix.txt")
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
Meta_info <- Meta_info[c(1, 2, 8, 9), ]
Meta_info <- Meta_info[, c(1, 2, 3, 4, 5, 6)]
rownames(Meta_info) <- Meta_info$V1
Meta_info$V1 <- NULL


Meta_info[] <- lapply(Meta_info, function(col) {
  gsub('^"|"$', '', col)
})

Meta_info <- Meta_info %>%
  t() %>%
  as.data.frame() %>%
  dplyr::rename(sample_geo = `!Sample_geo_accession`) %>%
  dplyr::rename(sample_type = `!Sample_source_name_ch1`) %>%
  dplyr::rename(sample_organism = `!Sample_organism_ch1`)%>%
  dplyr::rename(sample_name = `!Sample_title`)

rownames(Meta_info) <- sub(".*- ", "", Meta_info$sample_name)
Meta_info$sample_name <- sub(".*- ", "", Meta_info$sample_name)

## add meta data to seurat object
meta_seurat <- merged_seurat_final@meta.data
meta_seurat$CellID <- rownames(merged_seurat_final@meta.data)

all(meta_seurat$sample_name %in% Meta_info$sample_name)  # check should be TRUE

meta_seurat_addmeta <- meta_seurat %>%
  left_join(.,Meta_info, by = "sample_name")
rownames(meta_seurat_addmeta) <- meta_seurat_addmeta$CellID

all(rownames(meta_seurat_addmeta)== rownames(merged_seurat_final@meta.data) )  # check should be TRUE

merged_seurat_final@meta.data <- meta_seurat_addmeta

# add percent_MT----------------------------------------------------------------
merged_seurat_final[["percent_MT"]] <- PercentageFeatureSet(merged_seurat_final, pattern = "^MT-|^mt-")

# save data---------------------------------------------------------------------
saveRDS(merged_seurat_final,paste0(data_dir,"01_seurat_object_AddMeta.rds"))
# saveRDS(SeuratObject,paste0(data_dir,"01_seurat_object_AddMeta.rds"))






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

author_name = "Steele"
GSE_number = "155698"

# set dir for loading and saving data-------------------------------------------
fig_dir <- glue("/work/users/q/i/qianlinc/YehLab/{author_name}/PDAC_subset/figure/")
matrix_data_dir <- glue("/work/users/q/i/qianlinc/YehLab/{author_name}/PDAC_subset/data_raw/matrix_unzip/")
data_dir <- glue("/work/users/q/i/qianlinc/YehLab/{author_name}/PDAC_subset/data/")

dataset_name <- glue("{author_name}_GSE{GSE_number}")

# load and read count data------------------------------------------------------
dir_list <- list.dirs(path =matrix_data_dir, recursive = FALSE)
folders_names <- basename(dir_list)
raw_couts_list <- list()

for (dataset in folders_names) {
  if(dataset == "PDAC_TISSUE_14"){  
    raw_couts_list[[dataset]] <- Read10X_h5(paste0(matrix_data_dir,"/",dataset,"/filtered_feature_bc_matrix.h5"))}
  else if(dataset == "PDAC_TISSUE_16"){
    raw_couts_list[[dataset]] <- Read10X(data.dir = paste0(matrix_data_dir,"/",dataset,"/filtered_gene_bc_matrices"))
  }
  else{
    raw_couts_list[[dataset]] <- Read10X(data.dir = paste0(matrix_data_dir,"/",dataset,"/filtered_feature_bc_matrix"))
  }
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
read_meta_txt <- function(file_path) {
  all_lines <- readLines(file_path)
  start_i <- grep("!Sample_title", all_lines)[1]
  end_i <- grep("!series_matrix_table_end", all_lines, ignore.case = TRUE)[1] - 1
  meta_lines <- all_lines[start_i:end_i]
  
  read.table(
    text = meta_lines,
    sep = "\t",
    header = FALSE,
    stringsAsFactors = FALSE,
    quote = "",
    fill = TRUE
  )
}

meta1 <- read_meta_txt("/work/users/q/i/qianlinc/YehLab/Steele/PDAC_subset/data_raw/GSE155698-GPL20301_series_matrix.txt")
meta2 <- read_meta_txt("/work/users/q/i/qianlinc/YehLab/Steele/PDAC_subset/data_raw/GSE155698-GPL24676_series_matrix.txt")

rows_needed <- c("!Sample_title", "!Sample_geo_accession", "!Sample_source_name_ch1", "!Sample_organism_ch1")
meta1_sel <- meta1[meta1$V1 %in% rows_needed, ]
meta2_sel <- meta2[meta2$V1 %in% rows_needed, ]

meta_all <- cbind(meta1_sel, meta2_sel[, -1])
rownames(meta_all) <- meta_all$V1
meta_all <- meta_all[, -1]

Meta_info <- as.data.frame(t(meta_all))
Meta_info <- as.data.frame(lapply(Meta_info, function(col) gsub('"', '', col)))  # remove quotes
colnames(Meta_info) <- gsub("^X\\.", "", colnames(Meta_info)) 

samples_of_interest <- c(
  "PDAC_TISSUE_13", "PDAC_TISSUE_16", "PDAC_TISSUE_1", "PDAC_TISSUE_2",
  "PDAC_TISSUE_3", "PDAC_TISSUE_4", "PDAC_TISSUE_5", "PDAC_TISSUE_6",
  "PDAC_TISSUE_7", "PDAC_TISSUE_8", "PDAC_TISSUE_9", "PDAC_TISSUE_10",
  "PDAC_TISSUE_11A", "PDAC_TISSUE_11B", "PDAC_TISSUE_12", "PDAC_TISSUE_14",
  "PDAC_TISSUE_15")

Meta_info <- Meta_info[Meta_info$Sample_title %in% samples_of_interest, ]

rownames(Meta_info) <- Meta_info$Sample_title

Meta_info <- Meta_info %>%
  dplyr::rename(
    sample_name = `Sample_title`,
    sample_geo = `Sample_geo_accession`,
    sample_type = `Sample_source_name_ch1`,
    sample_organism = `Sample_organism_ch1`
  )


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





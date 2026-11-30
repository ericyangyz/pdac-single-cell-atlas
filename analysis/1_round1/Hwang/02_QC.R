
# remotes::install_version("Seurat", version = "5.2.0")
# packageVersion("SingleR")
# install.packages("BiocManager")
# BiocManager::install(version = "3.18") 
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

gc()

author_name = "Hwang"
GSE_number = "202051"

# set dir for loading and saving data-------------------------------------------
fig_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/figure/")
matrix_data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data_raw/GSE{GSE_number}_RAW_{author_name}/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data/")

dataset_name <- glue("{author_name}_GSE{GSE_number}")

# QC --------------------------------------------------------------------------
sc <- readRDS(paste0(data_dir,"01_seurat_object_AddMeta.rds"))
# 
# ##  QC figures
# MAD_direction <- c("lower","median","upper")
# MAD_num <- list(
#   "lower" = c(5,4,3,2,1),
#   
#   "median" = c(0),
#   "upper" = c(1,2,3,4,5)
# )
# MD_result_final <- list()
# QC_plot_final <- list()
# 
# # whole data QC cutoff
# metadata <- sc@meta.data
# variables <- c("nFeature_RNA", "nCount_RNA", "percent_MT")
# 
# # plot
# for (name in variables) {
#   QC_plot_final[["density"]][[name]] <- metadata %>% 
#     ggplot(aes_string(x=name)) + 
#     geom_density()+
#     theme_classic()+
#     ggtitle(paste0(name) )
#   QC_plot_final[["violin"]][[name]] <- metadata %>% 
#     ggplot(aes_string(x="0",y=name)) + 
#     geom_violin(fill="lightpink") + 
#     geom_jitter(shape = 19, position = position_jitter(0.2), color = "black")+
#     theme_classic()+
#     ggtitle(paste0(name) )
# }
# QC_plot_final[["linear"]] <- ggplot(metadata,aes(x=nCount_RNA, y=nFeature_RNA, color=percent_MT)) +
#   geom_point() +
#   scale_colour_gradient(low = "gray90", high = "black") +
#   stat_smooth(method=lm) +
#   scale_x_log10() +
#   scale_y_log10()
# 
# name_pdf <- paste0(fig_dir,"01_QC_figures")
# pdf(name_pdf,width=15,height =15)
# grid.arrange(grobs = c(QC_plot_final$density,QC_plot_final$violin,list(QC_plot_final$linear)), ncol = 3)
# dev.off()


# # QC MAD
# MAD_results <- list()
# for (name_var in variables) {
#   data_tmp <- metadata[[name_var]]
#   MAD_tmp <- mad(metadata[[name_var]])
#   median_tmp <- median(data_tmp)
#   for (name_dirction in MAD_direction) {
#     MAD_num_tmp <- MAD_num[[name_dirction]]
#     
#     for (name_num in MAD_num_tmp) {
#       if(name_dirction == "lower"){
#         name_MAD_tmp <- paste0("median","-",as.character(name_num),"*MAD")
#         MAD_results[[name_var]][[name_MAD_tmp]] <- median_tmp - name_num*MAD_tmp
#       }else if(name_dirction == "upper"){
#         name_MAD_tmp <- paste0("median","+",as.character(name_num),"*MAD")
#         MAD_results[[name_var]][[name_MAD_tmp]] <- median_tmp + name_num*MAD_tmp
#       }else{
#         name_MAD_tmp <- "median"
#         MAD_results[[name_var]][[name_MAD_tmp]] <- median_tmp + name_num*MAD_tmp
#         
#       }
#     }
#   }
# }

# MAD_results_df <- do.call(rbind, lapply(names(MAD_results), function(x) {
#   data.frame(data_type = x, t(unlist(MAD_results[[x]])))
# }))
# colnames(MAD_results_df) <- c("data_type", "median-5*MAD", "median-4*MAD", "median-3*MAD", 
#                               "median-2*MAD", "median-1*MAD", "median", "median+1*MAD", 
#                               "median+2*MAD", "median+3*MAD", "median+4*MAD", "median+5*MAD")
# 
# saveRDS(MAD_results_df,paste0(data_dir,"02_MAD_results.Rds"))
# 

# # filter by QC cutoff
# nFeature_RNA_cutoff <- MAD_results_df[["median+3*MAD"]][MAD_results_df[["data_type"]] == "nFeature_RNA"] %>%
#   magrittr::divide_by(100) %>%
#   ceiling() %>%
#   multiply_by(100)
# 
# percent_MT_cutoff <- MAD_results_df[["median+3*MAD"]][MAD_results_df[["data_type"]] == "percent_MT"] %>%
#   ceiling()
# 
# nFeature_RNA_cutoff; percent_MT_cutoff
# sc_QC <- subset(sc, subset = nCount_RNA > 2000 & 
#                             nFeature_RNA >= 500 & 
#                             nFeature_RNA <= 6800 & 
#                             nCount_RNA < 26000 & 
#                             percent_MT < 10) 
sc_QC <- sc
dim(sc_QC@meta.data)
dim(sc@meta.data)
dim(sc_QC@meta.data)/dim(sc@meta.data)
saveRDS(sc_QC,paste0(data_dir,"03_seurat_object_QC.rds"))

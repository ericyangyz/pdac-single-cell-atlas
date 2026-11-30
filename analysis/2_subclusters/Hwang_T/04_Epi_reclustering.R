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
library(glue)

gc()

author_name = "Hwang"
epi_label   <- "Epithelial_cells"   # first-round label of the epithelial clusters in 07

# set dir for loading and saving data-------------------------------------------
# copy of data_scRNAseq/Peng/R/04_Epi_reclustering.R; only the config lines (author_name, epi_label, paths, lines after the 07 is read) differ
fig_dir  <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/treated/figure/04_recluster/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/treated/data/")

dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

sc_annotation <- readRDS(paste0(data_dir,"07_seruat_objec_firstRound_annotated.Rds"))
sc_annotation$sample_name <- sc_annotation$sampleid   # Hwang's sample column
sc_annotation <- subset(sc_annotation, subset = new_treatment != "Untreated")


which.clust <- sc_annotation@meta.data %>%
  filter(label == epi_label) %>%
  pull(seurat_clusters) %>%
  unique() %>% as.character()

# not every sample has this compartment; fail loudly rather than inside ReclusterCells
if (!length(which.clust)) stop("no cluster labelled '", epi_label, "' in ", author_name,
                               " -- nothing to recluster")
message("Reclustering ", epi_label, " clusters: ", paste(which.clust, collapse = ", "))

# reclustering Epithelia cells
sc_recluster_Epi  <- tryCatch(ReclusterCells(sc_annotation,
                               which.clust = which.clust, 
                               merge.clusters = TRUE,  
                               n.HVG = 3000, 
                               n.PC = 20, 
                               resolution.vals = c(.05, .1, .2, .3, .4),
                               k.vals = c(10, 20, 30, 40,50), 
                               nn.metric = "cosine",
                               use.parallel = FALSE,
                               use.sct = TRUE,
                               redo.embedding = TRUE),
                               error = function(e) if (grepl("No cells found", conditionMessage(e))) NULL else stop(e))

# no-split fallback in ReclusterCells returns cluster 1, not which.clust -- re-subset
cells_target <- rownames(sc_annotation@meta.data)[sc_annotation@meta.data$seurat_clusters %in% which.clust]
if (is.null(sc_recluster_Epi) || !setequal(colnames(sc_recluster_Epi), cells_target)) {
  message("no subclusters found, keeping clusters ", paste(which.clust, collapse = ", "))
  sc_recluster_Epi <- subset(sc_annotation, cells = cells_target)
}

sc_recluster_Epi <- ReduceDimensions (obj = sc_recluster_Epi,
                                 n.PC = 20,
                                 which.algos = c("umap"),
                                 random.seed = 312)

# fewer clusters, same as the lab's UNC-sc Epi labels: k = sqrt(n cells), resolution 0.3
k.val <- round(sqrt(ncol(sc_recluster_Epi)))
sc_recluster_Epi <- FindNeighbors(sc_recluster_Epi,
                                  reduction = "pca",
                                  dims = 1:20,
                                  k.param = k.val,
                                  annoy.metric = "cosine",
                                  nn.method = "annoy",
                                  verbose = FALSE)
sc_recluster_Epi <- FindClusters(sc_recluster_Epi,
                                 resolution = 0.3,
                                 random.seed = 312,
                                 algorithm = 1,
                                 verbose = FALSE)
table(sc_recluster_Epi$seurat_clusters)
DimPlot(sc_recluster_Epi, reduction = "umap", group.by = "seurat_clusters", label=TRUE, pt.size = 0.1) + scale_color_manual(values = cols25())

#saveRDS(sc_recluster_Epi,paste0(data_dir,"09_seruat_object_Epi_reclustering.Rds"))


# decoder-----------------------------------------------------------------------
#data_tmp <- readRDS(paste0(data_dir,"09_seruat_object_Epi_reclustering.Rds"))
data_tmp <- sc_recluster_Epi
decoderWeights <- Decon_single_sample(refSet = "TCGA_RNAseq_PAAD",
                                      data = data_tmp@assays$SCT$data,
                                      geneIDType = "geneSymbol")

decoderWeights <- Norm_PDAC_weights(decoderWeights)
for(comp in names(decoderWeights)) {
  data_tmp <- AddMetaData(data_tmp, decoderWeights[,comp], comp)
}

sc_recluster_Epi_decoder <- data_tmp
saveRDS(sc_recluster_Epi_decoder,paste0(data_dir,"10_seruat_object_Epi_reclustering_decoder.Rds"))

# VAM   -----------------------------------------------------------------------
seurat.object <- sc_recluster_Epi_decoder
#seurat.object <- readRDS(paste0(data_dir,"10_seruat_object_Epi_reclustering_decoder.Rds"))
## gene sets

gene_tumor <- readRDS("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/tool/gene_lists/Genes_tumor_subtypes.rds")
gene_sets_Elyada <- readRDS("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/tool/gene_lists/Genes_Elyada.rds")

gene_sets_SCISSORS_top5 <- readRDS("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/tool/gene_lists/VAM_Scissors_Allmarkers_top5_combined.Rds")

gene_sets_SCISSORS_top25 <- readRDS("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/tool/gene_lists/VAM_Scissors_Allmarkers_Top25_combined.Rds")

Gene_list_1 <- readRDS("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/tool/gene_lists/VAM_Gene_list(DeCAF_Elyada_CAF_fromsubtypeSchema_231026).Rds")

Tumor_Gene_list <- list()

Tumor_Gene_list$Moffitt <- list(
  "Moffitt-BasaLike" = gene_tumor[["Moffitt-BasalLike"]],
  "Moffitt-Classical" = gene_tumor[["Moffitt-Classical"]]
)

Tumor_Gene_list$SCISSORS_top5 <- list(
  "SCISSORS-PDACTop5-Basal-like" = gene_sets_SCISSORS_top5[["SCISSORS-PDACTop5-Basal-like"]],
  "SCISSORS-PDACTop5-Classical 1" = gene_sets_SCISSORS_top5[["SCISSORS-PDACTop5-Classical 1"]],
  "SCISSORS-PDACTop5-Classical 2" = gene_sets_SCISSORS_top5[["SCISSORS-PDACTop5-Classical 2"]]
)

Tumor_Gene_list$SCISSORS_top25 <- list(
  "SCISSORS-PDACTop25-Basal-like" = gene_sets_SCISSORS_top25[["SCISSORS-PDACTop25-Basal-like"]],
  "SCISSORS-PDACTop25-Classical 1" = gene_sets_SCISSORS_top25[["SCISSORS-PDACTop25-Classical 1"]],
  "SCISSORS-PDACTop25-Classical 2" = gene_sets_SCISSORS_top25[["SCISSORS-PDACTop25-Classical 2"]]
)

Tumor_Gene_list$Elyada <- gene_sets_Elyada

Tumor_Gene_list$PurIST <- list(
  "PurIST-BasalLike" = Gene_list_1[["PurIST-Basal-Like"]],
  "PurIST-Classical" = Gene_list_1[["PurIST-Classical"]]
)

gene_sets <- list()

for (level1 in names(Tumor_Gene_list)) {
  for (name2 in names(Tumor_Gene_list[[level1]])) {
    gene_sets[[name2]] <- Tumor_Gene_list[[level1]][[name2]]
  }
}

# Initialize a list to store VAM results for different assays
sc_VAM_list <- list()

# Load VAM function definitions
source('/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/tool/R_functions/VAM_Functions.R') 

# Loop over both SCT and RNA assays
for (assay_name in c("SCT", "RNA")) {
  
  message(paste0("Running VAM for assay: ", assay_name))
  
  # Set default and active assay
  DefaultAssay(seurat.object) <- assay_name
  seurat.object@active.assay <- assay_name
  
  # Get expression matrix using GetAssayData (Seurat v5 compatible)
  data_mat <- GetAssayData(seurat.object, assay = assay_name, slot = "data")
  gene_ids <- rownames(data_mat)
  
  # Create the full gene set collection
  gene.set.collection <- createGeneSetCollection_mouse_human(
    gene.ids = gene_ids, 
    gene.set.collection = gene_sets
  )
  
  # Select non-zero expression genes
  non_zero_genes <- rownames(data_mat[rowMeans(data_mat) > 0, ])
  
  # Create gene set collection using filtered genes
  gene.set.collection_filter <- createGeneSetCollection_mouse_human(
    gene.ids = non_zero_genes,
    gene.set.collection = gene_sets
  )
  
  # Remove gene sets with fewer than 3 genes
  gene_set_sizes <- sapply(gene.set.collection_filter, length)
  gene.set.collection_filter <- gene.set.collection_filter[gene_set_sizes > 2]
  
  # Print dimensions for debug
  print(dim(GetAssayData(seurat.object, assay = assay_name, slot = "counts")))
  print(dim(GetAssayData(seurat.object, assay = assay_name, slot = "data")))
  
  # Run the VAM algorithm
  sc_VAM <- vamForSeurat(
    seurat.object,
    gene.set.collection = gene.set.collection_filter,
    center = FALSE,
    gamma = FALSE,
    sample.cov = FALSE,
    return.dist = TRUE
  )
  
  # Set VAMcdf as the default assay
  DefaultAssay(sc_VAM) <- "VAMcdf"
  
  # Store results
  sc_VAM_list[[assay_name]] <- sc_VAM
  rm(sc_VAM)
}

# Save result
saveRDS(sc_VAM_list, paste0(data_dir, "10_seruat_object_Epi_reclustering_VAM.Rds"))


# seurat geneset enrichment function--------------------------------------------
#sc_recluster_Epi_decoder <- readRDS(paste0(data_dir,"10_seruat_object_Epi_reclustering_decoder.Rds"))
sc_AddModuleScore <-sc_recluster_Epi_decoder 
# Loop over both SCT and RNA assays
gene_sets_final <- list()
for (assay_name in c("SCT", "RNA")) {
  
  message(paste0("Running for assay: ", assay_name))
  
  # Set default and active assay
  DefaultAssay(sc_AddModuleScore) <- assay_name
  sc_AddModuleScore@active.assay <- assay_name
  
  data_mat <- GetAssayData(sc_AddModuleScore, assay = assay_name, slot = "data")
  
  for (Geneset_name in names(gene_sets)) {
    gene_set_tmp <- gene_sets[[Geneset_name]]
    gene_set_tmp <- gene_set_tmp[which(gene_set_tmp %in% rownames(data_mat))]
    gene_sets_final[[assay_name]][[Geneset_name]] <- gene_set_tmp
    
    if (length(gene_set_tmp) > 0) {
      for (nb in c(20, 15, 10, 5)) {
        ok <- tryCatch({
          sc_AddModuleScore <- AddModuleScore(object = sc_AddModuleScore, 
                                                          features = list(gene_set_tmp),
                                                          name = paste0(Geneset_name,"_",assay_name,"_AddModuleScore_"),
                                                          assay = assay_name,
                                                          ctrl = 80,
                                                          nbin = nb,
                                                          seed = 312)
          TRUE
        }, error = function(e) FALSE)
        # reclustered compartments are small and cannot always make 20 bins. try 20
        # first (emily's value) so working samples are unchanged, only failing ones drop.
        if (ok) { if (nb != 20) message("  AddModuleScore nbin fell back to ", nb, " for ", Geneset_name, " (", assay_name, ")"); break }
      }
    }
  }
}

saveRDS(sc_AddModuleScore, paste0(data_dir, "11_seruat_object_Epi_reclustering_AddModuleScore.Rds"))

# plot--------------------------------------------------------------------------
title_size <- 20

# Dimplot-----------
data_tmp <- sc_recluster_Epi_decoder

Dimplot_firstRound <- list()
group.by_list <- c("seurat_clusters","sample_name")
#group.by_list <- c("seurat_clusters","sample_name","sample_type") # if meta data has these columns should use this
#group.by_list <- c("seurat_clusters")
for (name in group.by_list) {
  Dimplot_firstRound[[name]] <- DimPlot(data_tmp,
                                        raster=FALSE,
                                        reduction = "umap",
                                        label = TRUE,
                                        group.by = name,
                                        pt.size = 0.1)+
    scale_color_manual(values = c(cols25(), "black"))+   # 26 samples, cols25 has 25
    theme_classic(base_size = 20) 
}


# VAM plot ------
# sc_VAM_list <- readRDS(paste0(data_dir, "10_seruat_object_Fib_reclustering_VAM.Rds"))
gene_sets_data_index <- data_frame(
  data_name = names(Tumor_Gene_list)
)

VAM_plots <- list()
for (name_VAM in names(sc_VAM_list)) {
  
  sc_VAM <- sc_VAM_list[[name_VAM]]
  DefaultAssay(sc_VAM) <- "VAMcdf"
  
  VAM_gene_sets <- list() 
  for (name_geneset in gene_sets_data_index$data_name) { 
    VAM_gene_sets[[name_geneset]] <- intersect(names(Tumor_Gene_list[[name_geneset]]),rownames(sc_VAM@assays$VAMcdf$data)) 
  } 
  
  for (name in names(VAM_gene_sets)) { 
    for (featuresTmp in VAM_gene_sets[[name]]) { 
      VAM_plots[[name_VAM]][["FeaturePlot"]][[name]][[featuresTmp]] <- FeaturePlot(sc_VAM,  
                                                                                   reduction = "umap",  
                                                                                   features = featuresTmp, 
                                                                                   cols  =c("lightgrey", "red"), 
                                                                                   pt.size = 0.1,
                                                                                   raster=FALSE)+ 
        theme_classic(base_size=15)+
        theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"))+
        ggtitle(featuresTmp)
      
      VAM_plots[[name_VAM]][["ViolinPlot"]][[name]][[featuresTmp]] <- VlnPlot(sc_VAM,
                                                                              features = featuresTmp,
                                                                              group.by = "seurat_clusters",  # or any column in meta.data
                                                                              pt.size = 0,                   # optionally remove jitter dots
                                                                              slot = "data") + 
        scale_fill_paletteer_d("ggthemes::Classic_20")+ 
        theme_classic(base_size=15)+
        theme(legend.position = "none",
              plot.title = element_text(hjust = 0.5,face = "bold")) + 
        xlab("cell_label") +
        ylab(paste0("VAM Score"))+
        ggtitle(featuresTmp)
    } 
  } 
}

# seurat gene enrichment plot--------
data_tmp <- sc_AddModuleScore
Plot_SeruatEnrich <- list()
for (assay_name in c("SCT", "RNA")) {
  for (name_data in names(Tumor_Gene_list)) {
    for (Geneset_name in names(Tumor_Gene_list[[name_data]])) {
      featuresTmp  <-paste0(Geneset_name,"_",assay_name,"_AddModuleScore_1")
      if(featuresTmp %in% colnames(data_tmp@meta.data)){
        Plot_SeruatEnrich[[assay_name]][["FeaturePlot"]][[name_data]][[featuresTmp]] <- FeaturePlot(data_tmp,  
                                                                                                    reduction = "umap",  
                                                                                                    features = featuresTmp, 
                                                                                                    cols  =c("lightgrey", "red"), 
                                                                                                    pt.size = 0.1,
                                                                                                    raster=FALSE)+ 
          theme_classic(base_size=15)+
          theme(plot.title = element_text(hjust = 0.5, size = 18, face = "bold"))+
          ggtitle(Geneset_name)
        
        
        Plot_SeruatEnrich[[assay_name]][["ViolinPlot"]][[name_data]][[featuresTmp]] <- VlnPlot(data_tmp,
                                                                                               features = featuresTmp,
                                                                                               group.by = "seurat_clusters",  # or any column in meta.data
                                                                                               pt.size = 0,                   # optionally remove jitter dots
                                                                                               slot = "data") +
          scale_fill_paletteer_d("ggthemes::Classic_20")+
          theme_classic(base_size=15)+
          theme(legend.position = "none",
                plot.title = element_text(hjust = 0.5,face = "bold")) +
          xlab("cell_label") +
          ylab(paste0(sub("_AddModuleScore_1$", "", featuresTmp)))+
          ggtitle(Geneset_name)
        
      }
    }
  }
}

## decoder plot-----------
data_tmp <- sc_recluster_Epi_decoder
plots_decoder <- list()
decoder_names <- names(decoderWeights)
for(comp in decoder_names) {
  plots_decoder[[comp]] <- FeaturePlot(data_tmp, reduction = "umap", features = comp, pt.size = 0.3) +
    theme(plot.title = element_text(size = title_size))+
    ggtitle(paste(comp)) 
}



# out pdf-----------------------------------------------------------------------
## dimplot
pdf_name <- paste0(fig_dir,"10_Dimplot_Epi.pdf")
figure_number <- length(Dimplot_firstRound)
pdf(pdf_name,width = 6*figure_number,height = 6)
grid.arrange(grobs = Dimplot_firstRound, ncol = length(Dimplot_firstRound))
dev.off()

## decoderplot
pdf_name <- paste0(fig_dir,"11_umap_DECODER_Epi.pdf")
pdf(pdf_name,width = 25,height = 20)
grid.arrange(grobs = plots_decoder[1:19], ncol = 5)
dev.off()

## VAM plot
for (name in names(VAM_plots)) {
  out_dir <- paste0(fig_dir, paste0("10_VAM_Epi_",name,"/"))
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  VAM_plots_ViolinPlot <- VAM_plots[[name]][["ViolinPlot"]]
  VAM_plots_FeaturePlot <- VAM_plots[[name]][["FeaturePlot"]]
  
  for (name_2 in names(VAM_plots_FeaturePlot)) {
    pdf_name <- paste0(out_dir, name_2,"_", name,".pdf")
    pdf(pdf_name, width = 25, height = 8) 
    
    featuresTmp_list <- names(VAM_plots_FeaturePlot[[name_2]])
    
    feature_groups <- split(featuresTmp_list, ceiling(seq_along(featuresTmp_list) / 4))
    
    for (group in feature_groups) {
      
      n_plot <- length(group)
      
      
      n_blank <- 4 - n_plot
      empty_plot <- ggplot() + theme_void()
      
      
      plots_row1 <- lapply(group, function(fea) VAM_plots_FeaturePlot[[name_2]][[fea]])
      plots_row1 <- c(plots_row1, rep(list(empty_plot), n_blank))
      
      
      plots_row2 <- lapply(group, function(fea) VAM_plots_ViolinPlot[[name_2]][[fea]])
      plots_row2 <- c(plots_row2, rep(list(empty_plot), n_blank))
      
      grid.arrange(grobs = c(plots_row1, plots_row2), ncol = 4)
    }
    
    
    dev.off()
    
  }
}

## SeuratAddModuleScore plot
for (name in names(Plot_SeruatEnrich)) {
  out_dir <- paste0(fig_dir, paste0("11_SeuratAddModuleScore_Epi_",name,"/"))
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  
  plots_ViolinPlot <- Plot_SeruatEnrich[[name]][["ViolinPlot"]]
  plots_FeaturePlot <- Plot_SeruatEnrich[[name]][["FeaturePlot"]]
  
  for (name_2 in names(plots_FeaturePlot)) {
    pdf_name <- paste0(out_dir, name_2,"_", name,".pdf")
    pdf(pdf_name, width = 25, height = 8) 
    
    featuresTmp_list <- names(plots_FeaturePlot[[name_2]])
    
    feature_groups <- split(featuresTmp_list, ceiling(seq_along(featuresTmp_list) / 4))
    
    for (group in feature_groups) {
      
      n_plot <- length(group)
      
      
      n_blank <- 4 - n_plot
      empty_plot <- ggplot() + theme_void()
      
      
      plots_row1 <- lapply(group, function(fea) plots_FeaturePlot[[name_2]][[fea]])
      plots_row1 <- c(plots_row1, rep(list(empty_plot), n_blank))
      
      
      plots_row2 <- lapply(group, function(fea) plots_ViolinPlot[[name_2]][[fea]])
      plots_row2 <- c(plots_row2, rep(list(empty_plot), n_blank))
      
      grid.arrange(grobs = c(plots_row1, plots_row2), ncol = 4)
    }
    
    
    dev.off()
    
  }
}


# # annotate Epi reclustering(just an example, need mannualy)-------------------
# sc_Epi_annotation <- sc_recluster_Epi_decoder
# sc_Epi_annotation@meta.data  <- sc_Epi_annotation@meta.data %>%
#   mutate(label = case_when(seurat_clusters %in%c(0) ~ "proCAF",
#                            seurat_clusters %in%c(1) ~ "restCAF",
#                            TRUE  ~ seurat_clusters))
# 
# 
# pdf(paste0(fig_dir,"12_umap_Epi_annotation.pdf"), width = 7,height = 5)
# DimPlot(sc_Fib_annotation, reduction = "umap", group.by = "seurat_clusters", label=TRUE, pt.size = 0.75) +
#   scale_color_manual(values = cols25())
# DimPlot(sc_Fib_annotation, reduction = "umap", group.by = "label", label=TRUE, pt.size = 0.75) +
#   scale_color_manual(values = cols25())
# dev.off()
# 
# saveRDS(sc_Fib_annotation,paste0(data_dir,"12_seruat_object_Fib_reclustering_annotation"))
# 
# # find markers for the subclustering--------------------------------------------
# sc_Epi <- readRDS(paste0(data_dir,"12_seruat_object_Fib_reclustering_annotation"))
# sc <- readRDS(paste0(data_dir,"07_seruat_objec_firstRound_annotated.Rds"))
# log2fc.cutoff <- 0
# # note according to the requirement of Laura to set the extra.cell.filter , usually as NULL
# marker_Fib <- FindFilteredMarkers(obj.1 = sc_Epi,
#                             obj.2 = sc, 
#                             ident.1 = "label", 
#                             ident.2 = "label", 
#                             de.method = "wilcox",
#                             fdr.cutoff = 0.05,
#                             log2fc.cutoff = log2fc.cutoff,
#                             perc.cutoff = 0.9,
#                             extra.cell.filter = NULL)
# 
# marker_Fib <-  marker_Fib %>% 
#   filter(avg_log2FC>0) %>%
#   arrange(cluster, desc(avg_log2FC))
# 
# saveRDS(marker_Fib,paste0(data_dir,"13_MarkerGenes_Fib.Rds"))
# write.csv(marker_Fib,paste0(data_dir,"13_MarkerGenes_Fib.csv"))


# below no need row now
# 
# marker_Fib_filtered <- marker_Fib %>% 
#   filter(avg_log2FC>0) %>%
#   arrange(cluster, desc(avg_log2FC))
# table(marker_Fib_filtered$cluster)
# 
# 
# marker_Fib_check <- marker_Fib_filtered
# for (gene_set_name in names(gene_sets)) {
#   genes_in_set <- gene_sets[[gene_set_name]]
#   marker_Fib_check[[gene_set_name]] <- ifelse(marker_Fib_check$gene %in% genes_in_set, "yes", "")
# }
# 
# library(openxlsx)
# wb <- createWorkbook()
# 
# marker_Fib_check %>%
#   group_split(cluster) %>%
#   purrr::walk(~ {
#     sheet_name <- unique(.x$cluster)
#     addWorksheet(wb, sheetName = as.character(sheet_name))
#     writeData(wb, sheet = as.character(sheet_name), x = .x)
#   })
# 
# 
# saveWorkbook(wb, file = paste0(data_dir, "12_MarkerGenes_Fib.xlsx"), overwrite = TRUE)






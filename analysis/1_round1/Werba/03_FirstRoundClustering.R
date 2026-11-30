# remotes::install_version("Seurat", version = "5.2.0")
# packageVersion("SingleR")
# install.packages("BiocManager")
# BiocManager::install(version = "3.18") 
# BiocManager::install("SingleR")  
# remotes::install_github("jr-leary7/SCISSORS")
# BiocManager::install("scran")
# 

library(dbplyr) 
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

author_name = "Werba"
GSE_number = "205013"

# set dir for loading and saving data-------------------------------------------
fig_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/figure/")
matrix_data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data_raw/GSE{GSE_number}_RAW_{author_name}/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data/")

# first clustering with SCISSORS PrepareData------------------------------------
sc_QC <- readRDS(paste0(data_dir,"03_seurat_object_QC.rds"))

sc_QC <- NormalizeData(sc_QC)
sc_QC <- FindVariableFeatures(sc_QC)
sc_QC <- ScaleData(sc_QC)

# options(future.globals.maxSize = 10 * 1024^3)
sc_Pre <- PrepareData(seurat.object = sc_QC, 
                      use.sct = TRUE,
                      n.HVG = 3000,
                      regress.mt = TRUE,
                      regress.cc = FALSE,
                      n.PC = 20,
                      which.dim.reduc = c("tsne", "umap"),
                      initial.resolution = .5,
                      use.parallel = FALSE)
DimPlot(sc_Pre,raster=FALSE,reduction = "umap",label = TRUE,group.by = "seurat_clusters") 
dim(sc_Pre@meta.data)

# singleR----------------------------------------------------------------------
sc_singleR <- sc_Pre
## sc reference data
sc_ref <- readRDS("/work/users/x/l/xlpeng/scRNAseq_reference/singleR_ref_scPDAC.Rds")
sc_preds <- SingleR(#test = data.frame(sc@assays$SCT@data), 
  test = GetAssayData(sc_singleR , assay = "RNA", layer = "data"), 
  ref = sc_ref, 
  labels = sc_ref$label, 
  method = "cluster", 
  clusters = sc_singleR $seurat_clusters, 
  de.method = "wilcox")

sc_singleR [["SingleR.labels.sc"]] <- sc_preds$labels[match(sc_singleR [[]][["seurat_clusters"]], rownames(sc_preds))]

rm(sc_preds)
gc()

## Bulk Tissue RNA-seq Reference Data
bulk_ref <- celldex::HumanPrimaryCellAtlasData()
sc_preds <- SingleR(test = GetAssayData(sc_singleR , assay = "RNA", slot = "data"), 
                    ref = bulk_ref, 
                    labels = bulk_ref$label.main, 
                    method = "cluster", 
                    clusters = sc_singleR $seurat_clusters, 
                    de.method = "wilcox")

sc_singleR [["SingleR.labels.bulk"]] <- sc_preds$labels[match(sc_singleR [[]][["seurat_clusters"]], rownames(sc_preds))]

DimPlot(sc_singleR,raster=FALSE,reduction = "umap",label = TRUE,group.by = "SingleR.labels.sc") 
DimPlot(sc_singleR,raster=FALSE,reduction = "umap",label = TRUE,group.by = "SingleR.labels.bulk") 

saveRDS(sc_singleR ,paste0(data_dir,"04_seruat_object_singleR.Rds"))

# decoder-----------------------------------------------------------------------
data_tmp <- sc_singleR
decoderWeights <- Decon_single_sample(refSet = "TCGA_RNAseq_PAAD",
                                      data = data_tmp@assays$SCT$data,
                                      geneIDType = "geneSymbol")

decoderWeights <- Norm_PDAC_weights(decoderWeights)
for(comp in names(decoderWeights)) {
  data_tmp <- AddMetaData(data_tmp, decoderWeights[,comp], comp)
}


sc_singleR_decoder <- data_tmp
saveRDS(sc_singleR_decoder,paste0(data_dir,"05_seruat_object_singleR_Decoders.Rds"))


# VAM--------------------------------------------------------------------------- 
# seurat.object <- readRDS(paste0(data_dir,"04_",Project_name,"_seruat_object_singleR.Rds")) 
#sc_singleR_decoder <- readRDS(paste0(data_dir,"05_seruat_object_singleR_Decoders.Rds")) 
## prepare gene-sets
gene_sets_Elyada <- readRDS("/work/users/c/h/changfei/Other_Markers/Our_markerGenes/Genes_Elyada.rds") 
gene_sets_SCISSORS_top5 <- readRDS("/work/users/c/h/changfei/00_SCISSORS/data/VAM_Markers_version5th/Top5/combined/VAM_Scissors_Allmarkers_top5_combined.Rds") 
gene_sets_SCISSORS_top25 <- readRDS("/work/users/c/h/changfei/00_SCISSORS/data/VAM_Markers_version5th/Top25/combined/VAM_Scissors_Allmarkers_Top25_combined.Rds") 
gene_sets_LM22 <- readRDS("/work/users/x/l/xlpeng/scRNAseq_reference/Genes_LM22.rds") 
gene_sets_PNET <- readRDS("/work/users/x/l/xlpeng/scRNAseq_reference/Genes_PNET_DECODER.rds") 
gene_sets_Zhou <- readRDS("/work/users/c/h/changfei/Other_Markers/VAM_gene_list/PDAC_marker_Zhou.Rds")
gene_sets_Werba <- list(
  "Werba_T_NK"              = c("CCL5", "GNLY", "NKG7", "CCL4", "IL7R"),
  "Werba_Epithelial"        = c("TFF1", "LCN2", "KRT19", "SPINK1", "TFF2"),
  "Werba_Endothelial"       = c("SPARCL1", "ACKR1", "CCL14", "VWF", "COL4A1"),
  "Werba_Myeloid"           = c("SPP1", "APOE", "S100A9", "IFI30", "HLA-DRA"),
  "Werba_Prolif_epithelial" = c("UBE2C", "AKR1C2", "UBE2S", "CCNB1", "S100A2"),
  "Werba_Prolif_lymphoid"   = c("HIST1H4C", "HMGB2", "STMN1", "MKI67", "CENPF"),
  "Werba_B_Plasma"          = c("IGKC", "IGLC2", "IGHG1", "IGLC3", "IGLC1"),
  "Werba_Prolif_myeloid"    = c("MMP9", "CTSK", "ACP5", "CST3", "RGS10"),
  "Werba_CAFs"              = c("COL3A1", "COL1A2", "COL1A1", "SFRP2", "DCN"),
  "Werba_Mast"              = c("TPSAB1", "TPSB2", "CPA3", "MS4A2", "KIT")
)

Gene_list <- list(
  gene_sets_Elyada = gene_sets_Elyada,
  gene_sets_SCISSORS_top5 = gene_sets_SCISSORS_top5,
  gene_sets_SCISSORS_top25 = gene_sets_SCISSORS_top25,
  gene_sets_LM22 = gene_sets_LM22,
  gene_sets_PNET = gene_sets_PNET,
  gene_sets_Zhou = gene_sets_Zhou,
  gene_sets_Werba = gene_sets_Werba
)

gene_sets <- list()
for (level1 in names(Gene_list)) {
  for (name2 in names(Gene_list[[level1]])) {
    gene_sets[[name2]] <- Gene_list[[level1]][[name2]]
  }
}

# Initialize a list to store VAM results for different assays
sc_VAM_list <- list()

# Load VAM function definitions
source('/work/users/c/h/changfei/R_functions/VAM_Functions.R') 

# Loop over both SCT and RNA assays
for (assay_name in c("SCT", "RNA")) {
  
  message(paste0("Running VAM for assay: ", assay_name))
  
  # Set default and active assay
  DefaultAssay(sc_singleR_decoder) <- assay_name
  sc_singleR_decoder@active.assay <- assay_name
  
  # Get expression matrix using GetAssayData (Seurat v5 compatible)
  data_mat <- GetAssayData(sc_singleR_decoder, assay = assay_name, slot = "data")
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
  print(dim(GetAssayData(sc_singleR_decoder, assay = assay_name, slot = "counts")))
  print(dim(GetAssayData(sc_singleR_decoder, assay = assay_name, slot = "data")))
  
  # Run the VAM algorithm
  sc_VAM <- vamForSeurat(
    sc_singleR_decoder,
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
saveRDS(sc_VAM_list, paste0(data_dir, "06_seruat_object_singleR_Decoders_VAM.Rds"))


# seurat geneset enrichment function--------------------------------------------
sc_singleR_decoder <- readRDS(paste0(data_dir,"05_seruat_object_singleR_Decoders.Rds"))

## prepare gene-sets
gene_sets_Elyada <- readRDS("/work/users/c/h/changfei/Other_Markers/Our_markerGenes/Genes_Elyada.rds") 
gene_sets_SCISSORS_top5 <- readRDS("/work/users/c/h/changfei/00_SCISSORS/data/VAM_Markers_version5th/Top5/combined/VAM_Scissors_Allmarkers_top5_combined.Rds") 
gene_sets_SCISSORS_top25 <- readRDS("/work/users/c/h/changfei/00_SCISSORS/data/VAM_Markers_version5th/Top25/combined/VAM_Scissors_Allmarkers_Top25_combined.Rds") 
gene_sets_LM22 <- readRDS("/work/users/x/l/xlpeng/scRNAseq_reference/Genes_LM22.rds") 
gene_sets_PNET <- readRDS("/work/users/x/l/xlpeng/scRNAseq_reference/Genes_PNET_DECODER.rds") 
gene_sets_Zhou <- readRDS("/work/users/c/h/changfei/Other_Markers/VAM_gene_list/PDAC_marker_Zhou.Rds")


Gene_list <- list(
  gene_sets_Elyada = gene_sets_Elyada, 
  gene_sets_SCISSORS_top5 = gene_sets_SCISSORS_top5,
  gene_sets_SCISSORS_top25 = gene_sets_SCISSORS_top25 ,
  gene_sets_LM22 = gene_sets_LM22, 
  gene_sets_PNET = gene_sets_PNET,
  gene_sets_Zhou = gene_sets_Zhou,
  gene_sets_Werba = gene_sets_Werba
)

gene_sets <- list()

for (level1 in names(Gene_list)) {
  for (name2 in names(Gene_list[[level1]])) {
    gene_sets[[name2]] <- Gene_list[[level1]][[name2]]
  }
}



sc_singleR_decoder_AddModuleScore <-sc_singleR_decoder 
# Loop over both SCT and RNA assays
gene_sets_final <- list()
for (assay_name in c("SCT", "RNA")) {
  
  message(paste0("Running for assay: ", assay_name))
  
  # Set default and active assay
  DefaultAssay(sc_singleR_decoder_AddModuleScore) <- assay_name
  sc_singleR_decoder_AddModuleScore@active.assay <- assay_name
  
  data_mat <- GetAssayData(sc_singleR_decoder_AddModuleScore, assay = assay_name, slot = "data")
  
  for (Geneset_name in names(gene_sets)) {
    gene_set_tmp <- gene_sets[[Geneset_name]]
    gene_set_tmp <- gene_set_tmp[which(gene_set_tmp %in% rownames(data_mat))]
    gene_sets_final[[assay_name]][[Geneset_name]] <- gene_set_tmp
    
    if (length(gene_set_tmp) > 0) {
      sc_singleR_decoder_AddModuleScore <- AddModuleScore(object = sc_singleR_decoder_AddModuleScore, 
                                                          features = list(gene_set_tmp),
                                                          name = paste0(Geneset_name,"_",assay_name,"_AddModuleScore_"),
                                                          assay = assay_name,
                                                          ctrl = 80,
                                                          nbin = 20,
                                                          seed = 312)
    }
  }
}

# Save result
saveRDS(sc_singleR_decoder_AddModuleScore, paste0(data_dir, "06_seruat_object_singleR_Decoders_AddModuleScore.Rds"))



# make plot list----------------------------------------------------------------
title_size <- 20
## Dimplot------------------------
data_tmp <- sc_singleR_decoder
Dimplot_firstRound <- list()
group.by_list <- c("seurat_clusters","sample_name","sample_type","SingleR.labels.sc","SingleR.labels.bulk")
# group.by_list <- c("seurat_clusters","SingleR.labels.sc","SingleR.labels.bulk")
for (name in group.by_list) {
  Dimplot_firstRound[[name]] <- DimPlot(data_tmp,
                                        raster=FALSE,
                                        reduction = "umap",
                                        label = TRUE,
                                        group.by = name)+
    scale_color_manual(values = cols25())+ 
    theme(plot.title = element_text(size = title_size)) 
}

## VAM plot ----------------------
# sc_VAM_list <- readRDS(paste0(data_dir, "06_seruat_object_singleR_Decoders_VAM.Rds"))
gene_sets_data_index <- data_frame(
  data_name = names(Gene_list)
)

VAM_plots <- list()
for (name_VAM in names(sc_VAM_list)) {
  
  sc_VAM <- sc_VAM_list[[name_VAM]]
  DefaultAssay(sc_VAM) <- "VAMcdf"
  
  VAM_gene_sets <- list() 
  for (name_geneset in gene_sets_data_index$data_name) { 
    VAM_gene_sets[[name_geneset]] <- intersect(names(get(name_geneset)),rownames(sc_VAM@assays$VAMcdf$data)) 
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

# seurat gene enrichment plot
data_tmp <- sc_singleR_decoder_AddModuleScore
Plot_SeruatEnrich <- list()
for (assay_name in c("SCT", "RNA")) {
  for (name_data in names(Gene_list)) {
    for (Geneset_name in names(Gene_list[[name_data]])) {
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


# decoder plot -----------------------------------------------------------------
data_tmp <- sc_singleR_decoder
plots_decoder <- list()
decoder_names <- names(decoderWeights)
for(comp in decoder_names) {
  plots_decoder[[comp]] <- FeaturePlot(data_tmp, reduction = "umap", features = comp, pt.size = 0.3) +
    theme(plot.title = element_text(size = title_size))+
    ggtitle(paste(comp)) 
}


# marker gene feature plot------------------------------------------------------
core_markers_named <- c(
  "Epithelial"     = "EPCAM",
  "Endothelial"    = "PECAM1",
  "Fibroblast"     = "COL1A1",
  "Pericyte"       = "PDGFRB",
  "B_cell"         = "CD79A",
  "T_cell"         = "CD3D",
  "CD4_T_cell"     = "CD4",
  "CD8_T_cell"     = "CD8A",
  "NK_cell"        = "NKG7",
  "Monocyte"       = "CD14",
  "Macrophage"     = "CD68",
  "Neutrophil"     = "S100A8"
)

MarkerGene_Featureplot_list <- list()
for (name in names(core_markers_named)) {
  gene_tmp <- core_markers_named[[name]]
  Featureplot_tmp <- FeaturePlot(sc_singleR_decoder, features = gene_tmp, reduction = "umap") + ggtitle(paste0(gene_tmp,"--",name))
  MarkerGene_Featureplot_list[[name]] <- Featureplot_tmp
}

MarkerGene_Violinplot_list <- list()
for (name in names(core_markers_named)) {
  gene_tmp <- core_markers_named[[name]]
  Violinplot_tmp <- VlnPlot(sc_singleR_decoder, features = gene_tmp, pt.size = 0) +
    ggtitle(paste0(gene_tmp, " -- ", name)) +
    theme_classic(base_size = title_size) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  MarkerGene_Violinplot_list[[name]] <- Violinplot_tmp
}

# out pdf-----------------------------------------------------------------------
## dimplot
pdf_name <- paste0(fig_dir,"02_Dimplot_FirstroundClustering.pdf")
figure_number <- length(Dimplot_firstRound)
pdf(pdf_name,width = 6*figure_number,height = 6)
grid.arrange(grobs = Dimplot_firstRound, ncol = length(Dimplot_firstRound))
dev.off()

## decoderplot
pdf_name <- paste0(fig_dir,"04_umap_DECODER_FirstroundClustering.pdf")
pdf(pdf_name,width = 25,height = 20)
grid.arrange(grobs = plots_decoder[1:19], ncol = 5)
dev.off()

## VAM plot
for (name in names(VAM_plots)) {
  out_dir <- paste0(fig_dir, paste0("05_VAM_FirstRound_",name,"/"))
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
  out_dir <- paste0(fig_dir, paste0("06_SeuratAddModuleScore_FirstRound_",name,"/"))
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


## marker gene feature plot
pdf_name <- paste0(fig_dir,"06_MarkerGene_featureplot_FirstroundClustering.pdf")
ncol_plot <- 3
nrow_plot <- ceiling(figure_number / ncol_plot)
pdf(pdf_name, width = 5 * ncol_plot, height = 5 * nrow_plot)
grid.arrange(grobs = MarkerGene_Featureplot_list, ncol = 3)
dev.off()

pdf_name <- paste0(fig_dir,"07_MarkerGene_violinplot_FirstroundClustering.pdf")
figure_number <- length(MarkerGene_Violinplot_list)
pdf(pdf_name, width = 10 , height = 2 * figure_number)
grid.arrange(grobs = MarkerGene_Violinplot_list, ncol = 1)
dev.off()


# final annotation (just an example, need manually)-----------------------------
sc_annotation <- readRDS(paste0(data_dir,"05_seruat_object_singleR_Decoders.Rds"))
sc_annotation@meta.data <- sc_annotation@meta.data %>%
  mutate(label = case_when(
    seurat_clusters %in% c(0, 1, 8, 9, 10, 13, 14, 16) ~ "Epithelial_cells",
    seurat_clusters %in% c(4, 15)                       ~ "Fibroblasts",
    seurat_clusters %in% c(11)                           ~ "Endothelial_cells",
    seurat_clusters %in% c(5, 6, 7)                     ~ "Macrophage",
    seurat_clusters %in% c(17)                           ~ "Mast",
    seurat_clusters %in% c(2, 3, 12)                    ~ "T_cells",
    TRUE ~ as.character(seurat_clusters)
  ))

DimPlot(sc_annotation, reduction = "umap", group.by = "label", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25())

saveRDS(sc_annotation,paste0(data_dir,"07_seruat_objec_firstRound_annotated.Rds"))

pdf(paste0(fig_dir,"08_umap_FirstRoundClustering_annotation.pdf"), width = 7, height = 5)
DimPlot(sc_annotation, reduction = "umap", group.by = "seurat_clusters", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25())
DimPlot(sc_annotation, reduction = "umap", group.by = "label", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25())
if ("sample_name" %in% colnames(sc_annotation@meta.data)) {
  DimPlot(sc_annotation, reduction = "umap", group.by = "sample_name", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25())
}
if ("sample_type" %in% colnames(sc_annotation@meta.data)) {
  DimPlot(sc_annotation, reduction = "umap", group.by = "sample_type", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25())
}
dev.off()

# find specific marker for the first round clustering---------------------------
sc_annotation <- readRDS(paste0(data_dir,"07_seruat_objec_firstRound_annotated.Rds"))

library(future)
#plan("multisession")
options(future.globals.maxSize = 100 * 1024^3)
Markers_firstRound <- FindSpecificMarkers(sc_annotation, 
                                          assay.use = "SCT", 
                                          slot.use = "data", 
                                          ident.use = "label", 
                                          de.method = "wilcox", 
                                          log2fc.cutoff = 0, 
                                          perc.cutoff = 0.9) %>% 
  filter(p_val_adj < 0.05) 

saveRDS(Markers_firstRound,paste0(data_dir,"08_MarkerGenes_fristRoundClustering.Rds"))





##############################################
                                             #
# werba only - diagnostics of annotations    #
                                             #
##############################################

library(Seurat)
library(ggplot2)
library(dplyr)
library(pals)

data_dir <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Werba/data/"
fig_dir <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Werba/figure/"
sc <- readRDS(paste0(data_dir, "07_seruat_objec_firstRound_annotated.Rds"))

# 1. Fibroblasts → CAF ---------------------------------------------------------
sc$label[sc$label == "Fibroblasts"] <- "CAF"

# 2. Werba paper Figure 1D marker genes ----------------------------------------
werba_markers <- list(
  "T_NK"              = c("CCL5", "GNLY", "NKG7", "CCL4", "IL7R"),
  "Epithelial"        = c("TFF1", "LCN2", "KRT19", "SPINK1", "TFF2"),
  "Endothelial"       = c("SPARCL1", "ACKR1", "CCL14", "VWF", "COL4A1"),
  "Myeloid"           = c("SPP1", "APOE", "S100A9", "IFI30", "HLA-DRA"),
  "Prolif_epithelial" = c("UBE2C", "AKR1C2", "UBE2S", "CCNB1", "S100A2"),
  "Prolif_lymphoid"   = c("HIST1H4C", "HMGB2", "STMN1", "MKI67", "CENPF"),
  "B_Plasma"          = c("IGKC", "IGLC2", "IGHG1", "IGLC3", "IGLC1"),
  "Prolif_myeloid"    = c("MMP9", "CTSK", "ACP5", "CST3", "RGS10"),
  "CAFs"              = c("COL3A1", "COL1A2", "COL1A1", "SFRP2", "DCN"),
  "Mast"              = c("TPSAB1", "TPSB2", "CPA3", "MS4A2", "KIT")
)

# flatten to a vector, filter to genes that exist in the dataset
all_markers <- unlist(werba_markers)
all_markers <- all_markers[all_markers %in% rownames(sc)]
cat("Genes found:", length(all_markers), "out of", length(unlist(werba_markers)), "\n")

# 3. DotPlot (grouped by paper cell type) --------------------------------------
Idents(sc) <- "label"

pdf(paste0(fig_dir, "07D_DotPlot_Werba_paper_markers.pdf"), width = 18, height = 6)
DotPlot(sc, features = all_markers, group.by = "label") +
  RotatedAxis() +
  theme(axis.text.x = element_text(size = 8)) +
  ggtitle("Werba Paper Marker Genes - DotPlot")
dev.off()

# 4. DotPlot grouped by seurat_clusters ----------------------------------------
pdf(paste0(fig_dir, "07D_DotPlot_Werba_paper_markers_bycluster.pdf"), width = 18, height = 8)
DotPlot(sc, features = all_markers, group.by = "seurat_clusters") +
  RotatedAxis() +
  theme(axis.text.x = element_text(size = 8)) +
  ggtitle("Werba Paper Marker Genes by Cluster")
dev.off()

# 5. DoHeatmap (like Figure 1D) ------------------------------------------------
# downsample for speed if needed
sc_small <- subset(sc, downsample = 500)
Idents(sc_small) <- "label"

pdf(paste0(fig_dir, "07D_DoHeatmap_Werba_paper_markers.pdf"), width = 12, height = 10)
DoHeatmap(sc_small, features = all_markers, group.by = "label", slot = "scale.data") +
  theme(axis.text.y = element_text(size = 8))
dev.off()

# 6. Save updated annotation ---------------------------------------------------
saveRDS(sc, paste0(data_dir, "07_seruat_objec_firstRound_annotated.Rds"))

cat("Done!\n")










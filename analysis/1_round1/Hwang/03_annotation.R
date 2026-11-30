library(ggplot2)
library(Seurat)
library(dplyr)
library(pals)
library(gridExtra)
library(glue)
library(SCISSORS)
library(future)

author_name <- "Hwang"
fig_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/figure/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/data/")
cols25_extended <- colorRampPalette(cols25())(50)

sc_singleR_decoder <- readRDS(paste0(data_dir, "05_seruat_object_singleR_Decoders.Rds"))
sc_singleR_decoder$sample_name <- sc_singleR_decoder$sampleid
sc_singleR_decoder$sample_type <- ifelse(grepl("^T", sc_singleR_decoder$sampleid), "PDAC_Treated", ifelse(grepl("^U", sc_singleR_decoder$sampleid), "PDAC_Untreated", "Other"))

sc_annotation <- sc_singleR_decoder
sc_annotation@meta.data <- sc_annotation@meta.data %>%
  mutate(label = case_when(
    seurat_clusters %in% c(10)                              ~ "Acinar",
    seurat_clusters %in% c(0, 6, 12, 13, 18, 19, 25)       ~ "Fibroblasts",
    seurat_clusters %in% c(1, 4, 7, 8, 9, 14, 15, 16, 17, 20, 22, 23) ~ "Epithelial_cells",
    seurat_clusters %in% c(2)                               ~ "Endothelial_cells",
    seurat_clusters %in% c(11, 21)                          ~ "Gamma",
    seurat_clusters %in% c(3)                               ~ "Macrophage",
    seurat_clusters %in% c(24)                              ~ "Schwann",
    seurat_clusters %in% c(5)                               ~ "T_cells",
    TRUE ~ as.character(seurat_clusters)
  ))

cat("Annotation summary:\n")
print(table(sc_annotation$label))

DimPlot(sc_annotation, reduction = "umap", group.by = "label", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25_extended)
saveRDS(sc_annotation, paste0(data_dir, "07_seruat_objec_firstRound_annotated.Rds"))

pdf(paste0(fig_dir, "08_umap_FirstRoundClustering_annotation.pdf"), width = 7, height = 5)
DimPlot(sc_annotation, reduction = "umap", group.by = "seurat_clusters", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25_extended)
DimPlot(sc_annotation, reduction = "umap", group.by = "label", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25_extended)
DimPlot(sc_annotation, reduction = "umap", group.by = "sample_name", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25_extended)
DimPlot(sc_annotation, reduction = "umap", group.by = "sample_type", label=TRUE, pt.size = 0.75) + scale_color_manual(values = cols25_extended)
dev.off()

cat("Finding markers...\n")
options(future.globals.maxSize = 50 * 1024^3)
Markers_firstRound <- FindSpecificMarkers(sc_annotation,
                                          assay.use = "SCT",
                                          slot.use = "data",
                                          ident.use = "label",
                                          de.method = "wilcox",
                                          log2fc.cutoff = 0,
                                          perc.cutoff = 0.9) %>%
  filter(p_val_adj < 0.05)

saveRDS(Markers_firstRound, paste0(data_dir, "08_MarkerGenes_fristRoundClustering.Rds"))
cat("Done!\n")

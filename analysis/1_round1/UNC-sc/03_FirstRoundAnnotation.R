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

# parse args ------------------------------------------------------------------
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 03FirstRoundAnnotation.R <sample_name>")
sample_name <- args[1]

author_name = "UNC-sc"
# UNC-sc is the lab's internal cohort -- no public accession (the Elyada EGAD id that
# was here in the template it was derived from has been removed; it was unused anyway).

# set dir for loading and saving data-------------------------------------------
fig_dir  <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/merged+bySample/{author_name}/figure/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/merged+bySample/{author_name}/data/")
annotation_csv <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/merged+bySample/{author_name}/{author_name}_annotations.csv")

dir.create(fig_dir,  recursive = TRUE, showWarnings = FALSE)
dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)

# load annotation table -------------------------------------------------------
anno_all  <- read.csv(annotation_csv, stringsAsFactors = FALSE)
anno_this <- anno_all[anno_all$sample_name == sample_name, ]

stopifnot(nrow(anno_this) > 0)   # fail fast if this sample isn't in the CSV
message("Loaded ", nrow(anno_this), " cluster->label mappings for ", sample_name)
print(anno_this)

# load Seurat object (the one with SingleR + decoder, equivalent to sc_singleR_decoder) ---
sc_singleR_decoder <- readRDS(paste0(data_dir, "05_seruat_object_singleR_Decoders.Rds"))

# apply annotation ------------------------------------------------------------
# Build a named vector: cluster_id (as character) -> label
label_map <- setNames(anno_this$label, as.character(anno_this$cluster))

sc_annotation <- sc_singleR_decoder
sc_annotation@meta.data$label <- label_map[as.character(sc_annotation@meta.data$seurat_clusters)]

# defensive: any cluster missing from CSV falls back to cluster id ------------
missing <- is.na(sc_annotation@meta.data$label)
if (any(missing)) {
  missing_clusters <- unique(as.character(sc_annotation@meta.data$seurat_clusters[missing]))
  warning(sum(missing), " cells in clusters not listed in CSV: ",
          paste(missing_clusters, collapse = ", "), ". Using cluster id as fallback label.")
  sc_annotation@meta.data$label[missing] <-
    as.character(sc_annotation@meta.data$seurat_clusters[missing])
}

# sanity check ----------------------------------------------------------------
message("Label distribution:")
print(table(sc_annotation@meta.data$label))

# save annotated object (filename matches original pipeline) ------------------
saveRDS(sc_annotation, paste0(data_dir, "07_seruat_objec_firstRound_annotated.Rds"))

# plot (matches original pipeline) --------------------------------------------
pdf(paste0(fig_dir, "08_umap_FirstRoundClustering_annotation.pdf"), width = 7, height = 5)
print(
  DimPlot(sc_annotation, reduction = "umap", group.by = "seurat_clusters",
          label = TRUE, pt.size = 0.1) + scale_color_manual(values = cols25())
)
print(
  DimPlot(sc_annotation, reduction = "umap", group.by = "label",
          label = TRUE, pt.size = 0.1) + scale_color_manual(values = cols25())
)
print(
  DimPlot(sc_annotation, reduction = "umap", group.by = "sample_name",
          label = TRUE, pt.size = 0.1) + scale_color_manual(values = cols25())
)
dev.off()


### find specific marker for the first round clustering---------------------------

library(future)
options(future.globals.maxSize = 200 * 1024^3)
plan("multisession")

# FindSpecificMarkers needs at least two labels to compare against. A few samples are
# single-label (Grunwald GSM5075863 all CAF; Lin GSM4679542 and CSY EGAF00003210385 all
# Epithelial) -- it then returns an empty frame with no p_val_adj column and the filter()
# below kills the run AFTER 07_ was already written. Skip the marker step for those.
if (length(unique(na.omit(sc_annotation@meta.data$label))) < 2) {
  message("Only one label (", paste(unique(na.omit(sc_annotation@meta.data$label)), collapse = ", "),
          ") in ", sample_name, " -- skipping FindSpecificMarkers; no 08_MarkerGenes file.")
} else {
  Markers_firstRound <- FindSpecificMarkers(sc_annotation,
                                            assay.use = "SCT",
                                            slot.use = "data",
                                            ident.use = "label",
                                            de.method = "wilcox",
                                            log2fc.cutoff = 0,
                                            perc.cutoff = 0.9) %>%
    filter(p_val_adj < 0.05)

  saveRDS(Markers_firstRound,paste0(data_dir,"08_MarkerGenes_fristRoundClustering.Rds"))
}


###check annotation
# annotation_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/bySample/{author_name}/data/T10/")
# annotation <- readRDS(paste0(annotation_dir,"07_seruat_objec_firstRound_annotated.Rds"))
# table(annotation@meta.data$seurat_clusters, annotation@meta.data$label)



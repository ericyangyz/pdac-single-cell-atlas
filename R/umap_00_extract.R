# UMAP source tables for Fig 1a, Fig 3, Fig 4 and the supplementary UMAPs. Read-only on analysis data.
# Run: ~/bin/R-longleaf -f umap_00_extract.R --args <unit>   (submitted by umap_00_extract.sh)
# Output (manuscript/figures/umap/extract/), one gzipped csv per object:
#   round1_<unit>.csv.gz      cell, sample, label (merged round-1 label), u1, u2   from 07 (Hwang: split by new_treatment, one shared embedding)
#   Fib_<unit>.csv.gz         cell, sample, cluster, u1, u2                      from 10_..._Fib_reclustering_decoder.Rds
#   Epi_<unit>.csv.gz         cell, sample, cluster, u1, u2                      from 10_..._Epi_reclustering_decoder.Rds
# Calls are joined at plot time from <unit>/figure/05_calls/12_{CAF,Epi}_call_by_relscore.csv.
suppressPackageStartupMessages(library(Seurat))
unit <- commandArgs(trailingOnly = TRUE)[1]
base <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/"
out  <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/figures/umap/extract/"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# unit -> folder of the analysis unit (same as fig1_00_extract.R); Hwang subclusters live in untreated/ and treated/
paths <- c("UNC-sc" = "UNC-sc", Peng = "Peng/PDAC", Werba = "Werba", Zhou = "Zhou", Leem = "Leem",
           CSY = "Chan-seng-yue/resectable", Zhang = "Zhang/primary", Lin = "Lin/PDAC_subset",
           Steele = "Steele/PDAC_subset", Hwang = "Hwang", Elyada = "Elyada", Grunwald = "Grunwald",
           Lee = "Lee/PDAC", Moncada = "Moncada")
stopifnot(unit %in% names(paths))

# one object -> one table of cells and UMAP coordinates
umap_table <- function(obj, extra_columns) {
  reduction_name <- grep("^umap$", Reductions(obj), ignore.case = TRUE, value = TRUE)[1]
  cat("reductions:", Reductions(obj), " used:", reduction_name, "\n")
  coords <- Embeddings(obj, reduction_name)
  sample_column <- intersect(c("sample_name", "sample", "sampleid", "orig.ident"), colnames(obj@meta.data))[1]
  cat("cells", ncol(obj), " sample column:", sample_column, "\n")
  cells <- data.frame(cell = colnames(obj), sample = as.character(obj@meta.data[[sample_column]]))
  for (column in names(extra_columns)) cells[[column]] <- as.character(obj@meta.data[[extra_columns[[column]]]])
  cells$u1 <- round(coords[, 1], 4)
  cells$u2 <- round(coords[, 2], 4)
  cells
}
write_table <- function(cells, file_name) {
  write.csv(cells, gzfile(paste0(out, file_name)), row.names = FALSE)
  cat("wrote", file_name, nrow(cells), "cells\n")
}

# round 1: the whole dataset (07)
round1_object <- readRDS(paste0(base, paths[[unit]], "/data/07_seruat_objec_firstRound_annotated.Rds"))
round1_cells <- umap_table(round1_object, c(label = "label"))
print(table(round1_cells$label, useNA = "ifany"))
if (unit == "Hwang") {
  treatment <- round1_object$new_treatment
  print(table(treatment, useNA = "ifany"))
  write_table(round1_cells[treatment == "Untreated", ], "round1_Hwang_untreated.csv.gz")
  write_table(round1_cells[treatment != "Untreated", ], "round1_Hwang_treated.csv.gz")
} else {
  write_table(round1_cells, paste0("round1_", unit, ".csv.gz"))
}
rm(round1_object); gc()

# round 2: CAF (Fib) and Epi subclusters (10); Moncada has no Fib, Grunwald no Epi
subcluster_dirs <- if (unit == "Hwang") c(Hwang_untreated = "Hwang/untreated", Hwang_treated = "Hwang/treated") else setNames(paths[[unit]], unit)
for (unit_name in names(subcluster_dirs)) {
  for (compartment in c("Fib", "Epi")) {
    object_file <- paste0(base, subcluster_dirs[[unit_name]], "/data/10_seruat_object_", compartment, "_reclustering_decoder.Rds")
    if (!file.exists(object_file)) { cat("no", compartment, "object for", unit_name, "\n"); next }
    subcluster_object <- readRDS(object_file)
    subcluster_cells <- umap_table(subcluster_object, c(cluster = "seurat_clusters"))
    print(table(subcluster_cells$cluster))
    write_table(subcluster_cells, paste0(compartment, "_", unit_name, ".csv.gz"))
    rm(subcluster_object); gc()
  }
}
list.files(out)

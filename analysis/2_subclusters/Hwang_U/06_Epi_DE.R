library(Seurat)
library(SCISSORS)
library(dplyr)
library(glue)
options(future.globals.maxSize = Inf)  # FindFilteredMarkers sends big objects to parallel workers

author_name = "Hwang"

# set dir for loading and saving data-------------------------------------------
# copy of data_scRNAseq/UNC-sc/R/06_Epi_DE.R; only the config lines (author_name, paths, lines after the 07 is read) differ
fig_dir   <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/untreated/figure/06_DE/")
data_dir  <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/untreated/data/")
calls_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/untreated/figure/05_calls/")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
unlink(paste0(fig_dir, c("13_Epi_DE_all.csv", "13_Epi_DE_cells_per_sample.csv", "13_Epi_DE_skipped.txt", "13_Epi_genes_RNA.txt")))   # no stale output from an earlier run

# a dataset the rule cannot use drops out of the recurrence: write the reason and stop (batch: exit 0)
skip_de <- function(reason) {
  writeLines(reason, paste0(fig_dir, "13_Epi_DE_skipped.txt"))
  if (interactive()) stop("DE skipped: ", reason, call. = FALSE)
  message("DE skipped: ", reason)
  quit(save = "no", status = 0)
}

# part 1: which Epi clusters go into the DE-------------------------------------
calls <- read.csv(paste0(calls_dir, "12_Epi_call_by_relscore.csv"), colClasses = c(cluster = "character"))
calls$use <- calls$call %in% c("Basal-like", "Classical") & calls$call == calls$call_DECODER_rel
calls[, c("cluster", "n_cells", "call", "call_DECODER_rel", "use")]
if (!all(c("Basal-like", "Classical") %in% calls$call[calls$use])) skip_de("no usable Basal-like or no usable Classical cluster (relscore call == DECODER relative call)")

# part 2: cells for the DE (obj.1) and reference cells for the filter (obj.2)---
sc_epi <- readRDS(paste0(data_dir, "10_seruat_object_Epi_reclustering_decoder.Rds"))
sc_epi$call <- calls$call[match(as.character(sc_epi$seurat_clusters), calls$cluster)]
obj1 <- subset(sc_epi, cells = colnames(sc_epi)[sc_epi$seurat_clusters %in% calls$cluster[calls$use]])
table(obj1$call)

# obj.2 = whole dataset; Epi cells left out of the DE are dropped
sc_all <- readRDS(paste0(data_dir, "07_seruat_objec_firstRound_annotated.Rds"))
sc_all <- subset(sc_all, subset = new_treatment == "Untreated")
writeLines(rownames(sc_all[["RNA"]]), paste0(fig_dir, "13_Epi_genes_RNA.txt"))   # gene universe for the shared-gene step of the recurrence
sc_all$label_de <- as.character(sc_all$label)
drop <- setdiff(colnames(sc_epi), colnames(obj1))
table(sc_all$label_de)
length(drop)
if (all(colnames(sc_all) %in% c(colnames(obj1), drop))) skip_de("no reference cells left in obj.2 (every cell is an Epi cell in or left out of the DE)")

# part 3: pooled DE, same method and settings the lab used for v0--------------
mk <- FindFilteredMarkers(obj.1 = obj1, obj.2 = sc_all, ident.1 = "call", ident.2 = "label_de",
                          de.method = "wilcox", fdr.cutoff = 0.05, log2fc.cutoff = 0, perc.cutoff = 0.9,
                          extra.cell.filter = drop)
table(mk$cluster)

# part 4: patient check, keep genes whose direction holds in most patients------
X    <- GetAssayData(obj1, assay = "SCT", layer = "data")
samp <- obj1$sample_name
st   <- table(samp, obj1$call)
st
elig <- rownames(st)[st[, "Basal-like"] >= 20 & st[, "Classical"] >= 20]   # patients with >= 20 cells on each side
if (!length(elig)) skip_de("no patient with >= 20 cells on each side (patient check cannot run)")
lfc  <- sapply(elig, function(s) {
  p <- X[mk$gene, samp == s & obj1$call == "Basal-like", drop = FALSE]
  r <- X[mk$gene, samp == s & obj1$call == "Classical", drop = FALSE]
  log2(rowMeans(expm1(p)) + 1) - log2(rowMeans(expm1(r)) + 1)
})
mk$n_same_dir <- rowSums(sign(lfc) == ifelse(mk$cluster == "Basal-like", 1, -1))
mk$patient_ok <- mk$n_same_dir > length(elig) / 2
table(mk$cluster, mk$patient_ok)

# part 5: save------------------------------------------------------------------
mk <- mk[order(mk$cluster, -mk$avg_log2FC), ]
write.csv(mk, paste0(fig_dir, "13_Epi_DE_all.csv"), row.names = FALSE)
write.csv(as.data.frame.matrix(st), paste0(fig_dir, "13_Epi_DE_cells_per_sample.csv"))

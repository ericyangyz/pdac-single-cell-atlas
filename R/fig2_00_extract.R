# Fig 2 source tables (UNC-sc CAF). Read-only on analysis data. Run: ~/bin/R-longleaf -f fig2_00_extract.R
# Output (manuscript/figures/fig2/extract/):
#   caf_7clusters.csv   cell, cluster, sample, UMAP (tuned pipeline: k = sqrt(n), res 0.2)
#   caf_3clusters.csv   cell, cluster, UMAP (default pipeline; object backed up 2026-10-13 before the change)
#   paper_labels.csv    cell, DeCAF paper label (Changfei's UNC-sc_fibroblast.rds)
#   gene_specificity.csv  per SCISSORS call list gene: % expressing in own state vs other states
#   gene_expr.csv       log-normalised expression per cell of the top genes per list (+ CD74, HLA-DRA)
suppressPackageStartupMessages(library(Seurat))
P   <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
out <- paste0(P, "manuscript/figures/fig2/extract/")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(paste0(P, "data_scRNAseq/UNC-sc/data/10_seruat_object_Fib_reclustering_decoder.Rds"))
u <- Embeddings(obj, "umap")
d7 <- data.frame(cell = colnames(obj), cluster = as.character(obj$seurat_clusters), sample = obj$sample_name,
                 u1 = u[, 1], u2 = u[, 2])
print(table(d7$cluster))
write.csv(d7, paste0(out, "caf_7clusters.csv"), row.names = FALSE)

old <- readRDS(paste0(P, "archive/uncsc_fib_3cluster_backup_20261013/data/10_seruat_object_Fib_reclustering_decoder.Rds"))
u3 <- Embeddings(old, "umap")
d3 <- data.frame(cell = colnames(old), cluster = as.character(old$seurat_clusters), u1 = u3[, 1], u2 = u3[, 2])
print(table(d3$cluster))
cat("same UMAP as the 7-cluster object:", isTRUE(all.equal(d3$u1[match(d7$cell, d3$cell)], d7$u1)), "\n")
write.csv(d3, paste0(out, "caf_3clusters.csv"), row.names = FALSE)
rm(old); gc()

truth <- readRDS("/hickory/users/c/h/changfei/from_work/003datasets/scRNA_data/UNC-sc-data/UNC-sc_fibroblast.rds")
tr <- data.frame(cell = colnames(truth), paper = truth$label_DeCAFpaper)
print(table(tr$paper))
cat("cells shared with ours:", length(intersect(tr$cell, d7$cell)), "\n")
write.csv(tr, paste0(out, "paper_labels.csv"), row.names = FALSE)
rm(truth); gc()

# gene specificity within the 4 SCISSORS call lists (same lists as 05: myCAF -> proCAF, iCAF -> restCAF)
t25 <- readRDS(paste0(P, "tool/gene_lists/VAM_Scissors_Allmarkers_Top25_combined.Rds"))
sets <- setNames(t25[c("SCISSORS-CAFTop25-myCAF", "SCISSORS-CAFTop25-iCAF", "SCISSORS-CAFTop25-apCAF", "SCISSORS-StromaTop25-Perivascular")],
                 c("proCAF", "restCAF", "apCAF", "Perivascular"))
rel  <- read.csv(paste0(P, "data_scRNAseq/UNC-sc/figure/05_calls/12_CAF_call_by_relscore.csv"))
call <- rel$call[match(d7$cluster, as.character(rel$cluster))]
genes <- intersect(unique(c(unlist(sets), "CD74", "HLA-DRA")), rownames(obj))
X <- LayerData(obj, assay = "RNA", layer = "data")[genes, ]
spec <- data.frame()
for (s in names(sets)) {
  for (g in intersect(sets[[s]], genes)) {
    pct <- tapply(X[g, ] > 0, call, mean) * 100
    spec <- rbind(spec, data.frame(list = s, gene = g, pct_own = round(pct[[s]], 1),
                                   pct_other_max = round(max(pct[names(pct) != s]), 1)))
  }
}
spec$specificity <- spec$pct_own - spec$pct_other_max
spec <- spec[order(spec$list, -spec$specificity), ]
write.csv(spec, paste0(out, "gene_specificity.csv"), row.names = FALSE)
top <- sapply(names(sets), function(s) spec$gene[spec$list == s][1])
print(top)
keep <- c(top, "CD74", "HLA-DRA")
ex <- data.frame(cell = colnames(obj), t(as.matrix(X[keep, ])), check.names = FALSE)
write.csv(ex, paste0(out, "gene_expr.csv"), row.names = FALSE)
list.files(out)

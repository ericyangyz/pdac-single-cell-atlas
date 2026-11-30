# Fig 1 b/c source tables: read one unit's first-round object (07, merged label) and write small tables.
# Read-only on analysis data. Run: ~/bin/R-longleaf -f fig1_00_extract.R --args <unit>
# Output (manuscript/figures/fig1/extract/): <unit>_counts.csv (cells per sample x label),
#   <unit>_markers.csv (per label: n cells, mean log1p(CP10k) and % cells > 0 for candidate markers)
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
unit <- commandArgs(trailingOnly = TRUE)[1]
base <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/"
out  <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/figures/fig1/extract/"

# unit -> folder of the analysis unit (same subsets as the pipeline; Hwang split by new_treatment as in 04)
paths <- c("UNC-sc" = "UNC-sc", Peng = "Peng/PDAC", Werba = "Werba", Zhou = "Zhou", Leem = "Leem",
           CSY = "Chan-seng-yue/resectable", Zhang = "Zhang/primary", Lin = "Lin/PDAC_subset",
           Steele = "Steele/PDAC_subset", Hwang = "Hwang", Elyada = "Elyada", Grunwald = "Grunwald",
           Lee = "Lee/PDAC", Moncada = "Moncada")
stopifnot(unit %in% names(paths))

# candidate markers: the round-1 panel (core_markers_named) plus common extras, so the gene choice can change without rerunning
genes <- c("EPCAM", "KRT19", "KRT8", "KRT18", "PRSS1", "CPA1", "CTRB1", "CELA3A", "REG1A", "CHGA", "CHGB", "INS", "GCG", "SST",
           "COL1A1", "COL1A2", "DCN", "LUM", "PDGFRA", "PDGFRB", "RGS5", "ACTA2", "MYH11", "PECAM1", "VWF", "CDH5",
           "PTPRC", "CD3D", "CD3E", "CD4", "CD8A", "NKG7", "GNLY", "CD79A", "MS4A1", "MZB1", "JCHAIN", "CD14", "CD68",
           "LYZ", "CD163", "S100A8", "FCGR3B", "CSF3R", "TPSAB1", "TPSB2", "CPA3", "KIT", "S100B", "PLP1", "MKI67")

obj <- readRDS(paste0(base, paths[[unit]], "/data/07_seruat_objec_firstRound_annotated.Rds"))
cat("cells", ncol(obj), " assay class", class(obj[["RNA"]])[1], "\n")
md <- obj@meta.data
print(colnames(md))
for (cc in grep("tissue|site|type|treat|origin|location|disease|sample_name", colnames(md), ignore.case = TRUE, value = TRUE)) {
  v <- md[[cc]]
  if (length(unique(v)) <= 40) { cat("--", cc, "\n"); print(table(v, useNA = "ifany")) }
}
print(table(md$label, useNA = "ifany"))

# counts for the candidate genes only (v5 layers joined if split)
rna <- obj[["RNA"]]
if (inherits(rna, "Assay5")) {
  if (length(Layers(rna, search = "counts")) > 1) rna <- JoinLayers(rna)
  cnt <- LayerData(rna, layer = "counts")
} else {
  cnt <- GetAssayData(obj, assay = "RNA", slot = "counts")
}
g_in <- intersect(genes, rownames(cnt))
cat("markers missing:", setdiff(genes, rownames(cnt)), "\n")
lib <- if ("nCount_RNA" %in% colnames(md)) md$nCount_RNA else colSums(cnt)
X <- cnt[g_in, , drop = FALSE]
rm(cnt, rna); gc()
N <- X %*% Diagonal(x = 1e4 / lib)             # counts per 10k
N@x <- log1p(N@x)

# groups: Hwang is written as two units
grp_unit <- rep(unit, ncol(obj))
if (unit == "Hwang") grp_unit <- ifelse(md$new_treatment == "Untreated", "Hwang_untreated", "Hwang_treated")
samp_col <- intersect(c("sample_name", "sample", "sampleid", "orig.ident"), colnames(md))[1]   # Elyada: sample, Hwang: sampleid
cat("sample column:", samp_col, "\n")
samp <- as.character(md[[samp_col]])

for (u in unique(grp_unit)) {
  k <- grp_unit == u
  counts <- as.data.frame(table(sample_name = samp[k], label = md$label[k]), stringsAsFactors = FALSE)
  counts <- counts[counts$Freq > 0, ]
  names(counts)[3] <- "n_cells"
  write.csv(cbind(unit = u, counts), paste0(out, u, "_counts.csv"), row.names = FALSE)
  res <- list()
  for (lab in sort(unique(md$label[k]))) {
    cells <- which(k & md$label == lab)
    res[[lab]] <- data.frame(unit = u, label = lab, n_cells = length(cells), gene = g_in,
                             mean_log1p_cp10k = Matrix::rowMeans(N[, cells, drop = FALSE]),
                             pct_expr = 100 * Matrix::rowMeans(X[, cells, drop = FALSE] > 0))
  }
  res <- do.call(rbind, res)
  write.csv(res, paste0(out, u, "_markers.csv"), row.names = FALSE)
  cat(u, ": cells", sum(k), " labels", length(unique(md$label[k])), " rows", nrow(res), "\n")
}

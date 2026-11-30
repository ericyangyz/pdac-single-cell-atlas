# prep: one umap of all 15 units (supp fig 1b-d) or of their subclustered cells (supp fig 2b-d Epi, 3b-d Fib), made like round 1 + Harmony by study
## run: --args all | Epi | Fib (no argument = all)
# round 1 per dataset (data_scRNAseq/<unit>/R/03_FirstRoundClustering.R): PrepareData(use.sct = TRUE, n.HVG = 3000, regress.mt = TRUE,
#   n.PC = 20, which.dim.reduc = c("tsne", "umap"), initial.resolution = .5) = SCTransform -> RunPCA -> RunUMAP (uwot, lr 0.05, seed 312) -> clusters
# here: same SCTransform per study (split layers), same PCA / UMAP settings; added: Harmony by study; skipped: tSNE, clustering, annotation
# (labels are carried over from each unit's round 1 and round 2)
suppressPackageStartupMessages({library(Seurat); library(Matrix)})
options(future.globals.maxSize = 200 * 1024^3)
step <- function(...) cat(format(Sys.time(), "%H:%M:%S"), ..., "\n")
base <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/"
out  <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/figures/umap/extract/"
paths <- c("UNC-sc" = "UNC-sc", Peng = "Peng/PDAC", Werba = "Werba", Zhou = "Zhou", Leem = "Leem",
           CSY = "Chan-seng-yue/resectable", Zhang = "Zhang/primary", Lin = "Lin/PDAC_subset",
           Steele = "Steele/PDAC_subset", Hwang = "Hwang", Elyada = "Elyada", Grunwald = "Grunwald",
           Lee = "Lee/PDAC", Moncada = "Moncada")
compartment <- commandArgs(trailingOnly = TRUE)[1]
if (is.na(compartment)) compartment <- "all"
suffix <- if (compartment == "all") "" else paste0("_", compartment)   ## output names; all keeps the supp fig 1 names

# Step 1: counts + metadata from every 07 object (percent_MT on each unit's full gene set, as PrepareData does)
counts_list <- list(); meta_list <- list()
for (study in names(paths)) {
  obj <- readRDS(paste0(base, paths[[study]], "/data/07_seruat_objec_firstRound_annotated.Rds"))
  rna <- obj[["RNA"]]
  if (inherits(rna, "Assay5")) {
    if (length(Layers(rna, search = "counts")) > 1) rna <- JoinLayers(rna)
    counts <- LayerData(rna, layer = "counts")
  } else {
    counts <- GetAssayData(obj, assay = "RNA", slot = "counts")
  }
  meta <- obj@meta.data
  sample_column <- intersect(c("sample_name", "sample", "sampleid", "orig.ident"), colnames(meta))[1]
  unit <- rep(study, ncol(obj))
  if (study == "Hwang") unit <- ifelse(meta$new_treatment == "Untreated", "Hwang_untreated", "Hwang_treated")
  mt_genes <- grep("^MT-|^mt-", rownames(counts))
  cell_ids <- paste0(unit, "_", colnames(obj))
  colnames(counts) <- cell_ids
  if (compartment != "all") {                     ## only the cells subclustered in each unit (umap_00_extract.R tables); none: study left out
    subclustered <- c()
    for (unit_key in unique(unit)) {
      file_name <- paste0(out, compartment, "_", unit_key, ".csv.gz")
      if (file.exists(file_name)) subclustered <- c(subclustered, paste0(unit_key, "_", read.csv(gzfile(file_name), colClasses = c(cell = "character"))$cell))
    }
    keep <- cell_ids %in% subclustered
    step(study, sum(keep), "of", length(subclustered), compartment, "cells found")
    if (sum(keep) == 0) { rm(obj, rna); next }
    counts <- counts[, keep, drop = FALSE]; meta <- meta[keep, ]; unit <- unit[keep]; cell_ids <- cell_ids[keep]
  }
  counts_list[[study]] <- counts
  meta_list[[study]] <- data.frame(cell = cell_ids, unit = unit, study = study, sample = as.character(meta[[sample_column]]),
                                   label = as.character(meta$label),
                                   percent_MT = Matrix::colSums(counts[mt_genes, , drop = FALSE]) / Matrix::colSums(counts) * 100)
  step(study, ncol(counts), "cells,", nrow(counts), "genes,", length(mt_genes), "MT genes")
  rm(obj, rna); gc(verbose = FALSE)
}

# Step 2: genes found in every unit (cross-dataset merge)
gene_sets <- lapply(counts_list, rownames)
shared_genes <- Reduce(intersect, gene_sets)
step("genes in all", length(gene_sets), "studies:", length(shared_genes))
step("genes in all but Grunwald:", length(Reduce(intersect, gene_sets[names(gene_sets) != "Grunwald"])))
counts_all <- do.call(cbind, lapply(counts_list, function(m) m[shared_genes, ]))
meta_all <- do.call(rbind, meta_list); rownames(meta_all) <- meta_all$cell
rm(counts_list); gc(verbose = FALSE)
step("merged:", nrow(counts_all), "genes x", ncol(counts_all), "cells")

# Step 3: PrepareData steps on the merged object; SCT per study (each study keeps its own model, as in round 1)
merged <- CreateSeuratObject(counts = counts_all, meta.data = meta_all)
rm(counts_all); gc(verbose = FALSE)
merged[["RNA"]] <- split(merged[["RNA"]], f = merged$study)
## conserve.memory: residuals are never kept for all genes at once (same result, slower); the first run hit 268 GB without it (job 10433988)
merged <- SCTransform(merged, variable.features.n = 3000, vars.to.regress = "percent_MT", seed.use = 312, conserve.memory = TRUE, verbose = FALSE)
step("SCTransform done;", length(VariableFeatures(merged)), "variable features")
merged <- RunPCA(merged, features = VariableFeatures(merged), npcs = 20, verbose = FALSE, seed.use = 312)
step("PCA done")
merged <- RunUMAP(merged, umap.method = "uwot", dims = 1:20, n.components = 2, learning.rate = 0.05, reduction = "pca",
                  verbose = FALSE, seed.use = 312, reduction.name = "umap_unintegrated")
step("UMAP (no batch correction) done")
## checkpoint: Harmony only needs the PCA + study labels, so a later failure does not cost the 2 h SCTransform again
saveRDS(list(pca = Embeddings(merged, "pca"), umap_unintegrated = Embeddings(merged, "umap_unintegrated"),
             study = merged$study, variable_features = VariableFeatures(merged)), paste0(out, "merged_pca_checkpoint", suffix, ".rds"))

# Step 4: Harmony by study (the only added step), then the same UMAP on it
## harmony 2.0.5 dropped HarmonyMatrix, which Seurat 5.2.0 HarmonyIntegration still calls (job 10499518 failed here), so call RunHarmony directly
merged <- harmony::RunHarmony(merged, group.by.vars = "study", reduction.use = "pca", dims.use = 1:20,
                              reduction.save = "harmony", project.dim = FALSE, verbose = FALSE)
step("Harmony done")
merged <- RunUMAP(merged, umap.method = "uwot", dims = 1:20, n.components = 2, learning.rate = 0.05, reduction = "harmony",
                  verbose = FALSE, seed.use = 312, reduction.name = "umap_harmony")
step("UMAP (Harmony) done")

# Step 5: small outputs only (coordinates + embeddings), not the object
umap_raw <- Embeddings(merged, "umap_unintegrated"); umap_harmony <- Embeddings(merged, "umap_harmony")
coords <- data.frame(meta_all[colnames(merged), c("cell", "unit", "study", "sample", "label")],
                     raw_u1 = round(umap_raw[, 1], 4), raw_u2 = round(umap_raw[, 2], 4),
                     harmony_u1 = round(umap_harmony[, 1], 4), harmony_u2 = round(umap_harmony[, 2], 4))
write.csv(coords, gzfile(paste0(out, "merged_umap_coords", suffix, ".csv.gz")), row.names = FALSE)
saveRDS(list(pca = Embeddings(merged, "pca"), harmony = Embeddings(merged, "harmony"), variable_features = VariableFeatures(merged)),
        paste0(out, "merged_embeddings", suffix, ".rds"))
print(table(coords$unit))
step("all done")

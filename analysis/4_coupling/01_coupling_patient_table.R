# GOAL: Fig 5 tumor-stroma coupling, part 1 of 2
## we asked question: is a more Basal-like tumor paired with more proCAF fibroblasts in the same patient?
## one row per patient: Basal-like share, proCAF share, and mean tumor / CAF scores (master list vs SCISSORS top 25)

# Step 1: paths and the 11 units with both Fib and Epi DE files
library(Seurat)
base <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
out  <- paste0(base, "combined_analysis/output/coupling/01_coupling_patient_table/")
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# gather datasets we will analyze
units <- c("UNC-sc" = "UNC-sc", "Peng/PDAC" = "Peng", "Werba" = "Werba", "Chan-seng-yue/resectable" = "CSY_resectable",
           "Zhang/primary" = "Zhang_primary", "Zhou" = "Zhou", "Leem" = "Leem", "Steele/PDAC_subset" = "Steele",
           "Elyada" = "Elyada", "Hwang/untreated" = "Hwang_untreated", "Hwang/treated" = "Hwang_untreated")  # same study: leave untreated out too

# check that everything has tumor and CAF DE files
has_both <- sapply(names(units), function(d) all(file.exists(paste0(base, "data_scRNAseq/", d, "/figure/06_DE/",
                   c("13_proCAF_DE_cells_per_sample.csv", "13_Epi_DE_cells_per_sample.csv")))))
length(units); table(has_both)


# Step 2: our gene lists (LOO master lists and scissors t25)
## based on recurrence data
dir_caf <- paste0(base, "combined_analysis/output/CAF/01_master_list_curation/01_master_list_curation_minpct0.2/")
dir_tum <- paste0(base, "combined_analysis/output/tumor/01_master_list_curation/01_master_list_curation_minpct0.2/")
rec_caf <- read.csv(paste0(dir_caf, "recurrence_counts_core+UNC-sc+Elyada.csv"), check.names = FALSE)
rec_tum <- read.csv(paste0(dir_tum, "recurrence_counts_core+UNC-sc+Elyada.csv"), check.names = FALSE)

# LOO master lists; basically minus one-dataset top 100 and redo mean rank
top25 <- function(rec, side, drop) {
  keep <- setdiff(names(rec)[-(1:5)], drop)                # rank kept datasets
  rk   <- as.matrix(rec[, keep])
  d    <- data.frame(gene = rec$gene, cluster = rec$cluster,
                     n  = rowSums(!is.na(rk)),              # recurrence count
                     mr = round(rowMeans(rk, na.rm = TRUE), 1))
  d    <- d[d$cluster == side & d$n > 0, ]
  d    <- d[order(-d$n, d$mr), ]                            # most datasets first, then best mean rank
  head(d$gene, 25)
}

## SCISSORS top 25 (read & check)
t25 <- readRDS(paste0(base, "tool/gene_lists/VAM_Scissors_Allmarkers_Top25_combined.Rds"))
scissors <- list(proCAF = t25[["SCISSORS-CAFTop25-myCAF"]], restCAF = t25[["SCISSORS-CAFTop25-iCAF"]],
                 Basal = t25[["SCISSORS-PDACBroadTop25-Basal-like"]], Classical = t25[["SCISSORS-PDACBroadTop25-Classical"]])
dim(rec_caf); dim(rec_tum); lengths(scissors)
top25(rec_caf, "proCAF", drop = "Peng")      # example: the proCAF list we score Peng with


# Step 3: usable cells of one unit (06's rule)
## similar to what we did in original analysis 06 that did the annotation, we remove non-confident cells
usable_cells <- function(d, comp) {
  file  <- if (comp == "Fib") "12_CAF_call_by_relscore.csv" else "12_Epi_call_by_relscore.csv"
  calls <- read.csv(paste0(base, "data_scRNAseq/", d, "/figure/05_calls/", file), colClasses = c(cluster = "character"))
  if (comp == "Fib") calls$use <- calls$call %in% c("proCAF", "restCAF") & calls$call == calls$call_markers & calls$confident_markers
  if (comp == "Epi") calls$use <- calls$call %in% c("Basal-like", "Classical") & calls$call == calls$call_DECODER_rel
  obj <- readRDS(paste0(base, "data_scRNAseq/", d, "/data/10_seruat_object_", comp, "_reclustering_decoder.Rds"))
  obj$call <- calls$call[match(as.character(obj$seurat_clusters), calls$cluster)]   # each cell gets its cluster's call
  subset(obj, cells = colnames(obj)[obj$seurat_clusters %in% calls$cluster[calls$use]])
}
fib <- usable_cells("Peng/PDAC", "Fib")
epi <- usable_cells("Peng/PDAC", "Epi")
dim(fib); table(fib$call); dim(epi); table(epi$call)   # number of total fib (caf)/epi (tumor) cells


# Step 4: cell score = mean z of the list genes
## rename recurrence genes to symbols that match the dataset's rownames
ren <- unique(rbind(readRDS(paste0(dir_caf, "recurrence.rds"))$renamed,
                    readRDS(paste0(dir_tum, "recurrence.rds"))$renamed))   # x = old name, Suggested.Symbol = current
match_names <- function(genes, X) {
  old <- ren$x[match(genes, ren$Suggested.Symbol)]        # old name of a current symbol
  new <- ren$Suggested.Symbol[match(genes, ren$x)]        # current name of an old symbol
  g   <- ifelse(genes %in% rownames(X), genes, ifelse(old %in% rownames(X), old, new))
  unique(g[g %in% rownames(X)])
}

## cell score: z-score each list gene over this dataset's usable cells, then average the genes
list_score <- function(X, genes) {
  g <- match_names(genes, X)
  z <- t(scale(t(as.matrix(X[g, ]))))                     # scale() works on columns: flip genes to columns and back
  z <- z[is.finite(rowSums(z)), , drop = FALSE]            # drop genes with SD 0 (not expressed in these cells)
  colMeans(z)                                              # one number per cell
}

X_fib <- LayerData(fib, assay = "RNA", layer = "data")     # log-normalized RNA (the default assay is SCT)
caf_master <- list_score(X_fib, top25(rec_caf, "proCAF", drop = "Peng")) - list_score(X_fib, top25(rec_caf, "restCAF", drop = "Peng"))
dim(X_fib); length(caf_master); summary(caf_master); tapply(caf_master, fib$call, mean)


# Step 5: build per-patient list, including pro/rest basal/classical fractions and 3 lists of mean scores

## make the function to curate the table
patient_table <- function(d) {
  fib <- usable_cells(d, "Fib")
  epi <- usable_cells(d, "Epi")
  X_fib <- LayerData(fib, assay = "RNA", layer = "data")
  X_epi <- LayerData(epi, assay = "RNA", layer = "data")
  u <- units[[d]]                                             # rank column to leave out (LOO)
  caf_m <- list_score(X_fib, top25(rec_caf, "proCAF", u)) - list_score(X_fib, top25(rec_caf, "restCAF", u))
  caf_s <- list_score(X_fib, scissors$proCAF) - list_score(X_fib, scissors$restCAF)
  tum_m <- list_score(X_epi, top25(rec_tum, "Basal-like", u)) - list_score(X_epi, top25(rec_tum, "Classical", u))
  tum_s <- list_score(X_epi, scissors$Basal) - list_score(X_epi, scissors$Classical)
  pts  <- intersect(as.character(fib$sample_name), as.character(epi$sample_name))   # patients with both
  rows <- list()
  for (p in pts) {
    f <- fib$sample_name == p
    e <- epi$sample_name == p
    rows[[p]] <- data.frame(dataset = d, patient = p, n_fib = sum(f), n_epi = sum(e),
                            procaf_frac = mean(fib$call[f] == "proCAF"), basal_frac = mean(epi$call[e] == "Basal-like"),
                            caf_score_master = mean(caf_m[f]), caf_score_scissors = mean(caf_s[f]),
                            tum_score_master = mean(tum_m[e]), tum_score_scissors = mean(tum_s[e]))
  }
  do.call(rbind, rows)
}

## testing on one...
peng <- patient_table("Peng/PDAC")
dim(peng); head(peng, 3)

## applying to all
tabs <- list()
for (d in names(units)) {
  tabs[[d]] <- patient_table(d)
  # check: cell counts per patient equal 06's tables
  n_fib06 <- read.csv(paste0(base, "data_scRNAseq/", d, "/figure/06_DE/13_proCAF_DE_cells_per_sample.csv"), row.names = 1, check.names = FALSE)
  n_epi06 <- read.csv(paste0(base, "data_scRNAseq/", d, "/figure/06_DE/13_Epi_DE_cells_per_sample.csv"), row.names = 1, check.names = FALSE)
  p <- tabs[[d]]$patient
  same <- all(tabs[[d]]$n_fib == rowSums(n_fib06[match(p, rownames(n_fib06)), ])) &
          all(tabs[[d]]$n_epi == rowSums(n_epi06[match(p, rownames(n_epi06)), ]))
  cat(d, ": patients", length(p), ", counts match 06:", same, "\n")
}
pt <- do.call(rbind, tabs)
dim(pt); table(pt$dataset)
write.csv(pt, paste0(out, "per_patient.csv"), row.names = FALSE)

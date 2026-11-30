library(ggplot2)
library(Seurat)
library(dplyr)
library(glue)


# part 1: set up paths and load gene sets------------------------------------------------
author_name = "Chan-seng-yue"
run_epi     <- TRUE   # FALSE where Epi was not reclustered with the k = sqrt(n) step (parts 5-6 Epi skipped)
run_fib     <- TRUE   # FALSE where there are too few CAF to recluster (parts 4 and 6 Fib skipped)

# set dir for loading and saving data-------------------------------------------
# copy of data_scRNAseq/UNC-sc/R/05_SingleGene_plot.R; only the config lines (author_name, run_fib, paths) differ
fig_dir  <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/resectable/figure/05_calls/")
data_dir <- glue("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/{author_name}/resectable/data/")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

# gene sets---------------------------------------------------------------------
CAF_Gene_list <- readRDS("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/tool/gene_lists/CAF_marker_Genelist.Rds")
gene_sets_SCISSORS_top25 <- readRDS("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/tool/gene_lists/VAM_Scissors_Allmarkers_Top25_combined.Rds")

pct_cutoff <- 20   # gene counts as detected in a cluster if >= 20% of its cells express it


# part 2: absolute 20% rule on the Fib clusters, kept to show why it fails (UNC-sc only)----
if (author_name == "UNC-sc") {
sc_recluster <- readRDS(paste0(data_dir, "10_seruat_object_Fib_reclustering_decoder.Rds"))
abs_sets <- gene_sets_SCISSORS_top25[c("SCISSORS-CAFTop25-myCAF", "SCISSORS-CAFTop25-iCAF")]
names(abs_sets) <- c("proCAF", "restCAF")
abs_sets <- lapply(abs_sets, function(g) g[g %in% rownames(sc_recluster[["RNA"]])])

# n genes of each list detected in >= 20% of the cluster's cells; call = the list with more
dot_tmp <- DotPlot(sc_recluster, features = unique(unlist(abs_sets)), group.by = "seurat_clusters", assay = "RNA")
abs_tab <- sapply(abs_sets, function(g) with(dot_tmp$data[dot_tmp$data$features.plot %in% g, ], tapply(pct.exp >= pct_cutoff, id, sum)))
abs_tab <- data.frame(cluster = rownames(abs_tab), abs_tab, call_abs20 = ifelse(abs_tab[, "proCAF"] > abs_tab[, "restCAF"], "proCAF", "restCAF"))
abs_tab
write.csv(abs_tab, paste0(fig_dir, "12_CAF_absolute20.csv"), row.names = FALSE)

# dot plot: red ring = detected in >= 20% of cells (what the absolute rule counts)
dot_data <- do.call(rbind, lapply(names(abs_sets), function(s) cbind(dot_tmp$data[dot_tmp$data$features.plot %in% abs_sets[[s]], ], gene_set = s)))
dot_data$gene_set <- factor(dot_data$gene_set, levels = names(abs_sets))
dot_tmp$data <- dot_data
pdf(paste0(fig_dir, "12_CAF_absolute20_dotplot.pdf"), width = 16, height = 5)
print(dot_tmp +
        geom_point(data = dot_data[dot_data$pct.exp >= pct_cutoff, ], aes(size = pct.exp), shape = 21, colour = "red", stroke = 1, show.legend = FALSE) +
        facet_grid(~gene_set, scales = "free_x", space = "free_x", labeller = as_labeller(function(x) paste0("SCISSORS top25: ", x))) +
        RotatedAxis() + xlab(NULL) + ylab("Fib cluster") +
        theme(axis.text.x = element_text(size = 9), strip.background = element_blank(), strip.text = element_text(face = "bold"), strip.clip = "off", panel.spacing = unit(1, "lines")) +
        ggtitle(paste0(author_name, " Fib RNA: absolute rule counts red rings (detected in >= ", pct_cutoff, "% of cells); cluster 1 = proCAF-1 has 8 pro vs 12 rest")))
dev.off()
}

# part 4: call each Fib cluster by its marker genes found in the top25 lists-----
if (run_fib) {
sc_recluster <- readRDS(paste0(data_dir, "10_seruat_object_Fib_reclustering_decoder.Rds"))
call_sets <- gene_sets_SCISSORS_top25[c("SCISSORS-CAFTop25-myCAF", "SCISSORS-CAFTop25-iCAF", "SCISSORS-CAFTop25-apCAF", "SCISSORS-StromaTop25-Perivascular")]
names(call_sets) <- c("proCAF", "restCAF", "apCAF", "Perivascular")
call_sets <- lapply(call_sets, function(g) g[g %in% rownames(sc_recluster[["RNA"]])])

# marker genes of each cluster (vs the other Fib clusters), expressed in >= 20% of its cells
Idents(sc_recluster) <- "seurat_clusters"
markers <- FindAllMarkers(sc_recluster, assay = "RNA", only.pos = TRUE, min.pct = pct_cutoff / 100, logfc.threshold = 0.25)
markers <- markers[markers$p_val_adj < 0.05 & markers$pct.1 >= pct_cutoff / 100, ]

# our call = the list holding the most marker genes of the cluster; ties broken by the summed log2FC of those genes
n_tab    <- sapply(call_sets, function(g) table(markers$cluster[markers$gene %in% g]))
lfc_tab  <- sapply(call_sets, function(g) tapply(markers$avg_log2FC * (markers$gene %in% g), markers$cluster, sum, default = 0))
rank_tab <- t(sapply(seq_len(nrow(n_tab)), function(i) names(call_sets)[order(-n_tab[i, ], -lfc_tab[i, ])]))
top_n    <- apply(n_tab, 1, max)
runner_n <- apply(n_tab, 1, function(x) sort(x, decreasing = TRUE)[2])
call_tab <- data.frame(cluster = rownames(n_tab), n_cells = as.vector(table(Idents(sc_recluster))), n_markers = as.vector(table(markers$cluster)),
                       n_tab, call = rank_tab[, 1], tie = top_n == runner_n, runner_up = paste0(rank_tab[, 2], " (", runner_n, ")"))

# low confidence (call still kept): top list has < min_markers genes
min_markers <- 3
call_tab$confident <- top_n >= min_markers
call_tab$low_conf_reason <- trimws(ifelse(top_n < min_markers, paste0("only ", top_n, " markers; "), ""))

# share of the cluster's cells from its largest sample (patient effect check, info only)
if ("sample_name" %in% colnames(sc_recluster@meta.data)) {
  samp_tab <- table(sc_recluster$seurat_clusters, sc_recluster$sample_name)
  call_tab$top_sample <- paste0(colnames(samp_tab)[max.col(samp_tab, ties.method = "first")], " (", round(100 * apply(samp_tab, 1, max) / rowSums(samp_tab)), "%)")
}

# DeCAF paper label = most common label of the cluster's cells in the paper's CAF object (UNC-sc only)
DeCAF_path <- "/hickory/users/c/h/changfei/from_work/003datasets/scRNA_data/UNC-sc-data/UNC-sc_fibroblast.rds"
call_tab$DeCAF_label <- NA
if (author_name == "UNC-sc" && file.exists(DeCAF_path)) {
  DeCAF_meta <- readRDS(DeCAF_path)@meta.data
  DeCAF_tab  <- table(sc_recluster$seurat_clusters, DeCAF_meta[colnames(sc_recluster), "label_DeCAFpaper"])
  call_tab$DeCAF_label <- colnames(DeCAF_tab)[max.col(DeCAF_tab, ties.method = "first")]
  call_tab$DeCAF_pct   <- round(100 * apply(DeCAF_tab, 1, max) / call_tab$n_cells)
}
call_tab
write.csv(call_tab, paste0(fig_dir, "12_CAF_call_by_markers.csv"), row.names = FALSE)

# clusters with the same call sit together in both plots
call_tab$call <- factor(call_tab$call, levels = names(call_sets))
call_tab <- call_tab[order(call_tab$call, as.numeric(call_tab$cluster)), ]
call_tab$DeCAF_text <- ifelse(is.na(call_tab$DeCAF_label), "", paste0("DeCAF paper: ", call_tab$DeCAF_label))

# bar plot: one panel per call, black outline = the list that decided the call
call_long <- data.frame(cluster = rep(paste0("cluster ", call_tab$cluster, "\n", sub(": ", ":\n", call_tab$DeCAF_text), ifelse(call_tab$confident, "", "\n(low confidence)")), length(call_sets)),
                        call = rep(call_tab$call, length(call_sets)),
                        gene_set = factor(rep(names(call_sets), each = nrow(call_tab)), levels = names(call_sets)),
                        n = unlist(call_tab[names(call_sets)]))
call_long$cluster <- factor(call_long$cluster, levels = unique(call_long$cluster))
call_long$decides <- as.character(call_long$gene_set) == as.character(call_long$call)
pdf(paste0(fig_dir, "12_CAF_call_by_markers.pdf"), width = 13, height = 6)
print(ggplot(call_long, aes(x = cluster, y = n, fill = gene_set, group = gene_set)) +
        geom_col(aes(colour = decides), position = position_dodge(width = 0.9), width = 0.8, linewidth = 0.9) +
        geom_text(aes(label = ifelse(n > 0, n, "")), position = position_dodge(width = 0.9), vjust = -0.5, size = 4) +
        facet_grid(~call, scales = "free_x", space = "free_x", labeller = as_labeller(function(x) paste0("our call:\n", x))) +
        scale_fill_manual(values = c(proCAF = "#E74095", restCAF = "#288D92", apCAF = "#8C6BB1", Perivascular = "#999999"), name = "SCISSORS top25 list") +
        scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "transparent"), guide = "none") +
        scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
        theme_classic(base_size = 15) +
        theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 14), strip.clip = "off", axis.text.x = element_text(colour = "black", size = 11)) +
        xlab(NULL) + ylab("cluster marker genes found in the list") +
        ggtitle(paste0(author_name, " Fib: our call = the top25 list with the most cluster marker genes (black outline)")))
dev.off()

# dot plot: red ring = detected in >= 20% of cells, black ring = marker gene of that cluster (what the call counts)
row_label <- setNames(paste0(call_tab$cluster, "   our call: ", call_tab$call, ifelse(call_tab$DeCAF_text == "", "", paste0("   (", call_tab$DeCAF_text, ")"))), call_tab$cluster)
sc_recluster$call_label <- factor(unname(row_label[as.character(sc_recluster$seurat_clusters)]), levels = rev(unname(row_label)))
pdf(paste0(fig_dir, "12_CAF_call_by_markers_dotplot.pdf"), width = 22, height = 6)
for (sets_tmp in list(call_sets[c("proCAF", "restCAF")], call_sets[c("apCAF", "Perivascular")])) {
  dot_tmp  <- DotPlot(sc_recluster, features = unique(unlist(sets_tmp)), group.by = "call_label", assay = "RNA")
  dot_data <- do.call(rbind, lapply(names(sets_tmp), function(s) cbind(dot_tmp$data[dot_tmp$data$features.plot %in% sets_tmp[[s]], ], gene_set = s)))
  dot_data$gene_set  <- factor(dot_data$gene_set, levels = names(sets_tmp))
  dot_data$is_marker <- paste(dot_data$id, dot_data$features.plot) %in% paste(row_label[as.character(markers$cluster)], markers$gene)
  dot_tmp$data <- dot_data
  print(dot_tmp +
          geom_point(data = dot_data[dot_data$pct.exp >= pct_cutoff, ], aes(size = pct.exp), shape = 21, colour = "red", stroke = 0.6, show.legend = FALSE) +
          geom_point(data = dot_data[dot_data$is_marker, ], aes(size = pct.exp), shape = 21, colour = "black", stroke = 1.6, show.legend = FALSE) +
          facet_grid(~gene_set, scales = "free_x", space = "free_x", labeller = as_labeller(function(x) paste0("SCISSORS top25: ", x))) +
          RotatedAxis() + xlab(NULL) + ylab(NULL) +
          theme(axis.text.x = element_text(size = 9), strip.background = element_blank(), strip.text = element_text(face = "bold"), strip.clip = "off", panel.spacing = unit(1, "lines")) +
          ggtitle(paste0(author_name, " Fib RNA (red ring: detected in >= ", pct_cutoff, "% of cells; black ring: marker gene of that cluster, counted for the call)")))
}
dev.off()

}

# part 5: call each Epi cluster by DECODER weights (how the lab's Epi labels were set)----
if (run_epi) {
sc_recluster <- readRDS(paste0(data_dir, "10_seruat_object_Epi_reclustering_decoder.Rds"))

# our call = the higher of the cluster's mean BasalTumor and ClassicalTumor weight
call_tab <- aggregate(sc_recluster@meta.data[, c("BasalTumor", "ClassicalTumor", "bcRatio")], list(cluster = sc_recluster$seurat_clusters), function(x) round(mean(x, na.rm = TRUE), 3))
call_tab$cluster <- as.character(call_tab$cluster)
call_tab$n_cells <- as.vector(table(sc_recluster$seurat_clusters))
call_tab$call    <- ifelse(call_tab$BasalTumor > call_tab$ClassicalTumor, "Basal-like", "Classical")

# lab label = most common label of the cluster's cells in the lab's annotated Epi object (UNC-sc only)
lab_path <- "/hickory/users/c/h/changfei/from_work/01_CAPER_Paper/04_scRNA_process/data/Yehseq_Epithelial_recluster_annotation.Rds"
call_tab$lab_label <- NA
if (author_name == "UNC-sc" && file.exists(lab_path)) {
  lab_meta <- readRDS(lab_path)@meta.data
  lab_tab  <- table(sc_recluster$seurat_clusters, lab_meta[colnames(sc_recluster), "label_recluster"])
  call_tab$lab_label <- colnames(lab_tab)[max.col(lab_tab, ties.method = "first")]
  call_tab$lab_pct   <- round(100 * apply(lab_tab, 1, max) / call_tab$n_cells)
}
call_tab
write.csv(call_tab, paste0(fig_dir, "12_Epi_call_by_DECODER.csv"), row.names = FALSE)

# clusters with the same call sit together in the bar plot
call_tab$call <- factor(call_tab$call, levels = c("Basal-like", "Classical"))
call_tab <- call_tab[order(call_tab$call, as.numeric(call_tab$cluster)), ]
call_tab$lab_text <- ifelse(is.na(call_tab$lab_label), "", paste0("lab label: ", call_tab$lab_label, ifelse(call_tab$lab_label == as.character(call_tab$call), "", " (differs)")))

# bar plot: one panel per call, black outline = the weight that decided the call
call_long <- data.frame(cluster = rep(paste0("cluster ", call_tab$cluster, "\n", sub(": ", ":\n", call_tab$lab_text)), 2),
                        call = rep(call_tab$call, 2),
                        weight = factor(rep(c("BasalTumor", "ClassicalTumor"), each = nrow(call_tab)), levels = c("BasalTumor", "ClassicalTumor")),
                        value = c(call_tab$BasalTumor, call_tab$ClassicalTumor))
call_long$cluster <- factor(call_long$cluster, levels = unique(call_long$cluster))
call_long$decides <- (call_long$weight == "BasalTumor") == (call_long$call == "Basal-like")
pdf(paste0(fig_dir, "12_Epi_call_by_DECODER.pdf"), width = 12, height = 6)
print(ggplot(call_long, aes(x = cluster, y = value, fill = weight, group = weight)) +
        geom_col(aes(colour = decides), position = position_dodge(width = 0.9), width = 0.8, linewidth = 0.9) +
        geom_text(aes(label = sprintf("%.2f", value)), position = position_dodge(width = 0.9), vjust = -0.5, size = 4) +
        facet_grid(~call, scales = "free_x", space = "free_x", labeller = as_labeller(function(x) paste0("our call:\n", x))) +
        scale_fill_manual(values = c(BasalTumor = "#F89B0E", ClassicalTumor = "#3B4EA8"), name = "DECODER weight") +
        scale_colour_manual(values = c(`TRUE` = "black", `FALSE` = "transparent"), guide = "none") +
        scale_y_continuous(expand = expansion(mult = c(0, 0.1))) +
        theme_classic(base_size = 15) +
        theme(strip.background = element_blank(), strip.text = element_text(face = "bold", size = 14), strip.clip = "off", axis.text.x = element_text(colour = "black", size = 11)) +
        xlab(NULL) + ylab("mean DECODER weight of the cluster") +
        ggtitle(paste0(author_name, " Epi: our call = the higher mean DECODER weight (black outline)")))
dev.off()
}

# part 6: call each cluster by relative module scores (same rule for Fib and Epi)-----------
# per gene set: AddModuleScore per cell -> cluster mean -> minus the mean over clusters; call = highest, margin = gap to runner-up
# top_above_mean = FALSE: the called set is below average too (cluster is low on every set)
relscore_call <- function(obj, sets) {
  sets <- lapply(sets, function(g) g[g %in% rownames(obj[["RNA"]])])
  obj  <- AddModuleScore(obj, features = sets, assay = "RNA", name = "relset", seed = 1)
  raw  <- sapply(seq_along(sets), function(i) tapply(obj@meta.data[[paste0("relset", i)]], obj$seurat_clusters, mean))
  colnames(raw) <- names(sets)
  rel  <- sweep(raw, 2, colMeans(raw))
  top2 <- t(apply(rel, 1, function(x) order(-x)[1:2]))
  tab  <- data.frame(cluster = rownames(raw), n_cells = as.vector(table(obj$seurat_clusters)),
                     call = names(sets)[top2[, 1]], runner_up = names(sets)[top2[, 2]],
                     margin = round(rel[cbind(seq_len(nrow(rel)), top2[, 1])] - rel[cbind(seq_len(nrow(rel)), top2[, 2])], 3),
                     top_above_mean = rel[cbind(seq_len(nrow(rel)), top2[, 1])] > 0,
                     setNames(data.frame(round(rel, 3)), paste0("rel_", names(sets))),
                     setNames(data.frame(round(raw, 3)), paste0("raw_", names(sets))), check.names = FALSE)
  if ("sample_name" %in% colnames(obj@meta.data)) {
    samp_tab <- table(obj$seurat_clusters, obj$sample_name)
    tab$top_sample <- paste0(colnames(samp_tab)[max.col(samp_tab, ties.method = "first")], " (", round(100 * apply(samp_tab, 1, max) / rowSums(samp_tab)), "%)")
  }
  tab
}

# heat map of relative scores, rows grouped by call; [ ] = paper/lab label when there is one
plot_relscore <- function(tab, ref, title) {
  rc   <- grep("^rel_", colnames(tab), value = TRUE)
  sets <- sub("^rel_", "", rc)
  ref  <- rep_len(ref, nrow(tab))
  ord  <- order(factor(tab$call, levels = sets), as.numeric(tab$cluster))
  tab  <- tab[ord, ]; ref <- ref[ord]
  lab  <- paste0(tab$cluster, "  ", tab$call, "  (margin ", tab$margin, ")", ifelse(is.na(ref), "", paste0("  [", ref, "]")))
  long <- data.frame(cluster = factor(rep(lab, length(rc)), levels = rev(lab)),
                     gene_set = factor(rep(sets, each = nrow(tab)), levels = sets),
                     score = unlist(tab[rc]))
  ggplot(long, aes(x = gene_set, y = cluster, fill = score)) +
    geom_tile(colour = "white") +
    geom_text(aes(label = sprintf("%.3f", score)), size = 4.5) +
    scale_fill_gradient2(low = "#2a78d6", mid = "white", high = "#eb6834", name = "score minus\nmean over\nclusters") +
    theme_classic(base_size = 14) + xlab(NULL) + ylab(NULL) +
    ggtitle(title, subtitle = "module score per cell -> cluster mean -> minus mean over clusters; [ ] = paper/lab label")
}

if (run_fib) {
# Fib: SCISSORS top25 lists; side evidence = DeCAF 9+9 by the same rule and part 4's marker call
fib_sets <- setNames(gene_sets_SCISSORS_top25[c("SCISSORS-CAFTop25-myCAF", "SCISSORS-CAFTop25-iCAF", "SCISSORS-CAFTop25-apCAF", "SCISSORS-StromaTop25-Perivascular")],
                     c("proCAF", "restCAF", "apCAF", "Perivascular"))
sc_fib  <- readRDS(paste0(data_dir, "10_seruat_object_Fib_reclustering_decoder.Rds"))
fib_rel <- relscore_call(sc_fib, fib_sets)
fib_rel$call_DeCAF9 <- relscore_call(sc_fib, setNames(CAF_Gene_list$DeCAF[1:2], c("proCAF", "restCAF")))$call
mk  <- read.csv(paste0(fig_dir, "12_CAF_call_by_markers.csv"), colClasses = c(cluster = "character"))
idx <- match(fib_rel$cluster, mk$cluster)
fib_rel$call_markers      <- mk$call[idx]
fib_rel$confident_markers <- mk$confident[idx]
fib_rel$DeCAF_label       <- mk$DeCAF_label[idx]
fib_rel
write.csv(fib_rel, paste0(fig_dir, "12_CAF_call_by_relscore.csv"), row.names = FALSE)
}

# Epi: Moffitt tumor lists; side evidence = DECODER weights by the same rule and part 5's absolute DECODER call
if (run_epi) {
moffitt <- readRDS("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/tool/gene_lists/VAM_Gene_list_fromsubtypeSchema_231026_exclude_Puleo_tumor_Puleo.Rds")$Moffitt_tumor
sc_epi  <- readRDS(paste0(data_dir, "10_seruat_object_Epi_reclustering_decoder.Rds"))
epi_rel <- relscore_call(sc_epi, setNames(moffitt[c("Moffitt-tumor-Basal-like", "Moffitt-tumor-Classical")], c("Basal-like", "Classical")))
dec     <- aggregate(sc_epi@meta.data[, c("BasalTumor", "ClassicalTumor")], list(cluster = sc_epi$seurat_clusters), function(x) mean(x, na.rm = TRUE))
dec_rel <- sweep(as.matrix(dec[, -1]), 2, colMeans(dec[, -1]))
epi_rel$call_DECODER_rel <- ifelse(dec_rel[, 1] > dec_rel[, 2], "Basal-like", "Classical")[match(epi_rel$cluster, as.character(dec$cluster))]
dc  <- read.csv(paste0(fig_dir, "12_Epi_call_by_DECODER.csv"), colClasses = c(cluster = "character"))
idx <- match(epi_rel$cluster, dc$cluster)
epi_rel$call_DECODER <- dc$call[idx]
epi_rel$lab_label    <- dc$lab_label[idx]
epi_rel
write.csv(epi_rel, paste0(fig_dir, "12_Epi_call_by_relscore.csv"), row.names = FALSE)
}

pdf(paste0(fig_dir, "12_call_by_relscore.pdf"), width = 11, height = 7)
if (run_fib) print(plot_relscore(fib_rel, if (is.null(fib_rel$DeCAF_label)) NA else fib_rel$DeCAF_label, paste0(author_name, " Fib: call = highest relative score (SCISSORS top25)")))
if (run_epi) print(plot_relscore(epi_rel, if (is.null(epi_rel$lab_label)) NA else epi_rel$lab_label, paste0(author_name, " Epi: call = highest relative score (Moffitt tumor)")))
dev.off()

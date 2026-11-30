# prep: shared umap helpers (fig1a cards, fig3a, fig4a, supp umaps)

## source after 00_figure_style.R; reads the tables made by umap_00_extract.R

# Step 1: datasets (fig1b order) and their folders
umap_extract_dir <- paste0(fig_dir, "umap/extract/")
umap_project_dir <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
umap_units <- data.frame(
  key  = c("UNC-sc", "Hwang_treated", "Hwang_untreated", "Lin", "Peng", "Zhang", "Zhou", "Werba", "Elyada", "Steele",
           "Lee", "Moncada", "CSY", "Leem", "Grunwald"),
  dir  = c("UNC-sc", "Hwang/treated", "Hwang/untreated", "Lin/PDAC_subset", "Peng/PDAC", "Zhang/primary", "Zhou", "Werba",
           "Elyada", "Steele/PDAC_subset", "Lee/PDAC", "Moncada", "Chan-seng-yue/resectable", "Leem", "Grunwald"),
  name = c("UNC-sc", "Hwang T*", "Hwang U*", "Lin", "Peng", "Zhang", "Zhou", "Werba", "Elyada", "Steele",
           "Lee", "Moncada", "Chan-Seng-Yue", "Leem", "Grunwald"))

# Step 2: read the tables; label -> cell type (same as fig1.R Step 2); cluster -> call (same rules as 06)
type_of <- c(Epithelial = "Epithelial", Epithelial_cells = "Epithelial", Acinar = "Acinar", Gamma = "Endocrine",
             CAF = "CAF", CAFs = "CAF", Fibroblast = "CAF", Fibroblasts = "CAF",
             Endothelial = "Endothelial", Endothelial_cells = "Endothelial", Schwann = "Schwann",
             T_cell = "T", T_cells = "T", NK_cell = "NK", B_cell = "B",
             Macrophage = "Macrophage", Monocyte = "Monocyte", Neutrophil = "Neutrophil", Neutrophils = "Neutrophil",
             Mast = "Mast")
col_epi_class <- c(col_subtype, `Not usable` = col_celltype[["Other"]])   # same as fig3a
col_caf_class <- c(col_caf, `Not usable` = col_celltype[["Other"]])       # same as fig4a
read_umap <- function(file_name) {
  cells <- read.csv(gzfile(paste0(umap_extract_dir, file_name)), colClasses = c(cell = "character", sample = "character"))
  set.seed(1)
  cells[sample(nrow(cells)), ]                                    ## shuffled, so no group always sits on top
}
read_round1 <- function(unit_key) {
  cells <- read_umap(paste0("round1_", unit_key, ".csv.gz"))
  cells$type <- unname(type_of[cells$label])
  cells$type[is.na(cells$type)] <- "Other"
  cells$type <- factor(cells$type, levels = names(col_celltype))
  cells
}
read_subclusters <- function(unit_key, compartment) {            ## compartment: "Fib" or "Epi"
  file_name <- paste0(compartment, "_", unit_key, ".csv.gz")
  if (!file.exists(paste0(umap_extract_dir, file_name))) return(NULL)   ## Moncada has no Fib, Grunwald no Epi
  cells <- read_umap(file_name)
  calls_dir <- paste0(umap_project_dir, "data_scRNAseq/",
                      umap_units$dir[umap_units$key == unit_key], "/figure/05_calls/")
  if (compartment == "Fib") {
    calls <- read.csv(paste0(calls_dir, "12_CAF_call_by_relscore.csv"), colClasses = c(cluster = "character"))
    calls$use <- calls$call %in% c("proCAF", "restCAF") & calls$call == calls$call_markers & calls$confident_markers   # same rule as 06_proCAF_DE.R
    class_levels <- names(col_caf_class)
  } else {
    calls <- read.csv(paste0(calls_dir, "12_Epi_call_by_relscore.csv"), colClasses = c(cluster = "character"))
    calls$use <- calls$call %in% c("Basal-like", "Classical") & calls$call == calls$call_DECODER_rel                      # same rule as 06_Epi_DE.R
    class_levels <- names(col_epi_class)
  }
  calls$class <- ifelse(calls$use, calls$call, "Not usable")
  cells$cluster <- as.character(cells$cluster)
  cells$class <- factor(calls$class[match(cells$cluster, calls$cluster)], levels = class_levels)
  cells[order(cells$class == "Not usable", decreasing = TRUE), ]   ## grey cells drawn first (underneath)
}

# Step 3: the umap look (same as fig2.R Step 3)
## points 0.5: smaller ones almost vanish in the svg
umap_theme <- theme_atlas() + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
                                    axis.title = element_blank(), plot.title = element_text(hjust = 0.5), aspect.ratio = 1)
umap_panel <- function(cells, colour_column, colours, title, legend_name = NULL, raster_dpi = NULL, point_size = 0.5) {
  legend_keys <- data.frame(u1 = cells$u1[1], u2 = cells$u2[1], group = factor(names(colours), levels = names(colours)))
  cell_points <- geom_point(aes(colour = .data[[colour_column]]), size = point_size, stroke = 0, show.legend = FALSE)
  if (!is.null(raster_dpi)) cell_points <- ggrastr::rasterise(cell_points, dpi = raster_dpi)   ## many cells: points as one image, text stays vector
  ggplot(cells, aes(u1, u2)) +
    cell_points +
    geom_point(data = legend_keys, aes(colour = group), alpha = 0) +   ## every level in every legend, so patchwork keeps one
    scale_colour_manual(values = colours, limits = names(colours), name = legend_name,
                        guide = guide_legend(override.aes = list(size = 2, alpha = 1))) +
    labs(title = title) +
    umap_theme
}
add_umap_arrows <- function(umap_plot, cells) {
  u1_range <- range(cells$u1)
  u2_range <- range(cells$u2)
  arrow_x  <- u1_range[1] - 0.02 * diff(u1_range)
  arrow_y  <- u2_range[1] - 0.02 * diff(u2_range)
  umap_plot +
    annotate("segment", x = arrow_x, xend = arrow_x + 0.2 * diff(u1_range), y = arrow_y, yend = arrow_y,
             arrow = arrow(length = unit(1, "mm"), type = "closed"), linewidth = lw(0.5)) +
    annotate("segment", x = arrow_x, xend = arrow_x, y = arrow_y, yend = arrow_y + 0.2 * diff(u2_range),
             arrow = arrow(length = unit(1, "mm"), type = "closed"), linewidth = lw(0.5)) +
    annotate("text", x = arrow_x, y = arrow_y - 0.03 * diff(u2_range), label = "UMAP 1", hjust = 0, vjust = 1,
             size = 6 / .pt, family = "Arial") +
    annotate("text", x = arrow_x - 0.03 * diff(u1_range), y = arrow_y, label = "UMAP 2", hjust = 0, vjust = 0,
             angle = 90, size = 6 / .pt, family = "Arial") +
    coord_cartesian(clip = "off")
}

# Step 4: fig3a / fig4a: all cells -> subclusters (call, patient) -> DE -> this dataset's top 100 (card as on fig1a)
## the card copies fig1a_flowchart.pptx (mm): 3.6 mm rows, 7 mm grey rank column, gene columns 13 mm (11.5 on fig1a; real gene names need more),
## headers at 25% color, 0.5 pt #4D4D4D lines, 7 pt text, two cards behind it shifted 1.2 mm up-right
top100_card <- function(side_names, side_colours, left_genes, right_genes) {
  line_grey <- "#4D4D4D"
  row_y <- 18 - 1.8 - 3.6 * (0:4)                                   ## centres of the 5 rows: 1, 2, 3, ..., 100
  ggplot() +
    annotate("rect", xmin = 2.4, xmax = 35.4, ymin = 2.4, ymax = 24, fill = "white", colour = line_grey, linewidth = lw(0.5)) +
    annotate("rect", xmin = 1.2, xmax = 34.2, ymin = 1.2, ymax = 22.8, fill = "white", colour = line_grey, linewidth = lw(0.5)) +
    annotate("rect", xmin = 0, xmax = 33, ymin = 0, ymax = 21.6, fill = "white", colour = NA) +
    annotate("rect", xmin = 0, xmax = 7, ymin = 0, ymax = 18, fill = "#F2F2F2") +
    annotate("rect", xmin = c(7, 20), xmax = c(20, 33), ymin = 18, ymax = 21.6, fill = side_colours, alpha = 0.25) +
    annotate("rect", xmin = 0, xmax = 33, ymin = 0, ymax = 21.6, fill = NA, colour = line_grey, linewidth = lw(0.5)) +
    annotate("segment", x = 0, xend = 33, y = 18, yend = 18, colour = line_grey, linewidth = lw(0.5)) +
    annotate("segment", x = 7, xend = 7, y = 0, yend = 18, colour = line_grey, linewidth = lw(0.5)) +
    annotate("text", x = c(13.5, 26.5), y = 19.8, label = side_names, size = 7 / .pt, family = "Arial") +
    annotate("text", x = 5.5, y = row_y, label = c("1", "2", "3", "…", "100"), hjust = 1, size = 7 / .pt, family = "Arial") +
    annotate("text", x = 13.5, y = row_y, label = c(left_genes[1:3], "…", left_genes[4]),
             fontface = c("italic", "italic", "italic", "plain", "italic"), size = 7 / .pt, family = "Arial") +
    annotate("text", x = 26.5, y = row_y, label = c(right_genes[1:3], "…", right_genes[4]),
             fontface = c("italic", "italic", "italic", "plain", "italic"), size = 7 / .pt, family = "Arial") +
    coord_fixed(xlim = c(0, 35.4), ylim = c(0, 24), expand = FALSE, clip = "off") +
    theme_void()
}
## genes ranked 1, 2, 3 and last (100) in one dataset's own top 100 (its column in the recurrence table)
dataset_top_genes <- function(compartment, side, recurrence_column) {
  list_dir <- if (compartment == "Epi") "tumor" else "CAF"
  recurrence <- read.csv(paste0(umap_project_dir, "combined_analysis/output/", list_dir, "/01_master_list_curation/01_master_list_curation_minpct0.2/",
                                "recurrence_counts_core+UNC-sc+Elyada.csv"), check.names = FALSE)
  ranked <- recurrence[recurrence$cluster == side & !is.na(recurrence[[recurrence_column]]), ]
  ranked <- ranked[order(ranked[[recurrence_column]]), ]
  c(ranked$gene[1:3], ranked$gene[nrow(ranked)])
}
arrow_with_text <- function(label) {
  ggplot() +
    annotate("segment", x = 0, xend = 1, y = 0.5, yend = 0.5, arrow = arrow(length = unit(1.5, "mm"), type = "closed"), linewidth = lw(0.75)) +
    annotate("text", x = 0.5, y = 0.55, label = label, size = 7 / .pt, family = "Arial", vjust = 0, lineheight = 0.9) +
    scale_x_continuous(limits = c(-0.05, 1.05)) + scale_y_continuous(limits = c(0, 1)) + theme_void()
}
subcluster_row <- function(unit_key, compartment, recurrence_column = unit_key) {
  unit_name <- umap_units$name[umap_units$key == unit_key]
  cell_type <- if (compartment == "Epi") "Epithelial" else "CAF"
  side_names <- if (compartment == "Epi") names(col_subtype) else names(col_caf)
  side_colours <- if (compartment == "Epi") col_subtype else col_caf
  small_title <- theme(plot.title = element_text(size = 7, hjust = 0.5, margin = margin(b = 0.5)), plot.margin = margin(1, 1, 1, 1))
  all_cells <- read_round1(unit_key)
  all_cells$shown <- factor(ifelse(all_cells$type == cell_type, cell_type, "Other cells"), levels = c("Other cells", cell_type))
  all_cells <- all_cells[order(all_cells$shown), ]
  panel_all <- umap_panel(all_cells, "shown", c(`Other cells` = col_celltype[["Other"]], setNames(col_celltype[[cell_type]], cell_type)),
                          paste0(unit_name, ", all cells (", format(nrow(all_cells), big.mark = ","), ")")) + theme(legend.position = "none")
  subclusters <- read_subclusters(unit_key, compartment)
  colours_class <- if (compartment == "Epi") col_epi_class else col_caf_class
  cluster_positions <- aggregate(cbind(u1, u2) ~ cluster, data = subclusters, FUN = median)
  panel_call <- umap_panel(subclusters, "class", colours_class,
                           paste0(cell_type, " subclusters (", format(nrow(subclusters), big.mark = ","), ")")) +
    geom_text(data = cluster_positions, aes(label = cluster), size = 7 / .pt, family = "Arial", fontface = "bold") +
    theme(legend.position = "right", legend.key.size = unit(2.5, "mm")) + small_title
  ## one color per patient, no legend (24 colors cannot be told apart anyway)
  n_patients <- length(unique(subclusters$sample))
  patient_colours <- setNames(scales::hue_pal(l = 60)(n_patients)[order(rep(1:3, length.out = n_patients))],
                              sort(unique(subclusters$sample)))
  panel_patient <- umap_panel(subclusters, "sample", patient_colours, "Patient") + theme(legend.position = "none") + small_title +
    annotate("text", x = Inf, y = -Inf, label = paste0(n_patients, " patients,\none color each"), hjust = -0.1, vjust = 0,
             size = 7 / .pt, family = "Arial", lineheight = 0.9) +
    coord_cartesian(clip = "off")
  card <- top100_card(side_names, side_colours, dataset_top_genes(compartment, side_names[1], recurrence_column),
                      dataset_top_genes(compartment, side_names[2], recurrence_column))
  de_label <- paste0("DE: usable\n", side_names[1], " vs\n", side_names[2])
  add_umap_arrows(panel_all, all_cells) + arrow_with_text("Subclustering") + (panel_call / panel_patient) + arrow_with_text(de_label) + card +
    plot_layout(widths = c(53, 18, 43, 20, 39))
}
## fig3a / fig4a strip: small subcluster umaps of other datasets, colored by call (all of them are on supp S2 / S3)
other_datasets_strip <- function(compartment, unit_keys, supp_figure) {
  colours_class <- if (compartment == "Epi") col_epi_class else col_caf_class
  strip_plots <- lapply(unit_keys, function(unit_key) {
    umap_panel(read_subclusters(unit_key, compartment), "class", colours_class, umap_units$name[umap_units$key == unit_key], raster_dpi = 600) +
      theme(legend.position = "none", plot.title = element_text(size = 7, hjust = 0.5, margin = margin(b = 0.5)),
            plot.margin = margin(1, 1.5, 1, 1.5, "mm"))              ## 1.5 mm on each side, so neighbours do not touch
  })
  wrap_plots(strip_plots, nrow = 1) +
    plot_annotation(caption = paste0("Same calls in other datasets (all in ", supp_figure, ")"),
                    theme = theme(plot.caption = element_text(size = 7, hjust = 0, family = "Arial")))
}
## the largest datasets by subcluster cells, among the given ones
largest_units <- function(compartment, candidate_keys, n_units) {
  n_cells <- sapply(candidate_keys, function(unit_key) nrow(read_subclusters(unit_key, compartment)))
  names(sort(n_cells, decreasing = TRUE))[1:n_units]
}

# GOAL: supplementary figures with umaps (S1-S3) + the recurrence heatmaps of both lists (S4)
## S1: round-1 umap of every dataset (cell types) + one umap of all datasets (umap_00_merged.R)
## S2: epithelial subclusters of every dataset (call); S3: CAF subclusters of every dataset (call); both + one umap of those cells
## S4: recurrence heatmaps of both lists (from fig3.R and fig4.R)


# Step 1: setup
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_figure_style.R")
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_umap_helpers.R")
library(patchwork)
dir.create(paste0(fig_dir, "supp"), showWarnings = FALSE)
tag_theme <- theme(plot.tag = element_text(size = 8, face = "bold", family = "Arial"))
## one page = 4 x 4 umaps (fig1b order), the legend in the first free slot, umap arrows on the first panel
umap_page <- function(plots, first_cells, legend_columns) {
  plots[[1]] <- add_umap_arrows(plots[[1]], first_cells)
  wrap_plots(c(plots, list(guide_area())), ncol = 4) + plot_layout(guides = "collect") &
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1), ncol = legend_columns, title.position = "top"))
}
cell_count <- function(cells) format(nrow(cells), big.mark = ",")
## dataset colors, used only on the merged umap (Tableau 20; Hwang T and U one hue, as one study)
col_dataset <- c("UNC-sc" = "#E15759", "Hwang T*" = "#4E79A7", "Hwang U*" = "#A0CBE8", Lin = "#F28E2B", Peng = "#59A14F",
                 Zhang = "#B07AA1", Zhou = "#F1CE63", Werba = "#499894", Elyada = "#FF9D9A", Steele = "#9D7660", Lee = "#8CD17D",
                 Moncada = "#D37295", "Chan-Seng-Yue" = "#86BCB6", Leem = "#B6992D", Grunwald = "#FFBE7D")
## b-d under the 4 x 4 umaps: the same cells in one umap (umap_00_merged.R), colored as in a, by dataset, and without batch correction
## many cells: smaller points (raster, so they do not vanish), or the biggest datasets cover the rest
merged_row <- function(merged_cells, colour_column, colours) {
  merged_cells$dataset <- factor(umap_units$name[match(merged_cells$unit, umap_units$key)], levels = umap_units$name)
  dataset_colours <- col_dataset[levels(droplevels(merged_cells$dataset))]
  harmony_cells <- transform(merged_cells, u1 = harmony_u1, u2 = harmony_u2)
  uncorrected_cells <- transform(merged_cells, u1 = raw_u1, u2 = raw_u2)
  wrap_plots(
    umap_panel(harmony_cells, colour_column, colours, paste0("All datasets (", cell_count(merged_cells), ")"), raster_dpi = 600, point_size = 0.1) +
      labs(tag = "b") + theme(legend.position = "none"),
    umap_panel(harmony_cells, "dataset", dataset_colours, "All datasets, by dataset", "Dataset", raster_dpi = 600, point_size = 0.1) + labs(tag = "c"),
    umap_panel(uncorrected_cells, "dataset", dataset_colours, "No batch correction", "Dataset", raster_dpi = 600, point_size = 0.1) + labs(tag = "d"),
    guide_area(), ncol = 4) + plot_layout(guides = "collect") &
    guides(colour = guide_legend(override.aes = list(size = 2, alpha = 1), ncol = 2, title.position = "top"))
}
## every supp page in A4 proportion like the main figures: the figure at the top, blank below
a4_height <- 183 * 297 / 210
on_a4 <- function(page_plot, figure_height) {
  page_plot + plot_annotation(theme = theme(plot.margin = margin(5.5, 5.5, 5.5 + (a4_height - figure_height) / 25.4 * 72.27, 5.5)))
}


# Step 2: S1 (a: round 1, every dataset, cell types; b-d: all datasets in one umap)
round1_plots <- list()
for (unit_key in umap_units$key) {
  cells <- read_round1(unit_key)
  if (unit_key == umap_units$key[1]) first_cells <- cells
  round1_plots[[unit_key]] <- umap_panel(cells, "type", col_celltype, paste0(umap_units$name[umap_units$key == unit_key], " (", cell_count(cells), ")"),
                                         "Cell type", raster_dpi = 600)
}
round1_plots[[1]] <- round1_plots[[1]] + labs(tag = "a")
supp_round1 <- umap_page(round1_plots, first_cells, 2)
length(round1_plots)
## merged cells keep their round-1 labels (not re-clustered); same label -> cell type mapping as a
merged_cells <- read_umap("merged_umap_coords.csv.gz")
merged_cells$type <- unname(type_of[merged_cells$label])
merged_cells$type[is.na(merged_cells$type)] <- "Other"
merged_cells$type <- factor(merged_cells$type, levels = names(col_celltype))
table(merged_cells$unit)
supp_s1 <- wrap_plots(supp_round1, merged_row(merged_cells, "type", col_celltype), ncol = 1, heights = c(4, 1)) & tag_theme
save_panel(on_a4(supp_s1, 250), "supp", "S1_round1_umap", 183, a4_height)


# Step 3: S2 and S3 (a: subclusters of every dataset, colored by call; b-d: the same cells in one umap)
for (compartment in c("Epi", "Fib")) {
  subcluster_plots <- list()
  calls <- list()
  for (unit_key in umap_units$key) {
    cells <- read_subclusters(unit_key, compartment)
    if (is.null(cells)) next                              ## Grunwald has no Epi, Moncada no Fib
    if (length(subcluster_plots) == 0) first_cells <- cells
    colours_class <- if (compartment == "Epi") col_epi_class else col_caf_class
    legend_name <- if (compartment == "Epi") "Epithelial subcluster call" else "CAF subcluster call"
    subcluster_plots[[unit_key]] <- umap_panel(cells, "class", colours_class, paste0(umap_units$name[umap_units$key == unit_key], " (", cell_count(cells), ")"),
                                               legend_name, raster_dpi = 600)
    calls[[unit_key]] <- data.frame(cell = paste0(unit_key, "_", cells$cell), class = as.character(cells$class))   ## same cell names as umap_00_merged.R
  }
  subcluster_plots[[1]] <- subcluster_plots[[1]] + labs(tag = "a")
  print(c(compartment, length(subcluster_plots)))
  ## merged cells keep their own dataset's call (not re-clustered)
  merged_cells <- read_umap(paste0("merged_umap_coords_", compartment, ".csv.gz"))
  merged_calls <- do.call(rbind, calls)
  merged_cells$class <- factor(merged_calls$class[match(merged_cells$cell, merged_calls$cell)], levels = names(colours_class))
  merged_cells <- merged_cells[order(merged_cells$class == "Not usable", decreasing = TRUE), ]   ## grey cells drawn first, as in a
  print(table(merged_cells$class, useNA = "ifany"))
  supp_page <- wrap_plots(umap_page(subcluster_plots, first_cells, 1), merged_row(merged_cells, "class", colours_class), ncol = 1, heights = c(4, 1)) & tag_theme
  page_name <- if (compartment == "Epi") "S2_epithelial_umap" else "S3_caf_umap"
  save_panel(on_a4(supp_page, 250), "supp", page_name, 183, a4_height)
}


# Step 4: S4, the last supp figure: the two recurrence heatmaps that left fig3 and fig4 (tumor list on top, as in the paper order)
recurrence_tumor <- readRDS(paste0(fig_dir, "fig3/panel_recurrence.rds"))
recurrence_caf <- readRDS(paste0(fig_dir, "fig4/panel_recurrence.rds"))
supp_recurrence <- wrap_elements(full = recurrence_tumor) / wrap_elements(full = recurrence_caf) +
  plot_layout(heights = c(115, 95)) + plot_annotation(tag_levels = "a") & tag_theme
save_panel(on_a4(supp_recurrence, 212), "supp", "S4_recurrence", 183, a4_height)


# Step 5: check fonts (same lines as 00_figure_style.R Step 6)
for (page_name in c("S1_round1_umap", "S2_epithelial_umap", "S3_caf_umap", "S4_recurrence")) {
  svg_lines <- readLines(paste0(fig_dir, "supp/supp", page_name, ".svg"))
  print(page_name)
  print(table(unlist(regmatches(svg_lines, gregexpr("font-family: [^;]*", svg_lines)))))
  print(table(unlist(regmatches(svg_lines, gregexpr("font-size: [^;]*", svg_lines)))))
}
list.files(paste0(fig_dir, "supp"))

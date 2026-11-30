# GOAL: Figure 1 (schematic; data eda/intro; canonical markers)
## panel a: flowchart (made in ppt, figures/fig1/fig1a_flowchart.pdf)
## panel b: cell type composition of each dataset
## panel c: canonical marker dot plot across datasets

# Step 1: load the style and the tables of all units
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_figure_style.R")
library(patchwork)
ext <- paste0(fig_dir, "fig1/extract/")
counts  <- data.frame()
markers <- data.frame()
for (f in list.files(ext, pattern = "_counts.csv$", full.names = TRUE)) {
  counts <- rbind(counts, read.csv(f))
}
for (f in list.files(ext, pattern = "_markers.csv$", full.names = TRUE)) {
  markers <- rbind(markers, read.csv(f))
}
dim(counts)
dim(markers)
table(counts$unit)


# Step 2: data prep; label -> cell type (only spelling merged; one-dataset labels go to Other)
## Delta (CSY only) and CMP (Peng only; expresses endocrine genes, not myeloid) -> Other
type_of <- c(Epithelial = "Epithelial", Epithelial_cells = "Epithelial", Acinar = "Acinar", Gamma = "Endocrine",
             CAF = "CAF", CAFs = "CAF", Fibroblast = "CAF", Fibroblasts = "CAF",
             Endothelial = "Endothelial", Endothelial_cells = "Endothelial", Schwann = "Schwann",
             T_cell = "T", T_cells = "T", NK_cell = "NK", B_cell = "B",
             Macrophage = "Macrophage", Monocyte = "Monocyte", Neutrophil = "Neutrophil", Neutrophils = "Neutrophil",
             Mast = "Mast")
counts$type <- type_of[counts$label]
counts$type[is.na(counts$type)] <- "Other"
markers$type <- type_of[markers$label]
markers$type[is.na(markers$type)] <- "Other"
table(counts$label[counts$type == "Other"])
tapply(counts$n_cells, counts$type, sum)


# Step 3: panel b: cell type composition (stacked bars)
## cell count --> percentage
comp  <- aggregate(n_cells ~ unit + type, data = counts, FUN = sum)
total <- aggregate(n_cells ~ unit, data = counts, FUN = sum)
comp$share <- comp$n_cells / total$n_cells[match(comp$unit, total$unit)]
comp$type  <- factor(comp$type, levels = rev(names(col_celltype)))     # Epithelial at the bottom of each bar
## ds list, ordered by CAF share (Hwang pair kept together), the 3 enriched datasets last; enrichment kept in the legend text, not drawn
ds_order <- c("UNC-sc", "Hwang_treated", "Hwang_untreated", "Lin", "Peng", "Zhang", "Zhou", "Werba", "Elyada", "Steele",
              "Lee", "Moncada", "CSY", "Leem", "Grunwald")
ds_name  <- c("UNC-sc", "Hwang T*", "Hwang U*", "Lin", "Peng", "Zhang", "Zhou", "Werba", "Elyada", "Steele",
              "Lee", "Moncada", "Chan-Seng-Yue", "Leem", "Grunwald")
comp$name  <- factor(ds_name[match(comp$unit, ds_order)], levels = ds_name)
total$name <- factor(ds_name[match(total$unit, ds_order)], levels = ds_name)
panel_b <- ggplot(comp, aes(name, share, fill = type)) +
  geom_col(width = 0.8) +
  geom_text(data = total, aes(name, 1.02, label = paste0(round(n_cells / 1000), "k")), inherit.aes = FALSE,
            angle = 90, hjust = 0, size = 6 / .pt, family = "Arial") +
  scale_fill_manual(values = col_celltype, breaks = names(col_celltype), name = "Cell type", guide = guide_legend(ncol = 5)) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "50", "100"), expand = expansion(mult = c(0, 0.16))) +
  labs(x = NULL, y = "Cells (%)") +
  theme_atlas() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), axis.ticks.x = element_blank(),
        legend.position = "bottom", legend.justification = "left", legend.title.position = "top",
        legend.title = element_text(size = 7, face = "bold"), legend.margin = margin(0, 0, 0, 0))
total


# Step 4: panel c: canonical marker dot plot
## one marker per cell type (two for CAF): round-1 panel + PRSS1, CHGA (Peng 2019), TPSAB1 (Lee 2021), S100B
genes <- c(Epithelial = "EPCAM", Acinar = "PRSS1", Endocrine = "CHGA", CAF = "COL1A1", CAF = "PDGFRB",
           Endothelial = "PECAM1", Schwann = "S100B", T = "CD3D", NK = "NKG7", B = "CD79A",
           Macrophage = "CD68", Monocyte = "CD14", Neutrophil = "S100A8", Mast = "TPSAB1")
## per unit: cells pooled over labels of a type, then each gene z-scored across the types of that unit
m <- markers[markers$gene %in% genes & markers$type != "Other", ]
m$sum_expr <- m$mean_log1p_cp10k * m$n_cells
m$sum_pct  <- m$pct_expr * m$n_cells
per_unit <- aggregate(cbind(sum_expr, sum_pct, n_cells) ~ unit + type + gene, data = m, FUN = sum)
per_unit$expr <- per_unit$sum_expr / per_unit$n_cells
per_unit$pct  <- per_unit$sum_pct / per_unit$n_cells
per_unit$z <- NA
for (u in unique(per_unit$unit)) {
  for (g in genes) {
    k <- per_unit$unit == u & per_unit$gene == g
    if (sum(k) > 1) {
      per_unit$z[k] <- (per_unit$expr[k] - mean(per_unit$expr[k])) / sd(per_unit$expr[k])
    }
  }
}
## take average over units for each gene and cell type (each unit counts once)
dots <- aggregate(cbind(z, pct) ~ type + gene, data = per_unit, FUN = mean)
n_units <- aggregate(z ~ type, data = per_unit[per_unit$gene == "EPCAM", ], FUN = length)   # datasets with a z; Grunwald (CAF only) has none
dots$type <- factor(dots$type, levels = rev(intersect(names(col_celltype), dots$type)))
dots$gene <- factor(dots$gene, levels = unique(genes))
row_lab <- setNames(paste0(n_units$type, " (", n_units$z, ")"), n_units$type)
panel_c <- ggplot(dots, aes(gene, type)) +
  geom_point(aes(size = pct, colour = z)) +
  scale_size_area(max_size = 3, breaks = c(25, 50, 75), name = "Cells (%)") +
  scale_colour_gradient(low = "grey90", high = "#08306B", limits = c(-1, 3), oob = scales::squish,
                        labels = function(x) sub("-", "−", x), name = "Mean z") +
  scale_y_discrete(labels = row_lab) +
  labs(x = NULL, y = NULL) +
  theme_atlas() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
        legend.position = "right", legend.key.width = unit(2.5, "mm"))
n_units


# Step 5: put figures together for paper
## b + c in the right column (89 x 228 mm, same height as 1a)
heights_bc <- c(1, 1.05)
right <- wrap_elements(full = panel_b) / wrap_elements(full = panel_c) + plot_layout(heights = heights_bc)
save_panel(right, "fig1", "bc", 89, 228)
## source data: one csv per panel (figures/source_data/)
save_source(data.frame(dataset = comp$name, cell_type = comp$type, n_cells = comp$n_cells, share = comp$share), "fig1b", "composition")
save_source(data.frame(cell_type = dots$type, gene = dots$gene, mean_z = dots$z, mean_pct = dots$pct), "fig1c", "markers")
## a + (b + c) on one page with panel letters (c starts where b ends)
c_top_mm <- round(228 * heights_bc[1] / sum(heights_bc))
tex <- c("\\documentclass{article}",
         "\\usepackage[paperwidth=183mm,paperheight=258.81mm,margin=0mm]{geometry}",
         "\\usepackage{graphicx,tikz,fontspec}",
         "\\setmainfont{Liberation Sans}",
         "\\pagestyle{empty}",
         "\\begin{document}",
         "\\begin{tikzpicture}[remember picture,overlay]",
         "\\node[anchor=north west,inner sep=0] at (current page.north west) {\\includegraphics[width=89mm]{fig1a_flowchart.pdf}};",
         "\\node[anchor=north east,inner sep=0] at (current page.north east) {\\includegraphics[width=89mm]{fig1bc.pdf}};",
         "\\node[anchor=north west,inner sep=0,font=\\fontsize{8}{8}\\selectfont\\bfseries] at ([xshift=0mm]current page.north west) {a};",
         "\\node[anchor=north west,inner sep=0,font=\\fontsize{8}{8}\\selectfont\\bfseries] at ([xshift=94mm]current page.north west) {b};",
         paste0("\\node[anchor=north west,inner sep=0,font=\\fontsize{8}{8}\\selectfont\\bfseries] at ([xshift=94mm,yshift=-",
                c_top_mm, "mm]current page.north west) {c};"),
         "\\end{tikzpicture}",
         "\\end{document}")
writeLines(tex, paste0(fig_dir, "fig1/fig1.tex"))
system(paste0("cd ", fig_dir, "fig1 && xelatex -interaction=batchmode fig1.tex > /dev/null && xelatex -interaction=batchmode fig1.tex > /dev/null && rm fig1.aux fig1.log"))
system(paste0("pdfinfo ", fig_dir, "fig1/fig1.pdf | grep -E 'Pages|Page size'"))
system(paste0("pdffonts ", fig_dir, "fig1/fig1.pdf"))

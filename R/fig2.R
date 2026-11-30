# GOAL: fig2 (major figures used for clustering/annotations for unc-sc, which later was used in all datasets)
## panel a: 3 vs tuned 7 clusters (param tuning)
## panel b: four representative marker genes on umap
## panel c: concordance with decaf paper labels;
## panel d: relative score (how we annotate)
## panel e: marker genes per cluster (how we evaluate confident or not);

# Step 1: load the style and the tables
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_figure_style.R")
library(patchwork)
ext   <- paste0(fig_dir, "fig2/extract/")
calls <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/UNC-sc/figure/05_calls/"
caf_tuned     <- read.csv(paste0(ext, "caf_7clusters.csv"))
caf_default   <- read.csv(paste0(ext, "caf_3clusters.csv"))
paper_labels  <- read.csv(paste0(ext, "paper_labels.csv"))
gene_expr     <- read.csv(paste0(ext, "gene_expr.csv"), check.names = FALSE)
gene_spec     <- read.csv(paste0(ext, "gene_specificity.csv"))     # sort specificity that computed in fig2-extract
relscore      <- read.csv(paste0(calls, "12_CAF_call_by_relscore.csv"))
marker_counts <- read.csv(paste0(calls, "12_CAF_call_by_markers.csv"))
col_state <- c(col_caf, apCAF = "#8C6BB1", Perivascular = "#999999")     # apCAF / Perivascular as in 05
lists <- c("proCAF", "restCAF", "apCAF", "Perivascular")
dim(caf_tuned)
table(caf_tuned$cluster)
relscore[, c("cluster", "call", "margin")]


# Step 2: data prep; clusters; annotations; match or not
caf_tuned$call  <- relscore$call[match(caf_tuned$cluster, relscore$cluster)]
caf_tuned$paper <- paper_labels$paper[match(caf_tuned$cell, paper_labels$cell)]
caf_shared <- caf_tuned[!is.na(caf_tuned$paper), ]
paper_label_of <- setNames(marker_counts$DeCAF_label, marker_counts$cluster)   # each cluster's majority paper label (from 05)
caf_shared$same_cluster <- caf_shared$paper == paper_label_of[as.character(caf_shared$cluster)]
caf_shared$same_state   <- sub("-[0-9]$", "", caf_shared$paper) == caf_shared$call
n_shared       <- nrow(caf_shared)
n_same_cluster <- sum(caf_shared$same_cluster)
n_same_state   <- sum(caf_shared$same_state)
c(cells = n_shared, same_cluster = n_same_cluster, same_state = n_same_state)
round(100 * c(n_same_cluster, n_same_state) / n_shared, 1)
cluster_order <- c("1", "5", "0", "2", "6", "4", "3")                       # clusters grouped by call
row_labels <- paste(cluster_order, relscore$call[match(cluster_order, relscore$cluster)])
row_labels


# Step 3: shared stuff for the panels (umap look + arrows; call groups + brackets)
## umap look: no axes, small UMAP 1 / UMAP 2 arrows bottom-left (all umaps here share one embedding)
umap_theme <- theme_atlas() + theme(axis.text = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
                                    axis.title = element_blank(), plot.title = element_text(hjust = 0.5), aspect.ratio = 1.1)
u1_range <- range(caf_tuned$u1)
u2_range <- range(caf_tuned$u2)
arrow_x  <- u1_range[1] - 0.02 * diff(u1_range)
arrow_y  <- u2_range[1] - 0.02 * diff(u2_range)
add_umap_arrows <- function(umap_plot) {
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
## call groups: c and d split rows by call with a small white gap; one coloured bracket per group on the left
call_of_row <- function(row) factor(sub("^[0-9]+ ", "", row), levels = lists)
group_theme <- theme(strip.text.y = element_blank(), panel.spacing.y = unit(1.2, "mm"))
call_groups <- data.frame(call = factor(lists, levels = lists), n_clusters = as.vector(table(relscore$call)[lists]))
call_groups
bracket_rows <- data.frame(row = factor(row_labels, levels = rev(row_labels)))
bracket_rows$call <- call_of_row(row_labels)
bracket_strip <- ggplot(bracket_rows) +
  geom_blank(aes(x = 1, y = row)) +
  geom_segment(data = call_groups, aes(x = 1, xend = 1, y = 0.6, yend = n_clusters + 0.4, colour = call), linewidth = lw(0.75)) +
  geom_segment(data = call_groups, aes(x = 1, xend = 1.25, y = 0.6, yend = 0.6, colour = call), linewidth = lw(0.75)) +
  geom_segment(data = call_groups, aes(x = 1, xend = 1.25, y = n_clusters + 0.4, yend = n_clusters + 0.4, colour = call), linewidth = lw(0.75)) +
  geom_text(data = call_groups, aes(x = 0.85, y = (n_clusters + 1) / 2, label = call, colour = call), hjust = 1, size = 7 / .pt, family = "Arial") +
  facet_grid(call ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = col_state, guide = "none") +
  scale_x_continuous(limits = c(-4.2, 1.3), expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(y = "Cluster") +
  theme_void() + group_theme +
  theme(axis.title.y = element_text(angle = 90, size = 7, family = "Arial", margin = margin(r = 1)))


# Step 4: panel a: 3 vs tuned 7 clusters (param tuning)
label_pos_default <- aggregate(cbind(u1, u2) ~ cluster, data = caf_default, FUN = median)
label_pos_tuned   <- aggregate(cbind(u1, u2) ~ cluster, data = caf_tuned, FUN = median)
## points 0.5: smaller ones almost vanish in the svg
umap_default <- ggplot(caf_default, aes(u1, u2)) +
  geom_point(aes(colour = factor(cluster)), size = 0.5, stroke = 0) +
  geom_text(data = label_pos_default, aes(label = cluster), size = 7 / .pt, family = "Arial", fontface = "bold") +
  scale_colour_manual(values = c("grey35", "grey60", "grey80"), guide = "none") +
  labs(title = "Default (3 clusters)") +
  umap_theme
umap_tuned <- ggplot(caf_tuned, aes(u1, u2)) +
  geom_point(aes(colour = call), size = 0.5, stroke = 0) +
  geom_text(data = label_pos_tuned, aes(label = cluster), size = 7 / .pt, family = "Arial", fontface = "bold") +
  scale_colour_manual(values = col_state, breaks = names(col_state), name = NULL,
                      guide = guide_legend(override.aes = list(size = 1.5), ncol = 2)) +
  labs(title = "k = √n, res. 0.2 (7 clusters)") +
  umap_theme
panel_clusters <- add_umap_arrows(umap_default) + umap_tuned + plot_layout(guides = "collect") & theme(legend.position = "bottom")
label_pos_tuned


# Step 5: panel b: four representative marker genes on umap
## we want the most specific gene of each list to be used as demo here
genes_shown <- c()
for (list_name in lists) {
  genes_shown[list_name] <- gene_spec$gene[gene_spec$list == list_name][1]
}
gene_spec[gene_spec$gene %in% genes_shown, ]
gene_plots <- list()
for (list_name in lists) {
  gene <- genes_shown[[list_name]]
  plot_data <- data.frame(u1 = caf_tuned$u1, u2 = caf_tuned$u2, expression = gene_expr[[gene]][match(caf_tuned$cell, gene_expr$cell)])
  plot_data <- plot_data[order(plot_data$expression), ]                 # expressing cells drawn on top
  gene_plots[[list_name]] <- ggplot(plot_data, aes(u1, u2, colour = expression)) +
    geom_point(size = 0.5, stroke = 0) +
    scale_colour_gradient(low = "grey88", high = "#08306B", guide = "none") +
    labs(title = paste0(gene, " (", list_name, " list)")) +
    umap_theme +
    theme(plot.title = element_text(face = "italic", hjust = 0.5), aspect.ratio = NULL)
}
gene_plots[[1]] <- add_umap_arrows(gene_plots[[1]])
panel_genes <- wrap_plots(gene_plots, ncol = 2)
genes_shown


# Step 6: panel c: concordance with decaf paper labels;
concord <- as.data.frame(table(cluster = caf_shared$cluster, paper = caf_shared$paper))
names(concord)[names(concord) == "Freq"] <- "n_cells"
concord$pct <- 100 * concord$n_cells / ave(concord$n_cells, concord$cluster, FUN = sum)
concord$row <- factor(paste(concord$cluster, relscore$call[match(concord$cluster, relscore$cluster)]), levels = rev(row_labels))
concord$paper <- factor(concord$paper, levels = paper_label_of[cluster_order])
title_concord <- paste0(format(n_same_cluster, big.mark = ","), " / ", format(n_shared, big.mark = ","),
                        " cells in the same cluster (", sprintf("%.1f", 100 * n_same_cluster / n_shared), "%)")
panel_concordance <- ggplot(concord, aes(paper, row, fill = pct)) +
  geom_tile(colour = "white", linewidth = lw(0.5)) +
  geom_text(aes(label = ifelse(n_cells > 0, format(n_cells, big.mark = ","), ""), colour = pct > 50), size = 6 / .pt, family = "Arial") +
  scale_fill_gradient(low = "grey95", high = "#08306B", limits = c(0, 100), name = "Cells (%)") +
  scale_colour_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
  scale_y_discrete(labels = function(x) sub(" .*", "", x), expand = c(0, 0)) +
  facet_grid(call_of_row(row) ~ ., scales = "free_y", space = "free_y") +
  labs(x = "DeCAF paper label", y = NULL, title = title_concord) +
  theme_atlas() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.width = unit(2.5, "mm")) +
  group_theme
dim(concord)
title_concord


# Step 7: panel d: relative score (how we annotate)
relscore_long <- data.frame()
for (list_name in lists) {
  relscore_long <- rbind(relscore_long, data.frame(cluster = as.character(relscore$cluster), list = list_name,
                                                   rel_score = relscore[[paste0("rel_", list_name)]]))
}
relscore_long$row <- factor(paste(relscore_long$cluster, relscore$call[match(relscore_long$cluster, relscore$cluster)]),
                            levels = rev(row_labels))
relscore_long$list <- factor(relscore_long$list, levels = lists)
relscore_long$is_call <- relscore_long$rel_score == ave(relscore_long$rel_score, relscore_long$cluster, FUN = max)
panel_relscore <- ggplot(relscore_long, aes(list, row, fill = rel_score)) +
  geom_tile(colour = "white", linewidth = lw(0.5)) +
  geom_tile(data = relscore_long[relscore_long$is_call, ], fill = NA, colour = "black", linewidth = lw(0.75)) +
  geom_text(aes(label = sub("-", "−", sprintf("%.2f", rel_score))), size = 6 / .pt, family = "Arial") +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-0.6, 0.6),
                       labels = function(x) sub("-", "−", x), name = "Relative\nscore") +
  scale_y_discrete(labels = function(x) sub(" .*", "", x), expand = c(0, 0)) +
  facet_grid(call_of_row(row) ~ ., scales = "free_y", space = "free_y") +
  labs(x = "SCISSORS top 25 list", y = NULL) +
  theme_atlas() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), axis.line = element_blank(), axis.ticks = element_blank(),
        legend.key.width = unit(2.5, "mm")) +
  group_theme
relscore_long[relscore_long$is_call, c("cluster", "list", "rel_score")]


# Step 8: panel e: marker genes per cluster (how we evaluate confident or not);
marker_long <- data.frame()
for (list_name in lists) {
  marker_long <- rbind(marker_long, data.frame(cluster = as.character(marker_counts$cluster), list = list_name,
                                               n_markers = marker_counts[[list_name]], call = marker_counts$call))
}
marker_long$cluster <- factor(marker_long$cluster, levels = cluster_order)
marker_long$list    <- factor(marker_long$list, levels = lists)
marker_long$call    <- factor(marker_long$call, levels = lists)
marker_long$is_call <- marker_long$list == marker_long$call
## coloured bracket over each call group (same idea as the brackets of c and d)
bracket_y   <- 1.25 * max(marker_long$n_markers)
bracket_tip <- 0.04 * max(marker_long$n_markers)
call_groups$colour <- col_state[as.character(call_groups$call)]
panel_marker_counts <- ggplot(marker_long, aes(cluster, n_markers, fill = list, group = list)) +
  geom_col(aes(colour = is_call), position = position_dodge(width = 0.85), width = 0.8, linewidth = lw(0.5)) +
  geom_text(aes(label = ifelse(n_markers > 0, n_markers, "")), position = position_dodge(width = 0.85),
            vjust = -0.4, size = 6 / .pt, family = "Arial") +
  geom_segment(data = call_groups, aes(x = 0.6, xend = n_clusters + 0.4, y = bracket_y, yend = bracket_y, colour = I(colour)),
               linewidth = lw(0.75), inherit.aes = FALSE) +
  geom_segment(data = call_groups, aes(x = 0.6, xend = 0.6, y = bracket_y, yend = bracket_y - bracket_tip, colour = I(colour)),
               linewidth = lw(0.75), inherit.aes = FALSE) +
  geom_segment(data = call_groups, aes(x = n_clusters + 0.4, xend = n_clusters + 0.4, y = bracket_y, yend = bracket_y - bracket_tip,
                                       colour = I(colour)), linewidth = lw(0.75), inherit.aes = FALSE) +
  geom_text(data = call_groups, aes(x = (n_clusters + 1) / 2, y = bracket_y + bracket_tip, label = call, colour = I(colour)),
            vjust = 0, size = 7 / .pt, family = "Arial", inherit.aes = FALSE) +
  facet_grid(~ call, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = col_state, name = "Top 25 list") +
  scale_colour_manual(values = c(`FALSE` = NA, `TRUE` = "black"), guide = "none") +
  scale_y_continuous(breaks = c(0, 5, 10, 15, 20), expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Our cluster (grouped by call)", y = "Cluster markers in the list") +
  theme_atlas() +
  theme(legend.key.size = unit(2.5, "mm"), strip.text.x = element_blank())
marker_long[marker_long$is_call, c("cluster", "list", "n_markers")]


# Step 9: put together everything!
## c and d share the rows, so they sit side by side behind one bracket
top_row     <- wrap_elements(full = panel_clusters) + wrap_elements(full = panel_genes) + plot_layout(widths = c(1.25, 1))
heatmap_row <- bracket_strip + panel_concordance + panel_relscore + plot_layout(widths = c(0.3, 1, 0.62))
page <- top_row / heatmap_row / panel_marker_counts +
  plot_layout(heights = c(0.9, 0.85, 0.6)) +
  plot_annotation(tag_levels = list(c("a", "b", "c", "", "d", "e"))) &   # tag c on the bracket, so a, c, e line up on the left
  theme(plot.tag = element_text(size = 8, face = "bold", family = "Arial"))
## page in A4 proportion: the figure stays 210 mm at the top, blank below
a4_height <- 183 * 297 / 210
page <- page + plot_annotation(theme = theme(plot.margin = margin(5.5, 5.5, 5.5 + (a4_height - 210) / 25.4 * 72.27, 5.5)))
save_panel(page, "fig2", "", 183, a4_height)
## source data: one csv per panel (figures/source_data/)
umap_cells <- data.frame(cell = caf_tuned$cell, umap_1 = caf_tuned$u1, umap_2 = caf_tuned$u2,
                         cluster_default = caf_default$cluster[match(caf_tuned$cell, caf_default$cell)],
                         cluster_tuned = caf_tuned$cluster, call = caf_tuned$call)
save_source(umap_cells, "fig2a", "umap")
gene_cells <- data.frame(cell = caf_tuned$cell, umap_1 = caf_tuned$u1, umap_2 = caf_tuned$u2,
                         gene_expr[match(caf_tuned$cell, gene_expr$cell), genes_shown], check.names = FALSE)   # one column per gene
save_source(gene_cells, "fig2b", "genes")
save_source(data.frame(cluster = concord$cluster, decaf_label = concord$paper, n_cells = concord$n_cells, pct = concord$pct), "fig2c", "concordance")
save_source(relscore_long[, c("cluster", "list", "rel_score", "is_call")], "fig2d", "relscore")
save_source(marker_long[, c("cluster", "list", "n_markers", "call", "is_call")], "fig2e", "markercounts")
system(paste0("pdffonts ", fig_dir, "fig2/fig2.pdf"))

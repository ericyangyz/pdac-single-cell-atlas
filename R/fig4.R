# GOAL: fig4 (CAF subtypes across datasets, LOO concordance; top 25 + 25 go to the last supp figure), same layout as fig3
## panel a: umap row: Peng all cells -> CAF subclusters (call) -> patient, + small umaps of 6 other datasets
## panel b: barplot - CAF cell share in each dataset
## recurrence heatmap - top 25 + 25 exp across datasets (rank); last supp figure
## LOO panel - 2 LOO tests - 1) gene share; 2) separation; panel c


# Step 1: setup; plot 4a (umap row: Peng all cells -> CAF subclusters -> patient)
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_figure_style.R")
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_umap_helpers.R")
library(patchwork)
base <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
dir.create(paste0(fig_dir, "fig4"), showWarnings = FALSE)
panel_umap <- subcluster_row("Peng", "Fib")
cairo_pdf(paste0(fig_dir, "fig4/preview_a_umap.pdf"), width = 183 / 25.4, height = 66 / 25.4, family = "Arial")
print(panel_umap)
dev.off()
## a strip of other datasets under the row: the 6 largest of the datasets that built the list (Peng is in the row)
list_units_but_peng <- c("UNC-sc", "Werba", "CSY", "Zhang", "Zhou", "Leem", "Lin", "Steele", "Elyada", "Hwang_untreated")
strip_units <- largest_units("Fib", list_units_but_peng, 6)
panel_umap_strip <- other_datasets_strip("Fib", strip_units, "Supplementary Fig. 3")
strip_units


# Step 2: load the 14 CAF units, plot 4b (CAF cells per call)
## data - load their pro/rest, whether used for master
units <- data.frame(
  dir  = c("UNC-sc", "Peng/PDAC", "Werba", "Chan-seng-yue/resectable", "Zhang/primary", "Zhou", "Leem", "Lin/PDAC_subset",
           "Steele/PDAC_subset", "Elyada", "Hwang/untreated", "Grunwald", "Lee/PDAC", "Hwang/treated"),
  col  = c("UNC-sc", "Peng", "Werba", "CSY_resectable", "Zhang_primary", "Zhou", "Leem", "Lin",
           "Steele", "Elyada", "Hwang_untreated", NA, NA, NA),                       # column in the recurrence table; NA = not in the list
  name = c("UNC-sc", "Peng", "Werba", "Chan-Seng-Yue", "Zhang", "Zhou", "Leem", "Lin",
           "Steele", "Elyada", "Hwang U*", "Grunwald\u2020", "Lee\u2020", "Hwang T*\u2020"))   # * snRNA; dagger = not in the list
caf_clusters <- data.frame()
for (unit_dir in units$dir) {
  calls <- read.csv(paste0(base, "data_scRNAseq/", unit_dir, "/figure/05_calls/12_CAF_call_by_relscore.csv"))
  calls$use <- calls$call %in% c("proCAF", "restCAF") & calls$call == calls$call_markers & calls$confident_markers   # same rule as 06_proCAF_DE.R
  calls$class <- ifelse(calls$use, calls$call, "Not usable")
  caf_clusters <- rbind(caf_clusters, data.frame(dir = unit_dir, class = calls$class, n_cells = calls$n_cells))
}

## prepare used/un-used counts for 4a
class_counts <- aggregate(n_cells ~ dir + class, data = caf_clusters, FUN = sum)
caf_total <- aggregate(n_cells ~ dir, data = caf_clusters, FUN = sum)
class_counts$share <- class_counts$n_cells / caf_total$n_cells[match(class_counts$dir, caf_total$dir)]
pro_rows <- class_counts[class_counts$class == "proCAF", ]
units$pro <- pro_rows$share[match(units$dir, pro_rows$dir)]
units$pro[is.na(units$pro)] <- 0                       # pro has 1 less data (Lee)
units <- units[order(is.na(units$col), -units$pro), ]               # list datasets by proCAF share, then the 3 held out
class_counts$name <- factor(units$name[match(class_counts$dir, units$dir)], levels = units$name)
caf_total$name <- factor(units$name[match(caf_total$dir, units$dir)], levels = units$name)
class_counts$class <- factor(class_counts$class, levels = c("Not usable", "restCAF", "proCAF"))   # proCAF at the bottom of each bar
col_panel_a <- c(col_caf, `Not usable` = col_celltype[["Other"]])

## plot panel a
panel_a <- ggplot(class_counts, aes(name, share, fill = class)) +
  geom_col(width = 0.8) +
  geom_text(data = caf_total, aes(name, 1.02, label = ifelse(n_cells >= 1000, paste0(round(n_cells / 1000), "k"), n_cells)),
            inherit.aes = FALSE, angle = 90, hjust = 0, size = 7 / .pt, family = "Arial") +
  scale_fill_manual(values = col_panel_a, breaks = names(col_panel_a), name = NULL) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "50", "100"), expand = expansion(mult = c(0, 0.17))) +
  labs(x = NULL, y = "CAF cells (%)") +
  theme_atlas() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), legend.position = "top", legend.justification = "left")
cairo_pdf(paste0(fig_dir, "fig4/preview_a.pdf"), width = 70 / 25.4, height = 62 / 25.4, family = "Arial")
print(panel_a)
dev.off()
dim(class_counts)
units[, c("name", "pro")]
table(class_counts$class)  # total data used; 


# Step 3: plot the recurrence panel (last supp figure) (master list gene - their ranks across the 11 datasets used to build master)
## gather info about what these genes are & appearance in each data & recurrence count
recurrence <- read.csv(paste0(base, "combined_analysis/output/CAF/01_master_list_curation/01_master_list_curation_minpct0.2/",
                              "recurrence_counts_core+UNC-sc+Elyada.csv"), check.names = FALSE)
top25_genes <- rbind(head(recurrence[recurrence$cluster == "proCAF", ], 25),
                     head(recurrence[recurrence$cluster == "restCAF", ], 25))
top25_genes$side <- top25_genes$cluster   # same column name as in rank_grid, so both plots facet by side
scissors_lists <- readRDS(paste0(base, "tool/gene_lists/VAM_Scissors_Allmarkers_Top25_combined.Rds"))
scissors_genes <- c(scissors_lists[["SCISSORS-CAFTop25-myCAF"]], scissors_lists[["SCISSORS-CAFTop25-iCAF"]])   # same as R/CAF/03 lines 16-17
renamed <- readRDS(paste0(base, "combined_analysis/output/CAF/01_master_list_curation/01_master_list_curation_minpct0.1/recurrence.rds"))$renamed
scissors_genes <- ifelse(scissors_genes %in% renamed$x, renamed$Suggested.Symbol[match(scissors_genes, renamed$x)], scissors_genes)   # WISP2 -> CCN5, as in 03
top25_genes$in_scissors <- top25_genes$gene %in% scissors_genes # also wanted to report overlapping genes with scissors T25

## make a grid dataframe that can be more easily translated into plot
list_units <- units[!is.na(units$col), ]
rank_grid <- data.frame()
for (unit_row in 1:nrow(list_units)) {
  rank_grid <- rbind(rank_grid, data.frame(side = top25_genes$side, gene = top25_genes$gene, name = list_units$name[unit_row],
                                           rank = top25_genes[[list_units$col[unit_row]]]))
}
rank_grid$gene <- factor(rank_grid$gene, levels = top25_genes$gene)
rank_grid$name <- factor(rank_grid$name, levels = c("In SCISSORS top 25", rev(list_units$name)))   # first level = bottom row
top25_genes$gene <- factor(top25_genes$gene, levels = top25_genes$gene)

## plot panel b
bars_n_datasets <- ggplot(top25_genes, aes(gene, n_datasets, fill = side)) +
  geom_col(width = 0.75) +
  facet_grid(~ side, scales = "free_x", space = "free_x", labeller = as_labeller(function(x) paste0(x, " (top 25)"))) +
  scale_fill_manual(values = col_caf, guide = "none") +
  scale_y_continuous(limits = c(0, 11), breaks = c(0, 5, 10), expand = c(0, 0)) +
  labs(x = NULL, y = "Datasets") +
  theme_atlas() +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line.x = element_blank(),
        strip.text = element_text(face = "plain"))

rank_tiles <- ggplot(rank_grid, aes(gene, name)) +
  geom_tile(aes(fill = side, alpha = rank), colour = "grey85", linewidth = lw(0.25)) +
  geom_point(data = top25_genes[top25_genes$in_scissors, ], aes(gene, "In SCISSORS top 25"), size = 0.9) +
  facet_grid(~ side, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = col_caf, guide = "none") +
  scale_alpha_continuous(range = c(1, 0.2), limits = c(1, 100), na.value = 0, guide = "none") +
  scale_y_discrete(drop = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_atlas() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, face = "italic"),
        axis.line = element_blank(), axis.ticks = element_blank(), strip.text = element_blank())

legend_grid <- expand.grid(rank = 1:100, side = c("restCAF", "proCAF"))
rank_legend <- ggplot(legend_grid, aes(rank, side)) +
  geom_tile(aes(fill = side, alpha = rank), height = 0.75) +
  scale_fill_manual(values = col_caf, guide = "none") +
  scale_alpha_continuous(range = c(1, 0.2), limits = c(1, 100), guide = "none") +
  scale_x_continuous(breaks = c(1, 50, 100), expand = c(0, 0)) +
  labs(x = "Rank in dataset's top 100", y = NULL) +
  theme_atlas() +
  theme(axis.line = element_blank(), axis.ticks.y = element_blank(), plot.margin = margin(6, 5.5, 5.5, 5.5))   # a bit more room above

panel_b <- bars_n_datasets / rank_tiles / (plot_spacer() + rank_legend + plot_spacer() + plot_layout(widths = c(0.95, 1, 1.35))) +
  plot_layout(heights = c(1, 4.1, 0.6))
cairo_pdf(paste0(fig_dir, "fig4/preview_b.pdf"), width = 183 / 25.4, height = 95 / 25.4, family = "Arial")
print(panel_b)
dev.off()
dim(rank_grid)
table(top25_genes$side, top25_genes$in_scissors)
table(rank_grid$name[!is.na(rank_grid$rank)], rank_grid$side[!is.na(rank_grid$rank)])

# Step 4: plot the LOO panel (4c) (2 LOO tests - 1) gene share; 2) separation)
## similar to fig3 - but for pro/rest
loo_dir <- paste0(base, "combined_analysis/output/CAF/03_master_list_loo_test/03_master_list_loo_test_")
loo_values <- read.csv(paste0(loo_dir, "onesided/loo_by_dataset.csv"))
loo_values <- loo_values[loo_values$list %in% c("0.2", "v0") & loo_values$dataset != "Elyada", ]
loo_long <- rbind(data.frame(loo_values[, c("dataset", "list", "side")], metric = "Gene share", value = loo_values$own),
                  data.frame(loo_values[, c("dataset", "list", "side")], metric = "Separation", value = loo_values$sep))
loo_long <- loo_long[!is.na(loo_long$value), ]   # Lee has no proCAF cluster, so no separation
loo_long$list <- factor(ifelse(loo_long$list == "v0", "SCISSORS", "Master"), levels = c("Master", "SCISSORS"))
loo_long$color_group <- ifelse(loo_long$list == "Master", loo_long$side, "SCISSORS")   # side color for master, grey for SCISSORS

tests_onesided <- read.csv(paste0(loo_dir, "onesided/loo_paired_tests.csv"))
tests_twosided <- read.csv(paste0(loo_dir, "twosided/loo_paired_tests.csv"))
tests_onesided <- tests_onesided[tests_onesided$datasets == "no_elyada" & tests_onesided$list == 0.2, ]
tests_twosided <- tests_twosided[tests_twosided$datasets == "no_elyada" & tests_twosided$list == 0.2, ]
loo_tests <- data.frame(metric = ifelse(tests_onesided$metric == "lit_diff", "Gene share", "Separation"),
                        side = tests_onesided$side, n = tests_onesided$n, wins = tests_onesided$wins,
                        ties = tests_onesided$ties, mean_diff = tests_onesided$mean_diff,
                        p_onesided = tests_onesided$p_wilcox, p_twosided = tests_twosided$p_wilcox)   # both files have the same row order
facet_top <- aggregate(value ~ metric, data = loo_long, FUN = max)
loo_tests$y <- facet_top$value[match(loo_tests$metric, facet_top$metric)] + 0.06   # p line just above the highest point
loo_tests$label <- paste0("p = ", signif(loo_tests$p_onesided, 2))

## plot panel c
col_panel_c <- c(col_caf, SCISSORS = col_v0)
panel_c <- ggplot(loo_long, aes(list, value)) +
  geom_line(aes(group = dataset), colour = "grey80", linewidth = lw(0.25)) +
  geom_boxplot(aes(fill = color_group), width = 0.55, alpha = 0.3, colour = "grey20", linewidth = lw(0.4), outlier.shape = NA) +
  geom_point(aes(colour = color_group), size = 1.1) +
  geom_segment(data = loo_tests, aes(x = 1, xend = 2, y = y, yend = y), linewidth = lw(0.25), inherit.aes = FALSE) +
  geom_segment(data = loo_tests, aes(x = 1, xend = 1, y = y, yend = y - 0.04), linewidth = lw(0.25), inherit.aes = FALSE) +   # bracket tips
  geom_segment(data = loo_tests, aes(x = 2, xend = 2, y = y, yend = y - 0.04), linewidth = lw(0.25), inherit.aes = FALSE) +
  geom_text(data = loo_tests, aes(x = 1.5, y = y, label = label), vjust = -0.4, size = 7 / .pt, family = "Arial", inherit.aes = FALSE) +
  facet_grid(metric ~ side, scales = "free_y", switch = "y") +
  scale_fill_manual(values = col_panel_c, guide = "none") +
  scale_colour_manual(values = col_panel_c, guide = "none") +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1, style_negative = "minus"), expand = expansion(mult = c(0.06, 0.2))) +
  labs(x = NULL, y = NULL) +
  theme_atlas() +
  theme(strip.placement = "outside", strip.text.y.left = element_text(angle = 90, face = "plain"),
        legend.position = "top", legend.justification = "left")
cairo_pdf(paste0(fig_dir, "fig4/preview_c.pdf"), width = 100 / 25.4, height = 62 / 25.4, family = "Arial")
print(panel_c)
dev.off()
table(loo_long$metric, loo_long$side) / 2
loo_tests


# Step 5: put everything together!
## variable names keep the first layout's letters: panel_a = calls (b), panel_b = recurrence (last supp figure), panel_c = LOO (c)
## same layout as fig3: a umap row + strip; b calls + c LOO (recurrence goes to the last supp figure)
top_row <- panel_a + wrap_elements(full = panel_c) + plot_layout(widths = c(70, 100))
umap_and_strip <- wrap_elements(full = panel_umap) / wrap_elements(full = panel_umap_strip) + plot_layout(heights = c(66, 48))
fig4_page <- wrap_elements(full = umap_and_strip) / top_row +
  plot_layout(heights = c(114, 62)) +
  plot_annotation(tag_levels = list(c("a", "b", "c"))) &
  theme(plot.tag = element_text(size = 8, face = "bold", family = "Arial"))

## page in A4 proportion: the figure stays at the top (176 mm = 66 + 48 + 62), blank below
a4_height <- 183 * 297 / 210
fig4_page <- fig4_page + plot_annotation(theme = theme(plot.margin = margin(5.5, 5.5, 5.5 + (a4_height - 176) / 25.4 * 72.27, 5.5)))
save_panel(fig4_page, "fig4", "", 183, a4_height)
saveRDS(panel_b, paste0(fig_dir, "fig4/panel_recurrence.rds"))       # for the last supp figure
## source data: one csv per panel (figures/source_data/)
save_source(data.frame(dataset = class_counts$name, class = class_counts$class, n_cells = class_counts$n_cells, share = class_counts$share), "fig4b", "caf_calls")
gene_ranks <- data.frame(gene = rank_grid$gene, side = rank_grid$side, dataset = rank_grid$name, rank = rank_grid$rank)   # NA = not in top 100
gene_ranks$n_datasets <- top25_genes$n_datasets[match(gene_ranks$gene, top25_genes$gene)]
gene_ranks$in_scissors_top25 <- top25_genes$in_scissors[match(gene_ranks$gene, top25_genes$gene)]
save_source(gene_ranks, "suppS4b", "gene_ranks")
save_source(loo_long[, c("dataset", "list", "side", "metric", "value")], "fig4c", "loo")
save_source(loo_tests[, c("metric", "side", "n", "wins", "ties", "mean_diff", "p_onesided", "p_twosided")], "fig4c", "loo", type = "tests")

## check fonts (same lines as 00_figure_style.R Step 6)
svg_lines <- readLines(paste0(fig_dir, "fig4/fig4.svg"))
print(table(unlist(regmatches(svg_lines, gregexpr("font-family: [^;]*", svg_lines)))))
print(table(unlist(regmatches(svg_lines, gregexpr("font-size: [^;]*", svg_lines)))))
system(paste0("pdffonts ", fig_dir, "fig4/fig4.pdf"))

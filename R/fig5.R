# GOAL: fig5 (tumor-stroma coupling: patients with Basal-like tumors have more proCAF)
## panel a: barplot - patients by tumor majority x CAF majority (stratified Fisher)
## panel b: boxplot - proCAF fraction minus dataset mean, by tumor majority (Wilcoxon)
## panel c: master vs SCISSORS - Spearman rho per dataset (paired Wilcoxon)
## panel d: forest plot - rho per dataset and pooled (labels, master, SCISSORS)


# Step 1: setup and shared helpers, load the patients, plot 5a (patients by tumor x CAF majority)

## setup
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_figure_style.R")
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_umap_helpers.R")   # umap_units: folder -> dataset name
library(patchwork)
base <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
coupling_dir <- paste0(base, "combined_analysis/output/coupling/")
dir.create(paste0(fig_dir, "fig5"), showWarnings = FALSE)
## shared by a-d: p value as text, and a p value bracket with tips
p_text <- function(p) paste0("p = ", formatC(signif(p, 2), format = "fg", digits = 2))   # 0.0003, not 3e-04
bracket <- function(y, label, tip) {
  list(annotate("segment", x = 1, xend = 2, y = y, yend = y, linewidth = lw(0.25)),
       annotate("segment", x = c(1, 2), xend = c(1, 2), y = y, yend = y - tip, linewidth = lw(0.25)),   # bracket tips
       annotate("text", x = 1.5, y = y, label = label, vjust = -0.4, size = 7 / .pt, family = "Arial"))
}
## data - one row per patient (01) and the three tests (02)
patient_table <- read.csv(paste0(coupling_dir, "01_coupling_patient_table/per_patient.csv"))
patient_table$dataset <- umap_units$name[match(patient_table$dataset, umap_units$dir)]   # folder -> name used in the figures (Peng/PDAC -> Peng)
patient_table$tumor <- ifelse(patient_table$basal_frac > 0.5, "Basal-like", "Classical")   # same as 02 line 22
patient_table$caf <- ifelse(patient_table$procaf_frac > 0.5, "proCAF", "restCAF")          # same as 02 line 23
coupling_tests <- read.csv(paste0(coupling_dir, "02_coupling_meta_analysis/tests.csv"))

## plot panel a
patient_counts <- as.data.frame(table(caf = patient_table$caf, tumor = patient_table$tumor))
patient_counts$caf <- factor(patient_counts$caf, levels = c("restCAF", "proCAF"))   # proCAF at the bottom of each bar
panel_a <- ggplot(patient_counts, aes(tumor, Freq, fill = caf)) +
  geom_col(position = "fill", width = 0.6) +
  geom_text(aes(label = Freq), position = position_fill(vjust = 0.5), colour = "white", size = 7 / .pt, family = "Arial") +
  bracket(1.05, p_text(coupling_tests$p[coupling_tests$panel == "a"]), tip = 0.03) +
  scale_fill_manual(values = col_caf, breaks = names(col_caf), name = NULL) +
  scale_y_continuous(breaks = c(0, 0.5, 1), labels = c("0", "50", "100"), expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Patients (%)") +
  theme_atlas() +
  theme(legend.position = "top", legend.justification = "left")
cairo_pdf(paste0(fig_dir, "fig5/preview_a.pdf"), width = 55 / 25.4, height = 55 / 25.4, family = "Arial")
print(panel_a)
dev.off()
dim(patient_table)
table(patient_table$caf, patient_table$tumor)
coupling_tests

# Step 2: plot 5b (proCAF fraction minus dataset mean, by tumor majority)
## wilcoxon rank-sum test (compare dist. b/w basal/classical; whether procaf rel dist is the same)
patient_table$procaf_rel <- patient_table$procaf_frac - ave(patient_table$procaf_frac, patient_table$dataset)   # minus the dataset mean, same as 02 line 36
bracket_y_b <- max(patient_table$procaf_rel) + 0.1
panel_b <- ggplot(patient_table, aes(tumor, procaf_rel)) +
  geom_boxplot(aes(fill = tumor), width = 0.55, alpha = 0.3, colour = "grey20", linewidth = lw(0.4), outlier.shape = NA) +
  geom_point(aes(colour = caf), size = 0.8, position = position_jitter(width = 0.15, height = 0, seed = 1)) +   # fixed seed: same jitter every run
  bracket(bracket_y_b, p_text(coupling_tests$p[coupling_tests$panel == "b"]), tip = 0.05) +
  scale_fill_manual(values = col_subtype, guide = "none") +
  scale_colour_manual(values = col_caf, guide = "none") +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1, style_negative = "minus"), expand = expansion(mult = c(0.05, 0.12))) +
  labs(x = NULL, y = "Relative proCAF fraction") +
  theme_atlas()
cairo_pdf(paste0(fig_dir, "fig5/preview_b.pdf"), width = 55 / 25.4, height = 55 / 25.4, family = "Arial")
print(panel_b)
dev.off()
summary(patient_table$procaf_rel)
tapply(patient_table$procaf_rel, patient_table$tumor, median)

# Step 3: plot 5c (master vs SCISSORS: spearman rho per dataset)
rho_table <- read.csv(paste0(coupling_dir, "02_coupling_meta_analysis/rho_per_dataset.csv"))   # datasets with >= 4 patients
rho_table$dataset[rho_table$dataset == "Hwang untreated"] <- "Hwang U*"              # same names as Fig 1, 3, 4
rho_table$dataset[rho_table$dataset == "Hwang treated"] <- "Hwang T*"
rho_master_vs_scissors <- rho_table[rho_table$version != "Cluster labels" & rho_table$dataset != "Elyada", ]   # no Elyada, as in 02 line 85
rho_master_vs_scissors$list <- ifelse(rho_master_vs_scissors$version == "Master list scores", "Master", "SCISSORS")
rho_master_vs_scissors$list <- factor(rho_master_vs_scissors$list, levels = c("Master", "SCISSORS"))   # master on the left, as in Fig 3c / 4c
col_panel_c <- c(Master = "black", SCISSORS = col_v0)
bracket_y_c <- max(rho_master_vs_scissors$rho) + 0.15
panel_c <- ggplot(rho_master_vs_scissors, aes(list, rho)) +
  geom_hline(yintercept = 0, linewidth = lw(0.25), colour = "grey75") +
  geom_line(aes(group = dataset), colour = "grey80", linewidth = lw(0.25)) +
  geom_boxplot(aes(fill = list), width = 0.55, alpha = 0.3, colour = "grey20", linewidth = lw(0.4), outlier.shape = NA) +
  geom_point(aes(colour = list), size = 1.1) +
  bracket(bracket_y_c, p_text(coupling_tests$p[coupling_tests$panel == "c"]), tip = 0.06) +
  scale_fill_manual(values = col_panel_c, guide = "none") +
  scale_colour_manual(values = col_panel_c, guide = "none") +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1, style_negative = "minus"), expand = expansion(mult = c(0.06, 0.12))) +
  labs(x = NULL, y = "Spearman \u03c1") +
  theme_atlas()
cairo_pdf(paste0(fig_dir, "fig5/preview_c.pdf"), width = 55 / 25.4, height = 55 / 25.4, family = "Arial")
print(panel_c)
dev.off()
table(rho_master_vs_scissors$list)
master_rho <- rho_master_vs_scissors$rho[rho_master_vs_scissors$list == "Master"]
scissors_rho <- rho_master_vs_scissors$rho[rho_master_vs_scissors$list == "SCISSORS"]
sum(master_rho > scissors_rho)                  # datasets where master beats SCISSORS (same dataset order in both)


# Step 4: plot 5d (forest plot: rho per dataset and pooled, for labels / master / SCISSORS)
pooled_table <- read.csv(paste0(coupling_dir, "02_coupling_meta_analysis/pooled.csv"))
pooled_table <- pooled_table[pooled_table$patients_set == "all", ]                  # all patients (min20 = sensitivity check, not shown)
version_names <- c(labels = "Cluster labels", master = "Master list scores", scissors = "SCISSORS scores")   # same as 02 line 101
pooled_table$version <- version_names[pooled_table$version]
rho_table$row <- paste0(rho_table$dataset, " (", rho_table$n, ")")                   # dataset (patients)
pooled_table$row <- "Pooled"
row_order <- c(unique(rho_table$row[order(rho_table$n)]), "Pooled")                 # bottom to top: small datasets, big ones, pooled
rho_table$row <- factor(rho_table$row, levels = row_order)
pooled_table$row <- factor(pooled_table$row, levels = row_order)
strip_titles <- paste0(pooled_table$version, "\npooled \u03c1 = ", sprintf("%.2f", pooled_table$rho), ", ", p_text(pooled_table$p))
names(strip_titles) <- pooled_table$version

panel_d <- ggplot(rho_table, aes(rho, row)) +
  geom_vline(xintercept = 0, linewidth = lw(0.25), colour = "grey75") +
  geom_segment(aes(x = lo, xend = hi, yend = row), linewidth = lw(0.5), colour = "grey40") +    # 95% CI
  geom_point(aes(size = n), shape = 15, colour = "grey20") +                                   # square size = patients
  geom_segment(data = pooled_table, aes(x = lo, xend = hi, yend = row), linewidth = lw(0.75)) +
  geom_point(data = pooled_table, shape = 18, size = 2.5) +                                    # diamond = pooled
  facet_wrap(~ version, labeller = as_labeller(strip_titles)) +
  scale_size_continuous(range = c(0.6, 2), guide = "none") +
  scale_x_continuous(limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1), labels = c("\u22121", "\u22120.5", "0", "0.5", "1")) +
  labs(x = "Spearman \u03c1", y = NULL) +
  theme_atlas()
cairo_pdf(paste0(fig_dir, "fig5/preview_d.pdf"), width = 183 / 25.4, height = 65 / 25.4, family = "Arial")
print(panel_d)
dev.off()
dim(rho_table)
levels(rho_table$row)
strip_titles


# Step 7: put everything together!
top_row <- panel_a + panel_b + panel_c + plot_layout(widths = c(1, 1, 1))
fig5_page <- free(top_row) / panel_d +   # free(): a-c keep their own left edge, not the one of d
  plot_layout(heights = c(75, 65)) +     # a-c on top, d below
  plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold", family = "Arial"))

## page in A4 proportion: the figure stays 140 mm (75 + 65) at the top, blank below
a4_height <- 183 * 297 / 210
fig5_page <- fig5_page + plot_annotation(theme = theme(plot.margin = margin(5.5, 5.5, 5.5 + (a4_height - 140) / 25.4 * 72.27, 5.5)))
save_panel(fig5_page, "fig5", "", 183, a4_height)
## source data: one csv per panel (figures/source_data/)
save_source(patient_table[, c("dataset", "patient", "n_fib", "n_epi", "basal_frac", "procaf_frac", "tumor", "caf")], "fig5a", "majority")
save_source(coupling_tests[coupling_tests$panel == "a", ], "fig5a", "majority", type = "tests")
relative_procaf <- data.frame(patient_table[, c("dataset", "patient", "tumor", "caf", "procaf_frac")],
                              dataset_mean = ave(patient_table$procaf_frac, patient_table$dataset), procaf_rel = patient_table$procaf_rel)
save_source(relative_procaf, "fig5b", "relative_procaf")
save_source(coupling_tests[coupling_tests$panel == "b", ], "fig5b", "relative_procaf", type = "tests")
save_source(rho_master_vs_scissors[, c("dataset", "list", "n", "rho")], "fig5c", "rho")
save_source(coupling_tests[coupling_tests$panel == "c", ], "fig5c", "rho", type = "tests")
forest_rows <- data.frame(rho_table[, c("version", "dataset", "n", "rho", "lo", "hi")], p = NA)     # p only for the pooled rows
pooled_rows <- data.frame(version = pooled_table$version, dataset = "Pooled", n = pooled_table$patients,
                          rho = pooled_table$rho, lo = pooled_table$lo, hi = pooled_table$hi, p = pooled_table$p)
save_source(rbind(forest_rows, pooled_rows), "fig5d", "forest")

## check fonts (same lines as 00_figure_style.R Step 6)
svg_lines <- readLines(paste0(fig_dir, "fig5/fig5.svg"))
table(unlist(regmatches(svg_lines, gregexpr("font-family: [^;]*", svg_lines))))
table(unlist(regmatches(svg_lines, gregexpr("font-size: [^;]*", svg_lines))))
system(paste0("pdffonts ", fig_dir, "fig5/fig5.pdf"))
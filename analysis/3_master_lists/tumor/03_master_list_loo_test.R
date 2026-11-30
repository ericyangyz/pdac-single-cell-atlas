# Epi LOO test on the 14 units (12 build the list; Lin and Hwang treated only test)
## want to see if the master list has better generalizability
library(Seurat)
library(ggplot2)
library(patchwork)
base <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
alt  <- if (length(commandArgs(TRUE))) commandArgs(TRUE)[1] else "two.sided"   # --args greater: one-sided (master > v0), own folder

# recurrence tables for the three min_pct, and v0
dir_of <- function(mp) paste0(base, "combined_analysis/output/tumor/01_master_list_curation/01_master_list_curation_minpct",
                              mp, "/")
recs <- lapply(c(0.1, 0.2, 0.3), function(mp) read.csv(paste0(dir_of(mp), "recurrence_counts_core+UNC-sc+Elyada.csv"),
                                                       check.names = FALSE))
names(recs) <- c("0.1", "0.2", "0.3")
t25 <- readRDS(paste0(base, "tool/gene_lists/VAM_Scissors_Allmarkers_Top25_combined.Rds"))
v0  <- list(`Basal-like` = t25[["SCISSORS-PDACBroadTop25-Basal-like"]],
            Classical    = t25[["SCISSORS-PDACBroadTop25-Classical"]])
lengths(v0)
build <- names(recs[["0.1"]])[-(1:5)]   # rank columns = the 12 datasets that built the list
build

# rebuild the top 25 from the rank columns, optionally leaving one dataset out
rebuild <- function(rec, drop = NULL) {
  rk <- as.matrix(rec[, setdiff(build, drop)])              # ranks in the datasets we keep
  d  <- data.frame(cluster = rec$cluster, gene = rec$gene,
                   n  = rowSums(!is.na(rk)),                 # in how many kept datasets' top 100
                   mr = round(rowMeans(rk, na.rm = TRUE), 1))
  d  <- d[d$n > 0, ]
  d  <- d[order(d$cluster, -d$n, d$mr), ]                    # same order as 01
  list(`Basal-like` = head(d$gene[d$cluster == "Basal-like"], 25),
       Classical    = head(d$gene[d$cluster == "Classical"],  25))
}
# check: leaving nothing out gives back the official top 25, in the same order
sapply(recs, function(r) identical(rebuild(r), list(`Basal-like` = head(r$gene[r$cluster == "Basal-like"], 25),
                                                    Classical    = head(r$gene[r$cluster == "Classical"],  25))))
# example: Basal-like genes that leave and enter the 0.2 list when Werba is left out
setdiff(rebuild(recs[["0.2"]])[["Basal-like"]], rebuild(recs[["0.2"]], drop = "Werba")[["Basal-like"]])
setdiff(rebuild(recs[["0.2"]], drop = "Werba")[["Basal-like"]], rebuild(recs[["0.2"]])[["Basal-like"]])

# which rank column to leave out for each unit (NA = none), and its LOO lists
units  <- c("UNC-sc", "Peng/PDAC", "Werba", "Chan-seng-yue/resectable", "Zhang/primary", "Zhou", "Leem", "Lin/PDAC_subset",
            "Steele/PDAC_subset", "Elyada", "Hwang/untreated", "Moncada", "Lee/PDAC", "Hwang/treated")
col_of <- c("UNC-sc", "Peng", "Werba", "CSY_resectable", "Zhang_primary", "Zhou", "Leem", NA,
            "Steele", "Elyada", "Hwang_untreated", "Moncada", "Lee", "Hwang_untreated")   # Lin: no Epi DE; Hwang treated: same study, leave it out too
names(col_of) <- units
held_out <- c("Lin/PDAC_subset", "Hwang/treated")        # never used to build the list
v0_home  <- "Elyada"                                     # SCISSORS genes were picked in Elyada (Leary 2023), so v0 is not compared on it
ren <- readRDS(paste0(dir_of(0.1), "recurrence.rds"))$renamed   # old -> current symbols, made by 01
v0  <- lapply(v0, function(g) ifelse(g %in% ren$x, ren$Suggested.Symbol[match(g, ren$x)], g))   # WISP2 -> CCN5
lengths(v0)
lists_for <- function(u) c(lapply(recs, rebuild, drop = col_of[[u]]), list(v0 = v0))
sapply(units, function(u) length(intersect(lists_for(u)[["0.2"]][["Basal-like"]], rebuild(recs[["0.2"]])[["Basal-like"]])))
genes <- unique(unlist(lapply(units, lists_for)))
length(genes)

# one unit: share of list genes lit on its own side and on the other side (02's lit_one plus the other side)
loo_one <- function(d) {
  calls <- read.csv(paste0(base, "data_scRNAseq/", d, "/figure/05_calls/12_Epi_call_by_relscore.csv"),
                    colClasses = c(cluster = "character"))
  calls$use <- calls$call %in% c("Basal-like", "Classical") & calls$call == calls$call_DECODER_rel   # same rule as 06_Epi_DE
  basal     <- calls$cluster[calls$use & calls$call == "Basal-like"]
  classical <- calls$cluster[calls$use & calls$call == "Classical"]
  epi <- readRDS(paste0(base, "data_scRNAseq/", d, "/data/10_seruat_object_Epi_reclustering_decoder.Rds"))
  rn  <- rownames(epi[["RNA"]])
  old <- ren$x[ren$Suggested.Symbol %in% setdiff(genes, rn) & ren$x %in% rn]
  dp  <- DotPlot(epi, features = c(intersect(genes, rn), old), group.by = "seurat_clusters", assay = "RNA")$data
  dp$gene <- as.character(dp$features.plot)
  dp$gene[dp$gene %in% old] <- ren$Suggested.Symbol[match(dp$gene[dp$gene %in% old], ren$x)]
  # share of list genes lit (pct.exp >= 20), averaged over the given clusters; only genes this dataset measures count
  lit <- function(gs, cl) {
    gs <- intersect(gs, dp$gene)
    if (length(cl)) mean(sapply(cl, function(c) mean(gs %in% dp$gene[dp$id == c & dp$pct.exp >= 20]))) else NA
  }
  L <- lists_for(d)
  do.call(rbind, lapply(names(L), function(l) data.frame(dataset = d, list = l, side = c("Basal-like", "Classical"),
    own   = c(lit(L[[l]][["Basal-like"]], basal),     lit(L[[l]]$Classical, classical)),
    cross = c(lit(L[[l]][["Basal-like"]], classical), lit(L[[l]]$Classical, basal)))))
}
loo_one("Peng/PDAC")

# all 14 units (a few minutes); lit = own, separation = own - cross
res <- do.call(rbind, lapply(units, function(d) { message(d); loo_one(d) }))
res <- res[!is.na(res$own), ]                       # drop a side with no usable cluster
res$sep <- res$own - res$cross                      # NA where the other side is missing
nrow(res)
aggregate(own ~ side + list, res[!res$dataset %in% v0_home, ], mean)   # LOO lit, mean over datasets except Elyada
aggregate(sep ~ side + list, res[!res$dataset %in% v0_home, ], mean)   # separation, same datasets

# save: per-dataset values and the mean table (datasets except Elyada)
out <- paste0(base, "combined_analysis/output/tumor/03_master_list_loo_test/03_master_list_loo_test_", if (alt == "two.sided") "twosided" else "onesided", "/")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
means <- merge(aggregate(own ~ side + list, res[!res$dataset %in% v0_home, ], mean),
               aggregate(sep ~ side + list, res[!res$dataset %in% v0_home, ], mean))
means
write.csv(res,   paste0(out, "loo_by_dataset.csv"),      row.names = FALSE)
write.csv(means, paste0(out, "loo_means_no_elyada.csv"), row.names = FALSE)
list.files(out)

# paired over datasets: master - v0 in the same dataset and side
w <- merge(res[res$list != "v0", ], res[res$list == "v0", c("dataset", "side", "own", "sep")],
           by = c("dataset", "side"), suffixes = c("", "_v0"))
w$lit_diff <- round(w$own - w$own_v0, 10)          # round so float noise is not a win or a loss
w$sep_diff <- round(w$sep - w$sep_v0, 10)
paired <- function(d) { d <- d[!is.na(d)]
  data.frame(n = length(d), mean_diff = mean(d), wins = sum(d > 0), ties = sum(d == 0),
             p_wilcox = suppressWarnings(wilcox.test(d, alternative = alt)$p.value), p_t = t.test(d, alternative = alt)$p.value) }
rows <- list()
for (k in c("no_elyada", "all")) for (m in c("lit_diff", "sep_diff")) for (l in c("0.1", "0.2", "0.3")) for (s in c("Basal-like", "Classical")) {
  x <- w[w$list == l & w$side == s & (k == "all" | w$dataset != v0_home), ]
  rows[[length(rows) + 1]] <- data.frame(datasets = k, metric = m, list = l, side = s, paired(x[[m]]))
}
tests <- do.call(rbind, rows)
tests
dim(tests)
write.csv(tests, paste0(out, "loo_paired_tests.csv"), row.names = FALSE)

############ below is visualization of results ############

# plot data for one panel: rows sorted by the master value (largest on top), held-out datasets last, mean at the bottom
short <- c("UNC-sc", "Peng", "Werba", "Chan-Seng-Yue", "Zhang", "Zhou", "Leem", "Lin", "Steele", "Elyada",
           "Hwang untreated", "Moncada", "Lee", "Hwang treated")
names(short) <- units
short[held_out] <- paste0(short[held_out], "*")                  # * = never used to build the list
short[v0_home]  <- paste0(short[v0_home], "\u2020")              # dagger = v0's source, left out of the mean
plot_data <- function(mp, s, metric) {
  x <- res[res$list %in% c(mp, "v0") & res$side == s & !is.na(res[[metric]]), ]
  x <- data.frame(name = short[x$dataset], held = x$dataset %in% held_out, home = x$dataset %in% v0_home,
                  list = x$list, value = x[[metric]])
  m <- x[x$list == mp, ]
  top_down <- m$name[order(m$held, -m$value)]                    # build datasets by value, then held out by value
  mean_row <- aggregate(value ~ list, x[!x$home, ], mean)        # mean without v0's source dataset
  x <- rbind(x[, c("name", "list", "value")], data.frame(name = "Mean", mean_row))
  x$name <- factor(x$name, levels = c("Mean", rev(top_down)))    # ggplot draws the first level at the bottom
  x$list <- factor(ifelse(x$list == "v0", "v0", "master"), levels = c("v0", "master"))   # master bar above v0
  attr(x, "n_held") <- sum(m$held)
  x
}
x <- plot_data("0.2", "Basal-like", "own")
dim(x)
levels(x$name)
tail(x, 4)

# figure: two panels (Basal-like, Classical), Arial 7 pt, 170 mm wide; one figure for lit, one for separation
bas_col <- "#F89B0E"; cla_col <- "#3C4DA8"; v0_col <- "grey72"   # Basal-like / Classical colors from 06_cell_tracking_ecm scripts/guidance/07_figures_final.R
panel <- function(x, col, xlab, xlim) {
  ggplot(x, aes(x = value, y = name, fill = list)) +
    geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey40") +
    geom_hline(yintercept = c(1.5, 1.5 + attr(x, "n_held")), linewidth = 0.25, colour = "grey60") +   # above mean, above held out
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_text(aes(label = sub("-", "\u2212", sprintf("%.2f", value)), hjust = ifelse(value < 0, 1.15, -0.15),
                  fontface = ifelse(name == "Mean", "bold", "plain")),         # true minus sign, bold means
              position = position_dodge(width = 0.8), size = 7 / .pt, family = "Arial") +
    scale_fill_manual(values = c(master = col, v0 = v0_col)) +
    scale_x_continuous(limits = xlim, breaks = seq(0, 1, 0.25), expand = c(0, 0)) +
    labs(x = xlab, y = NULL) +
    theme_classic(base_size = 7, base_family = "Arial") +
    theme(legend.position = "none", axis.line.y = element_blank(), axis.ticks.y = element_blank(),
          axis.text = element_text(colour = "black", size = 7), axis.line.x = element_line(linewidth = 0.25),
          axis.ticks.x = element_line(linewidth = 0.25),
          plot.title = element_text(size = 8, face = "bold", colour = col, hjust = 0.5, margin = margin(b = 3)),
          plot.title.position = "panel")
}
key <- ggplot() +                                               # one legend for both panels
  annotate("rect", xmin = 0, xmax = 0.5, ymin = 0.55, ymax = 0.95, fill = bas_col) +
  annotate("rect", xmin = 0.5, xmax = 1, ymin = 0.55, ymax = 0.95, fill = cla_col) +
  annotate("text", x = 1.3, y = 0.75, label = "Master list (tested dataset left out)", hjust = 0, size = 7 / .pt, family = "Arial") +
  annotate("rect", xmin = 9, xmax = 10, ymin = 0.55, ymax = 0.95, fill = v0_col) +
  annotate("text", x = 10.3, y = 0.75, label = "SCISSORS top 25", hjust = 0, size = 7 / .pt, family = "Arial") +
  coord_cartesian(xlim = c(0, 18), ylim = c(0.4, 1.1), expand = FALSE) + theme_void()
figs <- list(lit        = list(metric = "own", xlab = "Share of genes lit", xlim = c(0, 1.15)),
             separation = list(metric = "sep", xlab = "Separation",         xlim = c(-0.2, 1.05)))
for (f in names(figs)) for (mp in names(recs)) {
  g <- figs[[f]]
  p_pro  <- panel(plot_data(mp, "Basal-like", g$metric), bas_col, g$xlab, g$xlim) + ggtitle("Basal-like")
  p_rest <- panel(plot_data(mp, "Classical",  g$metric), cla_col, g$xlab, g$xlim) + ggtitle("Classical")
  fig <- key / (p_pro | p_rest) + plot_layout(heights = c(0.06, 1))
  cairo_pdf(paste0(out, "loo_", f, "_minpct", mp, ".pdf"), width = 170 / 25.4, height = 110 / 25.4, family = "Arial")
  print(fig); dev.off()
}
list.files(out)


# paired differences per dataset (master - v0), box plot with points, style of 02_ECM_directionality fig08
diff_panel <- function(mp, m, title, ylab) {
  x <- w[w$list == mp & !w$dataset %in% v0_home & !is.na(w[[m]]), ]   # same datasets as the paired test
  x$side <- factor(x$side, levels = c("Basal-like", "Classical"))
  p <- tests[tests$datasets == "no_elyada" & tests$metric == m & tests$list == mp, ]
  p <- p[match(levels(x$side), p$side), ]
  top <- max(x[[m]]) + 0.06
  ggplot(x, aes(x = side, y = .data[[m]])) +
    geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
    geom_boxplot(aes(fill = side), width = 0.5, alpha = 0.3, colour = "grey20", linewidth = 0.3, outlier.shape = NA) +
    geom_point(aes(colour = side), position = position_jitter(width = 0.08, height = 0, seed = 1), size = 1.3) +
    annotate("text", x = 1:2, y = top, label = paste0("p = ", formatC(p$p_wilcox, format = "f", digits = 3)),
             size = 7 / .pt, family = "Arial") +
    scale_fill_manual(values = c(`Basal-like` = bas_col, Classical = cla_col)) +
    scale_colour_manual(values = c(`Basal-like` = bas_col, Classical = cla_col)) +
    scale_x_discrete(labels = paste0(levels(x$side), "\n(n = ", p$n, ")")) +
    scale_y_continuous(expand = expansion(mult = c(0.08, 0.12))) +
    labs(x = NULL, y = ylab, title = title) +
    theme_classic(base_size = 7, base_family = "Arial") +
    theme(legend.position = "none", axis.text = element_text(colour = "black", size = 7),
          axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
          plot.title = element_text(size = 8, hjust = 0.5))
}
for (mp in names(recs)) {
  fig <- diff_panel(mp, "lit_diff", "Share of genes lit", "Master list \u2212 v0 per dataset (dashed: no difference)") |
         diff_panel(mp, "sep_diff", "Separation", NULL)
  cairo_pdf(paste0(out, "loo_diff_minpct", mp, ".pdf"), width = 110 / 25.4, height = 70 / 25.4, family = "Arial")
  print(fig); dev.off()
}
list.files(out, pattern = "diff")

# four boxes per metric (master vs v0, both sides), same datasets as the paired test
box_data <- function(mp, m) {                                      # m = "own" (lit) or "sep"
  x <- w[w$list == mp & !w$dataset %in% v0_home & !is.na(w[[m]]), ]
  rbind(data.frame(dataset = x$dataset, side = x$side, list = "Master",  fill = x$side, value = x[[m]]),
        data.frame(dataset = x$dataset, side = x$side, list = "SCISSORS", fill = "v0",   value = x[[paste0(m, "_v0")]]))
}
b <- box_data("0.2", "own")
dim(b); head(b, 3); table(b$side, b$list)


# paired Wilcoxon p and n per side, taken from tests so the figure and the csv always agree
box_p <- function(mp, m, b) {
  p <- tests[tests$datasets == "no_elyada" & tests$list == mp & tests$metric == c(own = "lit_diff", sep = "sep_diff")[[m]], ]
  data.frame(side = p$side, n = p$n, y = max(b$value) + 0.06,
             label = paste0("p = ", formatC(p$p_wilcox, format = "f", digits = 3)))
}
pl <- box_p("0.2", "own", b)
pl

# four-box boxplot draw
box_plot <- function(b, pl, zero) {                                # zero = TRUE adds a dashed line at 0 (off in both panels)
  br <- merge(pl[, c("side", "y")], data.frame(x = c(1, 1, 2, 2), dy = c(-0.02, 0, 0, -0.02)))
  ggplot(b, aes(x = list, y = value)) +
    (if (zero) geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3, colour = "grey50")) +
    geom_line(aes(group = dataset), colour = "grey80", linewidth = 0.25) +
    geom_boxplot(aes(fill = fill), width = 0.55, alpha = 0.3, colour = "grey20", linewidth = 0.3, outlier.shape = NA) +
    geom_point(aes(colour = fill), size = 1.2) +
    geom_path(data = br, aes(x = x, y = y + dy, group = side), linewidth = 0.25) +
    geom_text(data = pl, aes(x = 1.5, y = y + 0.015, label = label), vjust = 0, size = 7 / .pt, family = "Arial") +
    facet_wrap(~ side, labeller = as_labeller(setNames(paste0(pl$side, " (n = ", pl$n, ")"), pl$side)))
}
g <- box_plot(b, pl, zero = FALSE)
length(g$layers); sapply(g$layers, function(l) class(l$geom)[1])


# change color!
box_style <- function(g, ylab) {
  g + scale_fill_manual(values = c(`Basal-like` = bas_col, Classical = cla_col, v0 = v0_col)) +
    scale_colour_manual(values = c(`Basal-like` = bas_col, Classical = cla_col, v0 = "grey45")) +
    labs(x = NULL, y = ylab) +
    theme_classic(base_size = 7, base_family = "Arial") +
    theme(legend.position = "none", axis.text = element_text(colour = "black", size = 7),
          axis.line = element_line(linewidth = 0.25), axis.ticks = element_line(linewidth = 0.25),
          strip.background = element_blank(), strip.text = element_text(size = 7, face = "bold"))
}
g2 <- box_style(g, "Share of genes lit")
length(g2$layers); g2$labels$y

# one figure per threshold: lit (left) and separation (right), 170 mm wide
for (mp in names(recs)) {
  bl <- box_data(mp, "own"); bs <- box_data(mp, "sep")
  fig <- box_style(box_plot(bl, box_p(mp, "own", bl), zero = FALSE), "Share of genes lit") |
         box_style(box_plot(bs, box_p(mp, "sep", bs), zero = FALSE), "Separation")
  cairo_pdf(paste0(out, "loo_box4_minpct", mp, ".pdf"), width = 170 / 25.4, height = 65 / 25.4, family = "Arial")
  print(fig); dev.off()
}
list.files(out, pattern = "box4")

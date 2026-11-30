# prep: figure style and colors

## every figure script starts with source() of this file

# Step 1: packages and the output folder
library(ggplot2)
library(svglite)
library(grid)
fig_dir <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/figures/"
dir.exists(fig_dir)
packageVersion("ggplot2")
packageVersion("svglite")

# Step 2: size helpers (journal widths in mm; line widths in pt)
journal_widths <- c(89, 120, 136, 183)
lw <- function(pt) pt / (0.75 * ggplot2::.pt)   # pt -> ggplot linewidth
lw(c(0.25, 0.5, 1))

# Step 3: fixed colors
col_caf      <- c(proCAF = "#FE46A5", restCAF = "#008080")
col_subtype <- c(`Basal-like` = "#F89B0E", Classical = "#3C4DA8")   # lab standard (06_cell_tracking_ecm 07_figures_final.R lines 18-19)
col_v0       <- "grey60"                                              # SCISSORS top 25
col_celltype <- c(Epithelial = "#D9604C", Acinar = "#F0A898", Endocrine = "#F8D9D0",                 # epithelial: reds
                  CAF = "#7FA34B", Endothelial = "#C5DFA6", Schwann = "#4D7A2E",                    # stroma: greens
                  T = "#6A51A3", NK = "#9E9AC8", B = "#CBC9E2",                                      # lymphoid: purples
                  Macrophage = "#2F6FAE", Monocyte = "#6FA8D6", Neutrophil = "#A9CDE8", Mast = "#D6E6F4",  # myeloid: blues
                  Other = "#D9D9D9")
col_caf
col_subtype
length(col_celltype)

# Step 4: theme_atlas(): every text 7 pt, lines 0.5 pt, no tick marks on color bars
theme_atlas <- function() {
  theme_classic(base_size = 7, base_family = "Arial", base_line_size = lw(0.5), base_rect_size = lw(0.5)) +
    theme(text = element_text(size = 7, colour = "black"),
          axis.text = element_text(size = 7, colour = "black"),
          axis.title = element_text(size = 7),
          plot.title = element_text(size = 7, face = "plain"),
          strip.text = element_text(size = 7, face = "bold"),
          strip.background = element_blank(),
          legend.title = element_text(size = 7),
          legend.text = element_text(size = 7),
          legend.key.size = unit(3, "mm"),
          legend.ticks = element_blank())
}
th <- theme_atlas()
c(th$text$size, th$axis.text$size, th$plot.title$size, th$legend.text$size)


# Step 5: save_panel(): svg + pdf at the final size
draw_any <- function(p) {
  if (inherits(p, "ggplot")) {
    print(p)
  } else {                                     # grid objects, e.g. a ComplexHeatmap from grid.grabExpr()
    pushViewport(viewport(gp = gpar(fontfamily = "Arial", fontsize = 7)))
    grid.draw(p)
    popViewport()
  }
}

save_panel <- function(p, fig, panel, width_mm, height_mm) {
  if (!width_mm %in% journal_widths) message("note: ", width_mm, " mm is not a full-figure width (89/120/136/183)")
  dir.create(paste0(fig_dir, fig), showWarnings = FALSE)
  stem <- paste0(fig_dir, fig, "/", fig, panel)                 # e.g. figure/fig1/fig1b
  w <- width_mm / 25.4                                           # mm -> inch
  h <- height_mm / 25.4
  svglite(paste0(stem, ".svg"), width = w, height = h, fix_text_size = FALSE)
  draw_any(p)
  dev.off()
  svg_text <- readLines(paste0(stem, ".svg"))
  writeLines(gsub("Liberation Sans", "Arial", svg_text), paste0(stem, ".svg"))   # same letter widths; Mac shows Arial
  cairo_pdf(paste0(stem, ".pdf"), width = w, height = h, family = "Arial")
  draw_any(p)
  dev.off()
  list.files(paste0(fig_dir, fig), pattern = paste0("^", fig, panel))
}
c(exists("draw_any"), exists("save_panel"))

# Step 6: test: one tiny plot through save_panel
if (FALSE) {                                   # run these lines by hand; source() skips this block
  test_data <- data.frame(group = c("proCAF", "restCAF"), value = c(0.6, 0.4))
  p_test <- ggplot(test_data, aes(group, value, fill = group)) +
    geom_col(width = 0.6) +
    scale_fill_manual(values = col_caf) +
    labs(x = NULL, y = "Value", title = "Style test") +
    theme_atlas()
  save_panel(p_test, "test", "a", 89, 50)
  save_source(test_data, "testa", "style")
  svg <- readLines(paste0(fig_dir, "test/testa.svg"))
  table(unlist(regmatches(svg, gregexpr("font-family: [^;]*", svg))))
  table(unlist(regmatches(svg, gregexpr("font-size: [^;]*", svg))))
  system(paste0("pdffonts ", fig_dir, "test/testa.pdf"))
}


# Step 7: save_source(): the data behind one panel, one csv per panel, all in figures/source_data/
save_source <- function(data, panel, short_name, type = "data") {
  source_dir <- paste0(fig_dir, "source_data/")
  dir.create(source_dir, showWarnings = FALSE)
  file_name <- paste0(panel, "_", short_name, "_", type, ".csv")      # e.g. fig5a_majority_data.csv
  write.csv(data, paste0(source_dir, file_name), row.names = FALSE)
  c(file = file_name, rows = nrow(data), columns = ncol(data))
}
exists("save_source")

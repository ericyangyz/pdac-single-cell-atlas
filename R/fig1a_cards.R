# GOAL: fig1a umap cards (one card per dataset, shown as a 3D row) to paste into fig1a_flowchart.pptx
## the stacks replace the hand-drawn umaps: round 1 (15 datasets), epithelial and CAF subclusters (14 datasets each)
## sizes are slide mm (fig1a pdf is the slide at 1:1): round 1 86 x 41.5 mm, subclusters 43 x 30.5 mm
## the front card is Peng (as in fig3a / fig4a) and carries the UMAP 1 / UMAP 2 arrows; the others stand behind it, turned away
## round 1 front card names only the two cell types that are subclustered next


# Step 1: setup
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_figure_style.R")
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_umap_helpers.R")
front_unit <- "Peng"
back_units <- setdiff(umap_units$key, front_unit)                      ## fig1b order: UNC-sc stands nearest, Grunwald farthest
set.seed(1)
few_cells <- function(cells, max_cells) if (nrow(cells) > max_cells) cells[sort(sample(nrow(cells), max_cells)), ] else cells


# Step 2: the front card = a bare umap with labels
card_plot <- function(cells, colour_column, colours, labels = NULL, raster_dpi = 600) {
  card <- ggplot(cells, aes(u1, u2, colour = .data[[colour_column]])) +
    ggrastr::rasterise(geom_point(size = 0.5, stroke = 0), dpi = raster_dpi) +   ## points as one image: light enough for pptx
    scale_colour_manual(values = colours, guide = "none") +
    theme_void() + theme(plot.margin = margin(2, 2, 2, 2))
  if (!is.null(labels)) {
    relative_x <- (labels$u1 - min(cells$u1)) / diff(range(cells$u1))
    labels$hjust <- ifelse(relative_x > 0.7, 1, ifelse(relative_x < 0.3, 0, 0.5))   ## labels near an edge point inward
    card <- card + geom_text(data = labels, aes(u1, u2, label = label, hjust = hjust), colour = "black", size = 7 / .pt,
                             family = "Arial", inherit.aes = FALSE)
  }
  card
}
type_labels <- function(cells, types) {                              ## each cell type named at the median of its cells
  labels <- aggregate(cbind(u1, u2) ~ type, data = cells[cells$type %in% types, ], FUN = median)
  labels$label <- as.character(labels$type)
  labels
}
class_labels <- function(cells) {                                    ## each call named at its largest usable cluster
  usable <- cells[cells$class != "Not usable", ]
  biggest <- aggregate(cell ~ class + cluster, data = usable, FUN = length)
  biggest <- biggest[order(-biggest$cell), ]
  biggest <- biggest[!duplicated(biggest$class), ]
  do.call(rbind, lapply(seq_len(nrow(biggest)), function(j) {
    in_cluster <- usable[usable$cluster == biggest$cluster[j], ]
    data.frame(u1 = median(in_cluster$u1), u2 = median(in_cluster$u2), label = as.character(biggest$class[j]))
  }))
}


# Step 3: a stack in 3D: the front card flat, the other cards stand in a row behind it, turned away from the viewer
## sizes adapt to the slot: dataset names above the row take what they need, the cards get the rest of the height;
## the row gets at least min_gap mm per card (more than a 7 pt name needs when names are shown), the front card the width left
## deeper cards shrink toward the card middle (simple perspective); cards are drawn deepest first, so nearer cards cover them
text_width_mm <- function(label) {                                   ## width of a 7 pt Arial label (needs an open cairo device)
  convertWidth(grobWidth(textGrob(label, gp = gpar(fontsize = 7, fontfamily = "Arial"))), "mm", valueOnly = TRUE)
}
stack_3d_grob <- function(front_card, back_cells, colour_column, colours, back_names, slot_width, slot_height,
                          front_title, count_label, turn_deg = 70, max_front_aspect = 1.6, back_point_size = 0.3, raster_dpi = 300) {
  n_back <- length(back_cells)                                       ## back_cells: nearest card first
  turn <- turn_deg * pi / 180
  shrink <- function(depth) 250 / (250 + depth)                      ## seen from 250 mm away
  card_depth <- 3 + 2.5 * (seq_len(n_back) - 1)                      ## depth of each card's near edge, 2.5 mm apart
  edge <- 0.5                                                        ## free border of the slot
  line_mm <- 7 / 72 * 25.4                                           ## height of one 7 pt line
  name_angle <- 60 * pi / 180
  front_x <- edge
  front_y <- 4.5                                                     ## room for the bracket and count label under the cards
  ## card height: the front card's name sits above it; the tallest standing-card name must still fit under the slot top
  title_room <- line_mm + 0.8
  card_height <- slot_height - edge - front_y - title_room
  min_gap <- 1.6
  if (!is.null(back_names)) {
    name_reach <- sapply(back_names, text_width_mm) * sin(name_angle) + line_mm * cos(name_angle) + 0.5
    card_height <- min(card_height, 2 * (slot_height - edge - front_y - name_reach) / (1 + shrink(card_depth)))
    min_gap <- line_mm / sin(name_angle) + 0.4
  }
  ## card width: largest front card that leaves min_gap per card for the row, but not wider than max_front_aspect
  row_end <- function(card_width, gap) {                             ## right edge of the farthest card
    first_width <- card_width * cos(turn) * shrink(card_depth[1] + card_width * sin(turn))
    last_width <- card_width * cos(turn) * shrink(card_depth[n_back] + card_width * sin(turn))
    front_x + card_width - 0.35 * first_width + (n_back - 1) * gap + last_width
  }
  card_width <- uniroot(function(w) row_end(w, min_gap) - (slot_width - edge), c(1, slot_width))$root
  card_width <- min(card_width, max_front_aspect * card_height)
  gap <- uniroot(function(g) row_end(card_width, g) - (slot_width - edge), c(0, slot_width))$root
  middle_y <- front_y + card_height / 2
  first_left <- front_x + card_width - 0.35 * card_width * cos(turn) * shrink(card_depth[1] + card_width * sin(turn))
  cat(sprintf("card %.1f x %.1f mm, gap %.2f mm (min %.2f)\n", card_width, card_height, gap, min_gap))
  ## a point (u, v) on card j (0-1 across and up the card) -> slot mm
  on_card <- function(j, u, v) {
    depth <- card_depth[j] + u * card_width * sin(turn)
    list(x = first_left + (j - 1) * gap + u * card_width * cos(turn) * shrink(depth),
         y = middle_y + (v - 0.5) * card_height * shrink(depth))
  }
  ## umap -> card: a thin border only, since just a strip of each standing card shows
  to_card <- function(values) 0.03 + 0.94 * (values - min(values)) / diff(range(values))
  row_plot <- ggplot() + scale_colour_manual(values = colours, guide = "none") +
    coord_cartesian(xlim = c(0, slot_width), ylim = c(0, slot_height), expand = FALSE) +
    theme_void() + theme(plot.margin = margin(0, 0, 0, 0))
  for (j in rev(seq_len(n_back))) {                                  ## farthest card first
    frame <- on_card(j, c(0, 1, 1, 0), c(0, 0, 1, 1))
    cells <- back_cells[[j]]
    points <- on_card(j, to_card(cells$u1), to_card(cells$u2))
    card_points <- data.frame(x = points$x, y = points$y, group = cells[[colour_column]])
    row_plot <- row_plot +
      annotate("polygon", x = frame$x, y = frame$y, fill = "white", colour = "grey45", linewidth = lw(0.5)) +
      ggrastr::rasterise(geom_point(data = card_points, aes(x, y, colour = group), size = back_point_size, stroke = 0), dpi = raster_dpi)
  }
  row_grob <- ggplotGrob(row_plot)
  row_grob$name <- "card_row"
  ## the front card on top: frame and umap; its dataset name above it
  front_umap <- ggplotGrob(front_card)
  front_umap$name <- "front_umap"
  front_grob <- gTree(children = gList(rectGrob(gp = gpar(fill = "white", col = "grey45", lwd = 0.5 / 0.75), name = "front_frame"), front_umap),
                      name = "front_card", vp = viewport(x = unit(front_x, "mm"), y = unit(front_y, "mm"), width = unit(card_width, "mm"),
                                                         height = unit(card_height, "mm"), just = c("left", "bottom")))
  front_name <- textGrob(front_title, x = unit(front_x, "mm"), y = unit(front_y + card_height + 0.5, "mm"), just = c("left", "bottom"),
                         gp = gpar(fontsize = 7, fontfamily = "Arial"), name = "front_title")
  ## dataset names above each standing card, from its top near corner
  name_grobs <- gList()
  if (!is.null(back_names)) {
    for (j in seq_len(n_back)) {
      corner <- on_card(j, 0, 1)
      name_grobs <- gList(name_grobs, textGrob(back_names[j], x = unit(corner$x, "mm"), y = unit(corner$y + 0.5, "mm"), rot = 60,
                                               just = c("left", "bottom"), gp = gpar(fontsize = 7, fontfamily = "Arial"), name = paste0("name_", j)))
    }
  }
  ## bracket under the bottom far corners, from the front card to the farthest card, count label below it
  start_corner <- c(front_x + card_width, front_y)
  far_corner <- on_card(n_back, 1, 0)
  end_corner <- c(far_corner$x, far_corner$y)
  angle <- atan2(end_corner[2] - start_corner[2], end_corner[1] - start_corner[1])
  normal <- c(sin(angle), -cos(angle))                               ## points away from the cards (down-right)
  bracket_start <- start_corner + 1.0 * normal
  bracket_end <- end_corner + 1.0 * normal
  tick <- 0.8
  bracket <- linesGrob(unit(c(bracket_start[1] - tick * normal[1], bracket_start[1], bracket_end[1], bracket_end[1] - tick * normal[1]), "mm"),
                       unit(c(bracket_start[2] - tick * normal[2], bracket_start[2], bracket_end[2], bracket_end[2] - tick * normal[2]), "mm"),
                       gp = gpar(col = "black", lwd = 0.5 / 0.75), name = "bracket")
  label_centre <- (bracket_start + bracket_end) / 2 + 0.5 * normal
  count_text <- textGrob(count_label, x = unit(label_centre[1], "mm"), y = unit(label_centre[2], "mm"),   ## level: the bracket is almost flat, and LibreOffice splits slightly turned text
                         just = c("centre", "top"), gp = gpar(fontsize = 7, fontfamily = "Arial"), name = "count_label")
  gTree(children = gList(row_grob, front_grob, front_name, bracket, count_text, name_grobs), name = "stack",
        vp = viewport(x = 0, y = 0, width = unit(slot_width, "mm"), height = unit(slot_height, "mm"), just = c("left", "bottom")))
}


# Step 4: the three stacks (round 1 by cell type; subclusters by call), saved as svg + pdf in figures/fig1/
cairo_pdf(tempfile(fileext = ".pdf"))                                ## an Arial device for text_width_mm
round1_back <- lapply(back_units, function(unit_key) few_cells(read_round1(unit_key), 3000))   ## 3000 cells per standing card, 2500 on the front card
front_cells <- few_cells(read_round1(front_unit), 2500)
round1_front <- add_umap_arrows(card_plot(front_cells, "type", col_celltype, type_labels(front_cells, c("Epithelial", "CAF"))),
                                front_cells)
round1_names <- umap_units$name[match(back_units, umap_units$key)]
round1_stack <- stack_3d_grob(round1_front, round1_back, "type", col_celltype, round1_names, 86, 41.5, front_unit, "15 datasets")
dev.off()
save_panel(round1_stack, "fig1", "a_stack_round1", 86, 41.5)
for (compartment in c("Epi", "Fib")) {
  colours_class <- if (compartment == "Epi") col_epi_class else col_caf_class
  keys <- back_units[sapply(back_units, function(unit_key) !is.null(read_subclusters(unit_key, compartment)))]
  back_cells <- lapply(keys, function(unit_key) few_cells(read_subclusters(unit_key, compartment), 3000))
  front_cells <- few_cells(read_subclusters(front_unit, compartment), 3000)
  front_card <- card_plot(front_cells, "class", colours_class, class_labels(front_cells))
  stack <- stack_3d_grob(front_card, back_cells, "class", colours_class, NULL, 43, 30.5, front_unit, paste0(length(keys) + 1, " datasets"), turn_deg = 75)
  stack_name <- if (compartment == "Epi") "a_stack_epithelial" else "a_stack_caf"
  save_panel(stack, "fig1", stack_name, 43, 30.5)
  print(c(compartment, length(keys) + 1))
}
list.files(paste0(fig_dir, "fig1"), pattern = "a_stack")

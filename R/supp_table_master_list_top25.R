# GOAL: the 25 master list genes of each side (Basal-like, Classical, proCAF, restCAF) as a csv for Supplementary Table 3
## run: ~/bin/R-longleaf -f supp_table_master_list_top25.R   (same input files and top 25 as Fig 3b / 4b)
## output: tables/supp_table_master_list_top25.csv (read by supp_tables_docx.py, which builds the Word table)


# Step 1: the top 25 of each side (same lines as fig3.R / fig4.R), checked against the Fig 3b / 4b source data
source("/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript/R/00_figure_style.R")
project_dir <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
read_top25 <- function(compartment, sides) {
  recurrence <- read.csv(paste0(project_dir, "combined_analysis/output/", compartment, "/01_master_list_curation/",
                                "01_master_list_curation_minpct0.2/recurrence_counts_core+UNC-sc+Elyada.csv"), check.names = FALSE)
  sapply(sides, function(side) head(recurrence$gene[recurrence$cluster == side], 25))
}
top25_table <- data.frame(rank = 1:25, read_top25("tumor", c("Basal-like", "Classical")), read_top25("CAF", c("proCAF", "restCAF")),
                          check.names = FALSE)
print(top25_table)
for (fig_file in c("suppS4a_gene_ranks_data.csv", "suppS4b_gene_ranks_data.csv")) {
  figure_ranks <- read.csv(paste0(fig_dir, "source_data/", fig_file))
  for (side in unique(figure_ranks$side)) {
    cat(fig_file, side, "same 25 genes and order:", identical(unique(figure_ranks$gene[figure_ranks$side == side]), top25_table[[side]]), "\n")
  }
}
write.csv(top25_table, paste0(project_dir, "manuscript/tables/supp_table_master_list_top25.csv"), row.names = FALSE)

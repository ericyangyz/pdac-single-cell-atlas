# Recurrent pro / rest genes across datasets from the 06 DE tables (13_proCAF_DE_all.csv).
# Per dataset: shared genes only (old symbols mapped to current HGNC names first), patient_ok, pct.1 >= min_pct (default 0.1), top 100 by avg_log2FC.
# Per gene: in how many selection datasets' top 100 it appears, and its mean rank there.
library(dplyr)
suppressMessages(library(HGNChelper))   # HGNC symbol table (map dated 2024-11-16 in v0.8.15)

# config------------------------------------------------------------------------
base    <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
ds <- data.frame(
  id  = c("UNC-sc", "Peng", "Werba", "Steele", "Lin", "CSY_resectable", "Zhang_primary", "Leem", "Zhou", "Grunwald", "Elyada", "Hwang_untreated"),
  dir = c("UNC-sc", "Peng/PDAC", "Werba", "Steele/PDAC_subset", "Lin/PDAC_subset", "Chan-seng-yue/resectable",
          "Zhang/primary", "Leem", "Zhou", "Grunwald", "Elyada", "Hwang/untreated"))
ds$de    <- paste0(base, "data_scRNAseq/", ds$dir, "/figure/06_DE/13_proCAF_DE_all.csv")
ds$genes <- paste0(base, "data_scRNAseq/", ds$dir, "/figure/06_DE/13_genes_RNA.txt")   # RNA rownames of the 07, written by 06
optional <- c("UNC-sc", "Elyada")   # switched on and off: one output per combination (Hwang_untreated is always in, confirmed with PI)
check_on <- "UNC-sc"                                   # lists are checked here, so their genes must exist here
n_top   <- 100
min_pct <- if (length(commandArgs(TRUE))) as.numeric(commandArgs(TRUE)[1]) else 0.1   # default 0.1, or e.g. --args 0.3
exclude <- c(KIAA1217 = "Laura 2026-11-16: conflicting side in earlier papers (pro in SCISSORS, rest in DeCAF)")   # dropped after ranking, both sides
out_dir <- paste0(base, "combined_analysis/output/CAF/01_master_list_curation/01_master_list_curation_minpct",
                  min_pct, "/")   # one subfolder per min_pct
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# symbols per dataset (datasets whose DE did not finish are skipped and listed)---
have <- file.exists(ds$de)
if (any(!have)) message("no DE table yet: ", paste(ds$id[!have], collapse = ", "))
ds <- ds[have, ]
# same gene, different names across annotation versions (e.g. PPAPDC1A = PLPP4):
# map old symbols to current HGNC symbols; ambiguous ones (several genes) are left as they are
genes <- setNames(lapply(ds$genes, readLines), ds$id)
chk   <- suppressWarnings(checkGeneSymbols(unique(unlist(genes)), species = "human"))
hit   <- chk[!chk$Approved & !is.na(chk$Suggested.Symbol) & !grepl("///", chk$Suggested.Symbol), c("x", "Suggested.Symbol")]
to_current <- function(g) ifelse(g %in% hit$x, hit$Suggested.Symbol[match(g, hit$x)], g)
genes <- lapply(genes, function(g) unique(to_current(g)))
de  <- setNames(lapply(ds$de, function(f) { d <- read.csv(f); d$gene <- to_current(d$gene); d }), ds$id)

# top 100 per dataset within a set: shared genes are per set, so an optional dataset cannot shift the others
shared_in  <- function(sel) Reduce(intersect, genes[union(sel, check_on)])
top_in_set <- function(sel) {
  shared <- shared_in(sel)
  lapply(de[sel], function(d) sapply(c("proCAF", "restCAF"), function(cl) {
    x <- d[d$cluster == cl & d$patient_ok & d$pct.1 >= min_pct & d$gene %in% shared, ]
    list(head(unique(x$gene[order(-x$avg_log2FC)]), n_top))   # unique: two old names can map to one
  }))
}

# recurrence counts over a set of selection datasets------------------------------
count_genes <- function(top) {
  sel <- names(top)
  do.call(rbind, lapply(c("proCAF", "restCAF"), function(cl) {
    g     <- unique(unlist(lapply(top[sel], `[[`, cl)))
    ranks <- sapply(sel, function(s) match(g, top[[s]][[cl]]))
    ranks <- matrix(ranks, ncol = length(sel), dimnames = list(g, sel))
    data.frame(cluster = cl, gene = g, n_datasets = rowSums(!is.na(ranks)), of = length(sel),
               mean_rank = round(rowMeans(ranks, na.rm = TRUE), 1), ranks, check.names = FALSE)
  })) %>% arrange(cluster, desc(n_datasets), mean_rank)
}
core    <- setdiff(ds$id, optional)
on      <- unlist(lapply(0:length(optional), function(k) combn(optional, k, simplify = FALSE)), recursive = FALSE)
sets    <- setNames(lapply(on, function(o) c(core, o)), sapply(on, function(o) paste(c("core", o), collapse = "+")))
tops    <- lapply(sets, top_in_set)
counts  <- lapply(tops, count_genes)

# drop the excluded gene (one gene found to be with conflict in prev studies)
excluded <- bind_rows(lapply(names(counts), function(nm) {
  d <- counts[[nm]]
  d$position <- ave(seq_along(d$gene), d$cluster, FUN = seq_along)   # place within its side before dropping
  d <- d[d$gene %in% names(exclude), c("cluster", "gene", "n_datasets", "of", "mean_rank", "position")]
  if (nrow(d)) data.frame(set = nm, d, reason = exclude[d$gene], row.names = NULL)
}))
counts  <- lapply(counts, function(d) d[!d$gene %in% names(exclude), ])


n_share <- sapply(sets, function(s) length(shared_in(s)))
for (nm in names(counts)) {
  write.csv(counts[[nm]], paste0(out_dir, "recurrence_counts_", nm, ".csv"), row.names = FALSE)
  cat("\n==", nm, ":", paste(sets[[nm]], collapse = ", "), "| shared genes", n_share[[nm]], "\n")
  print(sapply(tops[[nm]], lengths))
  print(with(counts[[nm]], table(cluster, n_datasets)))
}
write.csv(excluded, paste0(out_dir, "excluded_genes.csv"), row.names = FALSE) # excluded one gene with conflict
saveRDS(list(n_share = n_share, tops = tops, sets = sets, counts = counts, renamed = hit), paste0(out_dir, "recurrence.rds"))

# curate a new version of master list w different levels of min_pct (0.1, 0.2, 0.3)
## basically, it makes the list selection more strict (only include genes expressed in more cells)

# GOAL: supplementary table - final cell QC thresholds of the 15 analysis units, read from the QC code
## every number comes from the scripts (and 02_MAD_results.Rds for the median + k MAD cutoffs), nothing typed by hand
## run: ~/bin/R-longleaf -f supp_table_qc.R                (parse the scripts only, small job)
##      ~/bin/R-longleaf -f supp_table_qc.R --args check   (also load the 01 / 03 objects and check the cells)
## outputs (manuscript/tables/): supp_table_qc_overview.csv (one row per unit), supp_table_qc_provenance.csv
##   (every threshold with script:line), supp_table_qc_check.csv (check mode only)
## read-only on analysis scripts and data


# Step 1: setup, the 15 units (names and order as in Fig 1) and where their code and data live

library(magrittr)    # the QC scripts use %>%, divide_by(), multiply_by()
project_dir <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
table_dir   <- paste0(project_dir, "manuscript/tables/")
dir.create(table_dir, showWarnings = FALSE)
run_check <- "check" %in% commandArgs(trailingOnly = TRUE)

## Fig 1 unit ids and display names, read from fig1.R (ds_order / ds_name)
fig1_exprs <- parse(paste0(project_dir, "manuscript/R/fig1.R"))
fig1_env <- new.env()
for (fig1_expr in fig1_exprs) {
  if (is.call(fig1_expr) && identical(fig1_expr[[1]], as.name("<-")) &&
      paste(deparse(fig1_expr[[2]]), collapse = "") %in% c("ds_order", "ds_name")) eval(fig1_expr, fig1_env)
}
fig1_names <- unique(read.csv(paste0(project_dir, "manuscript/figures/source_data/fig1b_composition_data.csv"))$dataset)
stopifnot(setequal(fig1_env$ds_name, fig1_names))

## per unit: the scripts that made 01 / 02 / 03 and the folder holding those objects
## Peng, Steele, Zhang and Lee were processed by Emily: her scripts are kept in emily/R/, her objects were copied
## into data_scRNAseq/ (Lee's 07 is a link into archive/; its 01 / 02 / 03 are only in emily/Lee/PDAC/data/)
unit_paths <- read.csv(text = trimws("
unit,script_dir,data_dir
UNC-sc,archive/merged+bySample/UNC-sc/R/,data_scRNAseq/UNC-sc/data/
Hwang_treated,data_scRNAseq/Hwang/R/,data_scRNAseq/Hwang/data/
Hwang_untreated,data_scRNAseq/Hwang/R/,data_scRNAseq/Hwang/data/
Lin,data_scRNAseq/Lin/PDAC_subset/R/,data_scRNAseq/Lin/PDAC_subset/data/
Peng,emily/R/Peng/PDAC/,data_scRNAseq/Peng/PDAC/data/
Zhang,emily/R/Zhang/PDAC/,data_scRNAseq/Zhang/primary/data/
Zhou,data_scRNAseq/Zhou/R/,data_scRNAseq/Zhou/data/
Werba,data_scRNAseq/Werba/R/,data_scRNAseq/Werba/data/
Elyada,data_scRNAseq/Elyada/R/,data_scRNAseq/Elyada/data/
Steele,emily/R/Steele/PDAC_subset/,data_scRNAseq/Steele/PDAC_subset/data/
Lee,emily/R/Lee/Primary/,emily/Lee/PDAC/data/
Moncada,data_scRNAseq/Moncada/R/,data_scRNAseq/Moncada/data/
CSY,data_scRNAseq/Chan-seng-yue/resectable/resectable/,data_scRNAseq/Chan-seng-yue/resectable/data/
Leem,data_scRNAseq/Leem/R/,data_scRNAseq/Leem/data/
Grunwald,data_scRNAseq/Grunwald/R/,data_scRNAseq/Grunwald/data/
"), stringsAsFactors = FALSE)
stopifnot(setequal(unit_paths$unit, fig1_env$ds_order))
unit_paths$dataset <- fig1_env$ds_name[match(unit_paths$unit, fig1_env$ds_order)]
unit_paths <- unit_paths[match(fig1_env$ds_order, unit_paths$unit), ]

## the 01 / 02 / 03 scripts of each unit (file names differ: Mutiple vs Multiple)
find_script <- function(script_dir, prefix) {
  hit <- list.files(paste0(project_dir, script_dir), pattern = paste0("^", prefix, ".*\\.R$"))
  hit <- hit[!grepl("Batch_correction|FirstRoundAnnotation|SplitBySample", hit)]    # Moncada's empty batch script, 3.5 / 3.6 steps
  stopifnot(length(hit) == 1)
  paste0(script_dir, hit)
}
unit_paths$script_01 <- sapply(unit_paths$script_dir, find_script, prefix = "01_")
unit_paths$script_02 <- sapply(unit_paths$script_dir, find_script, prefix = "02_QC")
unit_paths$script_03 <- sapply(unit_paths$script_dir, find_script, prefix = "03_FirstRoundClustering")
unit_paths[, c("dataset", "script_02", "data_dir")]


# Step 2: helpers to read R code (top-level lines, calls by name, conditions joined by &)

## top-level expressions with their first / last line
top_level <- function(script) {
  exprs <- parse(paste0(project_dir, script), keep.source = TRUE)
  refs <- attr(exprs, "srcref")
  lapply(seq_along(exprs), function(i) list(expr = exprs[[i]], line1 = refs[[i]][1], line2 = refs[[i]][3]))
}

## is this expression "something <- something"? and is it "target <- something"?
is_assignment <- function(expr) is.call(expr) && deparse(expr[[1]])[1] %in% c("<-", "=")
is_assignment_to <- function(expr, target) is_assignment(expr) && paste(deparse(expr[[2]]), collapse = "") == target

## every call to a function, at any depth (inside loops too), with its lines
find_calls <- function(script, function_name) {
  parse_data <- getParseData(parse(paste0(project_dir, script), keep.source = TRUE), includeText = TRUE)
  name_tokens <- parse_data[parse_data$token == "SYMBOL_FUNCTION_CALL" & parse_data$text == function_name, ]
  lapply(name_tokens$id, function(token_id) {
    call_id <- parse_data$parent[parse_data$id == parse_data$parent[parse_data$id == token_id]]
    call_row <- parse_data[parse_data$id == call_id, ]
    list(call = str2lang(call_row$text), line1 = call_row$line1, line2 = call_row$line2)
  })
}

## a & b & c --> list(a, b, c)
split_and <- function(expr) {
  if (is.call(expr) && identical(expr[[1]], as.name("("))) return(split_and(expr[[2]]))
  if (is.call(expr) && identical(expr[[1]], as.name("&"))) return(c(split_and(expr[[2]]), split_and(expr[[3]])))
  list(expr)
}

## code lines without comments
code_without_comments <- function(script) sub("#.*$", "", readLines(paste0(project_dir, script)))

## the line inside [line1, line2] that holds one condition (spaces ignored, 200 does not match 2000)
condition_line <- function(script, line1, line2, condition) {
  code_lines <- gsub("\\s", "", code_without_comments(script)[line1:line2])
  pattern <- paste0(gsub("([][{}()*+?.^$|\\\\])", "\\\\\\1", gsub("\\s", "", paste(deparse(condition), collapse = ""))), "(?![0-9.])")
  hit <- which(grepl(pattern, code_lines, perl = TRUE))
  if (length(hit)) line1 + hit[1] - 1 else NA
}



# Step 3: the QC rule of each unit (the sc_QC <- subset(sc, subset = ...) line in 02_QC.R)

threshold_rows <- list()     # one row per threshold: unit, variable, operator, value, how it was set, script:line
qc_rules <- list()           # per unit: the subset condition and the resolved cutoffs, reused by the check in Step 6
for (i in seq_len(nrow(unit_paths))) {
  unit <- unit_paths$unit[i]
  script <- unit_paths$script_02[i]
  exprs <- top_level(script)
  qc_index <- which(sapply(exprs, function(x) is_assignment_to(x$expr, "sc_QC")))[1]   # first sc_QC <- ... (later ones re-read the file)
  qc_expr <- exprs[[qc_index]]
  qc_rhs <- qc_expr$expr[[3]]

  ## pass-through: sc_QC <- sc
  if (identical(qc_rhs, as.name("sc"))) {
    qc_rules[[unit]] <- list(condition = NULL, cutoffs = list(), extra_vars = list(), line1 = qc_expr$line1)
    threshold_rows[[length(threshold_rows) + 1]] <- data.frame(
      unit = unit, step = "02 QC", variable = "all", operator = "", value = NA, rule = "none: sc_QC <- sc (no cells removed)",
      script = script, line = qc_expr$line1, code = paste(deparse(qc_expr$expr), collapse = ""))
    next
  }

  ## subset(sc, subset = a & b & c): resolve each condition
  stopifnot(identical(qc_rhs[[1]], as.name("subset")))
  qc_condition <- qc_rhs[["subset"]]
  mad_table <- readRDS(paste0(project_dir, unit_paths$data_dir[i], "02_MAD_results.Rds"))
  cutoff_env <- new.env()
  cutoff_env$MAD_results_df <- mad_table
  extra_vars <- list()
  for (condition in split_and(qc_condition)) {
    variable <- as.character(condition[[2]])
    operator <- as.character(condition[[1]])
    right_side <- condition[[3]]
    rule <- "fixed value"
    if (is.name(right_side)) {
      ## a named cutoff: run its own assignment line from the script on the saved MAD table
      cutoff_name <- as.character(right_side)
      cutoff_index <- max(which(sapply(exprs[seq_len(qc_index)], function(x) is_assignment_to(x$expr, cutoff_name))))
      cutoff_expr <- exprs[[cutoff_index]]
      eval(cutoff_expr$expr, cutoff_env)
      value <- get(cutoff_name, cutoff_env)
      cutoff_code <- paste(deparse(cutoff_expr$expr), collapse = "")
      mad_stat <- regmatches(cutoff_code, regexpr("median[+-][0-9]+\\*MAD", cutoff_code))
      rounding <- if (grepl("divide_by(100)", cutoff_code, fixed = TRUE)) ", rounded up to 100" else if (grepl("ceiling", cutoff_code)) ", rounded up" else ""
      rule <- paste0(sub("([+-])([0-9]+)\\*MAD", " \\1 \\2 MAD", mad_stat), " of the unit", rounding, " (line ", cutoff_expr$line1, ")")
    } else {
      value <- eval(right_side)
    }
    ## a variable made inside 02 (percent_ribo): keep its assignment so the check can recompute it
    if (!variable %in% c("nFeature_RNA", "nCount_RNA", "percent_MT")) {
      extra_index <- which(sapply(exprs[seq_len(qc_index)], function(x) is_assignment_to(x$expr, paste0("sc[[\"", variable, "\"]]"))))
      extra_vars[[variable]] <- exprs[[max(extra_index)]]$expr
      rule <- paste0(rule, "; ", paste(deparse(exprs[[max(extra_index)]]$expr[[3]]), collapse = ""))
    }
    threshold_rows[[length(threshold_rows) + 1]] <- data.frame(
      unit = unit, step = "02 QC", variable = variable, operator = operator, value = value, rule = rule, script = script,
      line = condition_line(script, qc_expr$line1, qc_expr$line2, condition), code = paste(deparse(condition), collapse = ""))
  }
  qc_rules[[unit]] <- list(condition = qc_condition, cutoffs = as.list(cutoff_env), extra_vars = extra_vars, line1 = qc_expr$line1)
}


# Step 4: filters outside 02 (object creation in 01, duplicated cells in 03), mito genes, doublets

for (i in seq_len(nrow(unit_paths))) {
  unit <- unit_paths$unit[i]
  script_01 <- unit_paths$script_01[i]

  ## 01: CreateSeuratObject(min.cells, min.features), per sample inside the read loop
  for (create_call in find_calls(script_01, "CreateSeuratObject")) {
    for (argument in intersect(c("min.features", "min.cells"), names(create_call$call))) {
      threshold_rows[[length(threshold_rows) + 1]] <- data.frame(
        unit = unit, step = "01 object creation", variable = if (argument == "min.features") "nFeature_RNA" else "genes",
        operator = ">=", value = eval(create_call$call[[argument]]),
        rule = if (argument == "min.features") "cells with fewer detected genes not created" else "genes detected in fewer cells dropped",
        script = script_01, line = condition_line(script_01, create_call$line1, create_call$line2, call("=", as.name(argument), create_call$call[[argument]])),
        code = paste0(argument, " = ", create_call$call[[argument]]))
    }
  }

  ## 01: how percent_MT was made (gene pattern, or copied from the authors' metadata)
  for (expr in top_level(script_01)) {
    target <- if (is_assignment(expr$expr)) paste(deparse(expr$expr[[2]]), collapse = "") else ""
    if (grepl("percent_MT", target)) {
      source_code <- paste(deparse(expr$expr[[3]]), collapse = "")
      mito_rule <- if (grepl("PercentageFeatureSet", source_code)) paste0("genes matching ", expr$expr[[3]][["pattern"]]) else paste0("copied from the authors' ", sub(".*\\$", "", source_code))
      threshold_rows[[length(threshold_rows) + 1]] <- data.frame(
        unit = unit, step = "01 object creation", variable = "percent_MT", operator = "definition", value = NA, rule = mito_rule,
        script = script_01, line = expr$line1, code = paste(deparse(expr$expr), collapse = ""))
    }
  }

  ## 01 / 02: sample selection (not QC; recorded so the table can say which samples entered)
  for (script in c(script_01, unit_paths$script_02[i])) {
    for (subset_call in find_calls(script, "subset")) {
      if (script == unit_paths$script_02[i] && subset_call$line1 == qc_rules[[unit]]$line1) next     # the QC line itself
      threshold_rows[[length(threshold_rows) + 1]] <- data.frame(
        unit = unit, step = paste0(substr(basename(script), 1, 2), " sample selection"), variable = "samples", operator = "", value = NA,
        rule = paste(deparse(subset_call$call[[3]]), collapse = ""), script = script, line = subset_call$line1,
        code = paste(deparse(subset_call$call), collapse = ""))
    }
  }

  ## 03: cells removed from the QC object before clustering (sc_QC <- subset(sc_QC, cells = ...))
  script_03 <- unit_paths$script_03[i]
  exprs_03 <- top_level(script_03)
  for (j in seq_along(exprs_03)) {
    expr <- exprs_03[[j]]$expr
    if (is_assignment_to(expr, "sc_QC") && is.call(expr[[3]]) && identical(expr[[3]][[1]], as.name("subset"))) {
      removed_name <- all.vars(expr[[3]][["cells"]])                                     # e.g. dup_cells
      removed_name <- removed_name[!removed_name %in% c("sc_QC")]
      definition_index <- max(which(sapply(exprs_03[seq_len(j)], function(x) any(sapply(removed_name, function(v) is_assignment_to(x$expr, v))))))
      definition_code <- paste(deparse(exprs_03[[definition_index]]$expr), collapse = "")
      threshold_rows[[length(threshold_rows) + 1]] <- data.frame(
        unit = unit, step = "03 before clustering", variable = "cells", operator = "removed", value = NA,
        rule = if (grepl("duplicated(pca_mat)", definition_code, fixed = TRUE)) "cells with duplicated PCA coordinates removed" else definition_code,
        script = script_03, line = exprs_03[[j]]$line1, code = paste0(definition_code, "; ", paste(deparse(expr), collapse = "")))
    }
  }

  ## doublets: any doublet tool in the 01 / 02 / 03 code?
  doublet_hits <- unlist(lapply(c(script_01, unit_paths$script_02[i], script_03), function(script) {
    hit <- grep("doublet|scDblFinder|DoubletFinder|scrublet", code_without_comments(script), ignore.case = TRUE)
    if (length(hit)) paste0(script, ":", hit) else NULL
  }))
  threshold_rows[[length(threshold_rows) + 1]] <- data.frame(
    unit = unit, step = "01-03", variable = "doublets", operator = "", value = NA,
    rule = if (length(doublet_hits)) "doublet code found" else "no doublet detection in 01 / 02 / 03",
    script = paste(c(script_01, unit_paths$script_02[i], script_03), collapse = "; "),
    line = NA, code = if (length(doublet_hits)) paste(doublet_hits, collapse = "; ") else "")
}

provenance <- do.call(rbind, threshold_rows)
provenance$dataset <- unit_paths$dataset[match(provenance$unit, unit_paths$unit)]
provenance <- provenance[order(match(provenance$unit, unit_paths$unit)), c("dataset", setdiff(names(provenance), "dataset"))]
write.csv(provenance, paste0(table_dir, "supp_table_qc_provenance.csv"), row.names = FALSE)
nrow(provenance)
table(provenance$step)


# Step 5: one row per unit, the final threshold of each variable

format_value <- function(x) format(x, big.mark = ",", scientific = FALSE, trim = TRUE)
operator_text <- c(">" = ">", ">=" = "≥", "<" = "<", "<=" = "≤")
qc_text <- function(rows) {     # e.g. "< 4,600 (median + 3 MAD)"
  if (!nrow(rows)) return("none")
  note <- ifelse(grepl("MAD", rows$rule), paste0(" (", sub(" of the unit.*", "", rows$rule), ")"),
                 ifelse(rows$step == "01 object creation", " (set in 01)", ""))
  paste0(operator_text[rows$operator], " ", format_value(rows$value), note, collapse = "; ")
}

overview_rows <- list()
for (i in seq_len(nrow(unit_paths))) {
  unit <- unit_paths$unit[i]
  unit_rows <- provenance[provenance$unit == unit, ]
  qc_rows <- unit_rows[unit_rows$step == "02 QC", ]
  pass_through <- any(qc_rows$variable == "all")
  creation_rows <- unique(unit_rows[unit_rows$step == "01 object creation" & unit_rows$operator == ">=", c("step", "variable", "operator", "value", "rule")])
  stopifnot(!anyDuplicated(creation_rows$variable))

  ## lower nFeature bound: the 02 bound, or min.features from 01 when 02 has none
  feature_lower <- qc_rows[qc_rows$variable == "nFeature_RNA" & qc_rows$operator %in% c(">", ">="), ]
  min_features <- creation_rows[creation_rows$variable == "nFeature_RNA", ]
  if (!nrow(feature_lower) || (nrow(min_features) && min_features$value > feature_lower$value)) feature_lower <- min_features

  other <- c()
  min_cells <- creation_rows[creation_rows$variable == "genes", ]
  if (nrow(min_cells)) other <- c(other, paste0("genes detected in ≥ ", min_cells$value, " cells"))
  extra_qc <- qc_rows[!qc_rows$variable %in% c("nFeature_RNA", "nCount_RNA", "percent_MT", "all"), ]
  if (nrow(extra_qc)) other <- c(other, paste0(extra_qc$variable, " ", operator_text[extra_qc$operator], " ", format_value(extra_qc$value)))
  removed_03 <- unit_rows[unit_rows$step == "03 before clustering", ]
  if (nrow(removed_03)) other <- c(other, removed_03$rule)

  overview_rows[[i]] <- data.frame(
    dataset = unit_paths$dataset[i],
    nFeature_min = if (pass_through) "none" else qc_text(feature_lower),
    nFeature_max = if (pass_through) "none" else qc_text(qc_rows[qc_rows$variable == "nFeature_RNA" & qc_rows$operator %in% c("<", "<="), ]),
    nCount_min = if (pass_through) "none" else qc_text(qc_rows[qc_rows$variable == "nCount_RNA" & qc_rows$operator %in% c(">", ">="), ]),
    nCount_max = if (pass_through) "none" else qc_text(qc_rows[qc_rows$variable == "nCount_RNA" & qc_rows$operator %in% c("<", "<="), ]),
    percent_MT_max = if (pass_through) "none" else qc_text(qc_rows[qc_rows$variable == "percent_MT", ]),
    other_filters = if (pass_through) "none (02 keeps every cell: sc_QC <- sc)" else if (length(other)) paste(other, collapse = "; ") else "none",
    doublets = ifelse(unit_rows$rule[unit_rows$variable == "doublets"] == "no doublet detection in 01 / 02 / 03", "not removed", "see provenance"),
    qc_script = paste0(unit_paths$script_02[i], ":", paste(unique(range(qc_rows$line, na.rm = TRUE)), collapse = "-")))
}
overview <- do.call(rbind, overview_rows)
write.csv(overview, paste0(table_dir, "supp_table_qc_overview.csv"), row.names = FALSE)
print(overview[, 1:7], right = FALSE)


# Step 6 (check mode): load 01 and 03, rerun each unit's QC condition on 01 and compare with the cells in 03

if (run_check) {
  suppressPackageStartupMessages(library(Seurat))
  fig1_counts_dir <- paste0(project_dir, "manuscript/figures/fig1/extract/")
  object_meta <- list()      # 01 and 03 metadata are loaded once per folder (Hwang U / T share one)
  check_rows <- list()
  for (i in seq_len(nrow(unit_paths))) {
    unit <- unit_paths$unit[i]
    data_dir <- paste0(project_dir, unit_paths$data_dir[i])
    rule <- qc_rules[[unit]]
    if (is.null(object_meta[[data_dir]])) {
      cat("loading", unit, "\n")
      sc <- readRDS(paste0(data_dir, "01_seurat_object_AddMeta.rds"))
      for (extra in rule$extra_vars) eval(extra)                       # e.g. sc[["percent_ribo"]] <- PercentageFeatureSet(sc, pattern = "^RP[SL]")
      meta_01 <- sc@meta.data
      rm(sc); gc()
      sc_QC <- readRDS(paste0(data_dir, "03_seurat_object_QC.rds"))
      meta_03 <- sc_QC@meta.data
      rm(sc_QC); gc()
      object_meta[[data_dir]] <- list(meta_01 = meta_01, meta_03 = meta_03)
    }
    meta_01 <- object_meta[[data_dir]]$meta_01
    meta_03 <- object_meta[[data_dir]]$meta_03

    ## Hwang: one object, split by treatment as in fig1_00_extract.R
    if (grepl("^Hwang", unit)) {
      stopifnot("new_treatment" %in% names(meta_01), "new_treatment" %in% names(meta_03))
      keep_treatment <- function(meta) if (unit == "Hwang_untreated") meta$new_treatment == "Untreated" else meta$new_treatment != "Untreated"
      meta_01 <- meta_01[keep_treatment(meta_01), ]
      meta_03 <- meta_03[keep_treatment(meta_03), ]
    }

    ## rerun the QC condition of the script on the 01 metadata
    if (is.null(rule$condition)) {
      kept_cells <- rownames(meta_01)
      within_03 <- TRUE
    } else {
      condition_env <- list2env(c(as.list(meta_01), rule$cutoffs))
      kept_cells <- rownames(meta_01)[which(eval(rule$condition, condition_env))]
      within_03 <- all(eval(rule$condition, list2env(c(as.list(meta_03), rule$cutoffs))), na.rm = FALSE)
    }
    n_07 <- sum(read.csv(paste0(fig1_counts_dir, unit, "_counts.csv"))$n_cells)
    check_rows[[i]] <- data.frame(
      dataset = unit_paths$dataset[i],
      cells_01 = nrow(meta_01), cells_rerun_rule = length(kept_cells), cells_03 = nrow(meta_03), cells_07_fig1 = n_07,
      rerun_equals_03 = setequal(kept_cells, rownames(meta_03)),
      all_03_within_thresholds = within_03,
      nFeature_03_min = min(meta_03$nFeature_RNA), nFeature_03_max = max(meta_03$nFeature_RNA),
      nCount_03_min = min(meta_03$nCount_RNA), nCount_03_max = max(meta_03$nCount_RNA),
      percent_MT_03_min = round(min(meta_03$percent_MT), 3), percent_MT_03_max = round(max(meta_03$percent_MT), 3),
      nFeature_01_min = min(meta_01$nFeature_RNA))
    print(check_rows[[i]])
  }
  check <- do.call(rbind, check_rows)
  write.csv(check, paste0(table_dir, "supp_table_qc_check.csv"), row.names = FALSE)
  print(check, right = FALSE)
}

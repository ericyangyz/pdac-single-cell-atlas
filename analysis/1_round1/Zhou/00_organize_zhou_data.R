# specify directories
src <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Zhou/data_raw/HTAN_RAW_Zhou"
dst <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Zhou/data_raw/HTAN_RAW_Zhou"
dir.create(dst, recursive = TRUE, showWarnings = FALSE)

# find all barcodes files
barcodes_files <- list.files(src, pattern = "-barcodes\\.tsv\\.gz$", full.names = TRUE)

for (bf in barcodes_files) {
  sample_id <- gsub("-barcodes\\.tsv\\.gz$", "", basename(bf))
  
  features_file <- file.path(src, paste0(sample_id, "-features.tsv.gz"))
  matrix_file   <- file.path(src, paste0(sample_id, "-matrix.mtx.gz"))
  
  if (!file.exists(features_file) | !file.exists(matrix_file)) {
    cat("WARNING: missing files for", sample_id, ", skipping\n")
    next
  }
  
  sample_dir <- file.path(dst, sample_id)
  dir.create(sample_dir, showWarnings = FALSE)
  
  file.copy(bf,            file.path(sample_dir, "barcodes.tsv.gz"))
  file.copy(features_file, file.path(sample_dir, "features.tsv.gz"))
  file.copy(matrix_file,   file.path(sample_dir, "matrix.mtx.gz"))
  
  cat("Done:", sample_id, "\n")
}

cat("\nTotal samples:", length(list.dirs(dst, recursive = FALSE)), "\n")


raw_files <- list.files(src, pattern = "-(barcodes|features|matrix)\\.", full.names = TRUE)
file.remove(raw_files)
cat("Deleted", length(raw_files), "files from source\n")

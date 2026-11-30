#!/bin/bash
# Submit umap_00_merged.R (first run: job 10575610, 6.5 h, peak 340 GB)
M=/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript
L=$M/figures/umap/extract/logs
mkdir -p $L
sbatch --parsable -p general -c 8 --mem=512g -t 24:00:00 -J umap_merged -o $L/umap_00_merged_%j.out \
  --wrap "~/bin/R-longleaf -f $M/R/umap_00_merged.R"

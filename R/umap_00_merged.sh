#!/bin/bash
# Submit umap_00_merged.R once per cell set. all: first run job 10575610, 6.5 h, peak 340 GB; Epi and Fib are subsets of it
M=/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript
L=$M/figures/umap/extract/logs
mkdir -p $L
while read -r compartment mem hours; do
  [ -z "$compartment" ] && continue
  sbatch --parsable -p general -c 8 --mem=$mem -t $hours -J umap_merged_$compartment -o $L/umap_00_merged_${compartment}_%j.out \
    --wrap "~/bin/R-longleaf -f $M/R/umap_00_merged.R --args $compartment"
done <<'RUNS'
all 512g 24:00:00
Epi 192g 12:00:00
Fib 128g 08:00:00
RUNS

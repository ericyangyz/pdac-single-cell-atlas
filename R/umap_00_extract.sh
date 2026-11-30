#!/bin/bash
# Submit umap_00_extract.R once per unit. Memory from the fig1_00_extract peaks (Zhou, Hwang ~40 GB; the rest <= 20 GB)
M=/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript
L=$M/figures/umap/extract/logs
mkdir -p $L
while read -r unit mem; do
  [ -z "$unit" ] && continue
  sbatch --parsable -p general -c 1 --mem=$mem -t 01:00:00 -J umap_$unit -o $L/umap_00_extract_${unit}_%j.out \
    --wrap "~/bin/R-longleaf -f $M/R/umap_00_extract.R --args $unit"
done <<'UNITS'
UNC-sc 32g
Lin 32g
Elyada 32g
Lee 32g
Moncada 32g
Peng 32g
Werba 32g
Leem 32g
CSY 32g
Zhang 32g
Steele 32g
Grunwald 32g
Zhou 64g
Hwang 64g
UNITS

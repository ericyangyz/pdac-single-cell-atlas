#!/bin/bash
# Submit fig1_00_extract.R once per unit (memory by object size, as in scripts/run_proCAF_pipeline.sh)
M=/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/manuscript
L=$M/figures/fig1/extract/logs
while read -r unit mem; do
  [ -z "$unit" ] && continue
  sbatch --parsable -p general -c 1 --mem=$mem -t 03:00:00 -J fig1_$unit -o $L/fig1_00_extract_${unit}_%j.out \
    --wrap "~/bin/R-longleaf -f $M/R/fig1_00_extract.R --args $unit"
done <<'UNITS'
UNC-sc 32g
Lin 32g
Elyada 32g
Lee 32g
Moncada 32g
Peng 96g
Werba 128g
Leem 128g
CSY 96g
Zhang 96g
Steele 96g
Grunwald 128g
Zhou 300g
Hwang 300g
UNITS

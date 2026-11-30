#!/bin/bash
#SBATCH --job-name=peng_all_epi
#SBATCH --cpus-per-task=1
#SBATCH --mem=64G
#SBATCH --time=08:00:00
#SBATCH --output=/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Peng/PDAC/logs/step4_Epi_%j.out
#SBATCH --error=/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Peng/PDAC/logs/step4_Epi_%j.err
#SBATCH --mail-user=yangy23@ad.unc.edu
#SBATCH --mail-type=FAIL                # email me only if a task fails

# Step 04 (whole dataset) = recluster Epithelial clusters of data/07 -> decoder, VAM, AddModuleScore, plots.
# --- config ------------------------------------------------------------------
SCRIPT_PATH="/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Peng/R/04_Epi_reclustering.R"
LOG_DIR="/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/data_scRNAseq/Peng/PDAC/logs"
mkdir -p "$LOG_DIR"

# --- environment -------------------------------------------------------------
module purge
module load r/4.4.0

# --- run ---------------------------------------------------------------------
echo "=== Step4 Epi (whole dataset) ==="
echo "Started:  $(date)"
echo "Host:     $(hostname)"
echo "Job ID:   ${SLURM_JOB_ID}"

Rscript "$SCRIPT_PATH"
RC=$?

echo "Finished: $(date)"
echo "Exit code: $RC"
exit $RC

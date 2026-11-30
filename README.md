# Tumor and CAF subtype master lists from public PDAC single-cell RNA-seq data

Code, figures and source data for the manuscript (in preparation).

Fifteen public primary PDAC single-cell and single-nucleus RNA-seq datasets (Supplementary Table 1) were annotated one by one. Epithelial cells and CAFs of each dataset were subclustered and called Basal-like or Classical and proCAF or restCAF. Genes differentially expressed between the paired subtypes were ranked by recurrence across datasets into master lists, compared with the SCISSORS top 25 lists by leave-one-out, and used to test tumor-CAF subtype coupling across patients.

## Layout

```
analysis/
  1_round1/<dataset>/          01 load, 02 QC, 03 first-round clustering and annotation
  2_subclusters/<dataset>/     04 subclustering (Fib = CAF, Epi = epithelial), 05 subtype calls, 06 differential expression
  3_master_lists/CAF, tumor/   01 recurrence across datasets, 03 leave-one-out comparison with SCISSORS
  4_coupling/                  01 per-patient table, 02 tests and meta-analysis
  gene_lists/, R_functions/    gene sets and helper read by the scripts above
R/                             figure and supplementary table scripts
figures/                       Figures 1-5 and Supplementary Figures 1-4 (PDF, SVG), legends, source_data/ (one csv per panel)
tables/                        Supplementary Tables 1-3
```

Hwang is annotated as one dataset in `1_round1/` and split into Hwang_U (untreated) and Hwang_T (treated) in `2_subclusters/`.

## Running

Order: `1_round1` (01, 02, 03), `2_subclusters` (04, 05, 06), `3_master_lists` (01, 03), `4_coupling` (01, 02), then `R/` (`*_00_extract.R` and `umap_00_merged.R` first, then `fig*.R`, `supp_*.R` and `supp_tables_docx.py`). Figure 1a was assembled in `figures/fig1/fig1a_flowchart.pptx` from the UMAP cards of `R/fig1a_cards.R`; `figures/fig1/fig1.tex` combines it with panels b and c.

All scripts were run as SLURM jobs on the UNC Longleaf cluster, R scripts with `R -f`, Python with `python -u`. Paths in the scripts are the cluster's absolute paths and need to be changed to a local copy of the data. Raw data are not included; accessions are in Supplementary Table 1.

## Software

R 4.4.0 with Seurat 5.2.0, SeuratObject 5.1.0, SCISSORS 1.2.0 (github.com/jjyeh-unc/SCISSORS, commit 6b381f0), SingleR 2.8.0, celldex 1.16.0, decoderr 0.0.0.9000 (DECODER), VAM 1.1.0, HGNChelper 0.8.15, metafor 4.8.0, harmony 2.0.5, ggplot2 3.5.2, patchwork 1.3.0, scales 1.4.0 and svglite 2.2.1. Python 3 with python-docx for the supplementary tables.

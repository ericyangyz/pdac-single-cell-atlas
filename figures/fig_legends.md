# Figure legends

## Figure 1

**Figure 1 | Study design and cellular composition of 15 primary PDAC single-cell datasets.**
**a** Analysis workflow. Epithelial and CAF subclusters were called within each dataset, and genes differentially expressed between paired subtypes were ranked by recurrence across datasets into master lists. UMAP cards, one per dataset (Peng in front), colored by first-round cell type (as in b) or by subcluster call (grey, not usable; Fig. 3b, 4b).
**b** Cell-type composition of each dataset, ordered by CAF fraction (Hwang U kept next to Hwang T), with the three enriched datasets last; numbers above the bars give total cells. Chan-Seng-Yue was enriched for epithelial cells, Leem profiled non-immune cells only and Grunwald consists of primary CAF cultures. Hwang U and Hwang T, untreated and treated samples; *, single-nucleus RNA-seq; Other, labels found in one dataset only.
**c** Canonical marker expression across cell types. Color, mean across datasets of the within-dataset z-score; dot size, mean percentage of expressing cells; numbers in parentheses, datasets averaged.

## Figure 2

**Figure 2 | Clustering and annotation of CAF subtypes, established in the UNC-sc dataset.**
**a** UMAP of 3,268 UNC-sc CAFs clustered with parameters chosen automatically by SCISSORS (left, 3 clusters) or as in the DeCAF study (k = √n neighbors, resolution 0.2; right, 7 clusters colored by call).
**b** Expression of the most specific gene of each reference list.
**c** Agreement between our clusters (rows, grouped by call) and the published DeCAF labels of the same cells (columns). Color, percentage of each cluster's cells; numbers, cell counts.
**d** Relative module score of each reference list per cluster (cluster mean minus mean across clusters); boxes mark the call, the highest-scoring list. Reference lists are the SCISSORS proCAF, restCAF, apCAF and Perivascular top 25 lists of the DeCAF study.
**e** Number of cluster marker genes in each reference list, used to judge whether a call is supported.

## Figure 3

**Figure 3 | Tumor master list: per-dataset subclusters and leave-one-out comparison with SCISSORS.**
**a** Top, per-dataset steps, shown for Peng. Left, UMAP of all cells (epithelial cells in color). Middle, epithelial cells after subclustering, colored by subcluster call (top; numbers, subclusters) and by patient (bottom). Right, differential expression between usable Basal-like and Classical subclusters gives each dataset a top 100 genes per subtype, ranked by log2 fold change (ranks 1–3 and 100 shown); the master list combines these lists across datasets (Supplementary Fig. 4a). Bottom, epithelial subclusters of the six largest other datasets used to build the list, colored by call (all datasets in Supplementary Fig. 2).
**b** Epithelial cells by subcluster call in each dataset, ordered by Basal-like fraction, with the datasets not used to build the list (†) last; numbers above the bars give epithelial cells. Usable subclusters are those whose relative-score call (Basal-like or Classical) agrees with DECODER. †, not used to build the list; *, single-nucleus RNA-seq.
**c** Leave-one-out comparison with the SCISSORS top 25 lists; each dataset is scored with a master list built without it. Gene share, fraction of list genes detected in ≥20% of cells of the dataset's subclusters of that subtype; separation, gene share minus that in subclusters of the other subtype. Lines join the same dataset; Elyada, the source of the SCISSORS lists, is excluded. P, one-sided paired Wilcoxon signed-rank test (master > SCISSORS).

## Figure 4

**Figure 4 | CAF master list: per-dataset subclusters and leave-one-out comparison with SCISSORS.**
**a** As in Fig. 3a, for CAFs (all datasets in Supplementary Fig. 3; recurrence of the CAF list in Supplementary Fig. 4b).
**b** As in Fig. 3b, for CAF cells, ordered by proCAF fraction († last). Usable subclusters are those whose relative-score call (proCAF or restCAF) agrees with a confident marker-based call (Fig. 2d, e).
**c** As in Fig. 3c, for the CAF master list.

## Figure 5

**Figure 5 | Tumor–CAF subtype coupling across patients.**
**a** Patients (n = 151, 11 datasets) by the majority subtype of their usable tumor cells (Fig. 3b) and the majority subtype of their usable CAFs (color; Fig. 4b); numbers, patients. P, Fisher's exact test stratified by dataset (exact Cochran–Mantel–Haenszel test).
**b** Relative proCAF fraction (the patient's proCAF fraction minus its dataset mean) by tumor subtype; dots colored as in a. P, two-sided Wilcoxon rank-sum test.
**c** Per-dataset Spearman correlation between patient mean tumor score (Basal-like minus Classical genes) and CAF score (proCAF minus restCAF genes), using master lists built without that dataset or the SCISSORS top 25 lists. Lines join the same dataset; Elyada excluded (n = 9). P, one-sided paired Wilcoxon signed-rank test (master > SCISSORS).
**d** Per-dataset correlation using Basal-like and proCAF fractions, master list scores or SCISSORS scores (as in c); numbers in parentheses, patients. Squares (size, patients) with 95% confidence intervals; diamonds, random-effects pooled estimate, with pooled ρ and P above each column. c and d include datasets with ≥4 patients; *, single-nucleus RNA-seq.

## Supplementary tables

**Supplementary Table 1 | Single-cell datasets.**
Fifteen analysis units from 14 published studies; only primary PDAC samples were used (Subset used), except four normal adjacent tissue samples in Zhou. Treated, after neoadjuvant therapy. Dataset, name used in the figures; Study, first author and year of the source publication. Samples, cells, CAFs and epithelial cells are counted after quality control (Supplementary Table 2) and first-round annotation. Hwang U and Hwang T, untreated and treated samples of one study; sc, single-cell RNA-seq; sn and *, single-nucleus RNA-seq.

**Supplementary Table 2 | Cell quality control in each dataset.**
Final thresholds on genes detected per cell (nFeature), UMIs per cell (nCount) and percentage of mitochondrial reads (percent MT); none, no threshold. Median + 3 MAD, the dataset's median plus three median absolute deviations, rounded up. Genes detected in fewer than 3 cells (5 in Chan-Seng-Yue) were removed. UNC-sc and Hwang were used as provided, without further filtering. Doublets were not removed. Hwang U and Hwang T, untreated and treated samples; *, single-nucleus RNA-seq.

**Supplementary Table 3 | Master list genes.**
The 25 genes of each side of the tumor (Basal-like, Classical) and CAF (proCAF, restCAF) master lists, ranked by the number of datasets with the gene in their top 100 (of 12 for tumor and 11 for CAF), then by mean rank (Methods).

## Supplementary figures

**Supplementary Figure 1 | First-round clustering of each dataset and all datasets together.**
**a** UMAP of all cells of each dataset after quality control, colored by first-round cell type; numbers in parentheses, cells. Datasets in the order of Fig. 1b. Other, labels found in one dataset only; Hwang U and Hwang T, untreated and treated samples; *, single-nucleus RNA-seq.
**b** UMAP of the cells of all 15 datasets together after Harmony correction for study, colored by cell type as in a (labels from each dataset's own clustering); number in parentheses, cells.
**c** As in b, colored by dataset.
**d** As in c, without batch correction.

**Supplementary Figure 2 | Epithelial subclusters of each dataset and all datasets together.**
**a** UMAP of the epithelial cells of each dataset after subclustering, colored by subcluster call (as in Fig. 3b); numbers in parentheses, epithelial cells. Grunwald (CAF cultures) has no epithelial cells. *, single-nucleus RNA-seq.
**b** UMAP of the epithelial cells of all 14 datasets in a together after Harmony correction for study, colored by subcluster call as in a (calls from each dataset's own subclustering); number in parentheses, cells.
**c** As in b, colored by dataset.
**d** As in c, without batch correction.

**Supplementary Figure 3 | CAF subclusters of each dataset and all datasets together.**
As in Supplementary Fig. 2, for CAFs (calls as in Fig. 4b). Moncada's 13 CAFs could not be subclustered.

**Supplementary Figure 4 | Master list genes across datasets.**
**a** Top 25 genes of each side of the tumor master list. Bars, number of datasets (of 12) with the gene in their top 100; tiles, its rank there (white, not in the top 100); dots, genes also in the SCISSORS top 25. Datasets as in Fig. 3b.
**b** As in a, for the CAF master list (11 datasets, as in Fig. 4b; dots, genes also in the SCISSORS proCAF and restCAF top 25).

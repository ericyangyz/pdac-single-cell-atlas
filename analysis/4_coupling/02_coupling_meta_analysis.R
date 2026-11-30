# GOAL: Fig 5 tumor-stroma coupling, part 2 of 2
## a: patients by tumor x CAF majority (CMH, stratified by dataset); b: proCAF share minus dataset mean by tumor subtype (Wilcoxon)
## c: master vs SCISSORS rho per unit (paired Wilcoxon); d: forest plot of rho per unit, pooled

# Step 1: Fig 5a, patients by tumor majority x CAF majority (CMH, stratified by dataset)
library(ggplot2)
library(metafor)
library(patchwork)
base <- "/work/users/y/a/yangy23/00_single_cell_RNA/public_scRNA_project/"
out  <- paste0(base, "combined_analysis/output/coupling/02_coupling_meta_analysis/")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
pt <- read.csv(paste0(base, "combined_analysis/output/coupling/01_coupling_patient_table/per_patient.csv"))
short <- c("UNC-sc" = "UNC-sc", "Peng/PDAC" = "Peng", "Werba" = "Werba", "Chan-seng-yue/resectable" = "Chan-Seng-Yue",
           "Zhang/primary" = "Zhang", "Zhou" = "Zhou", "Leem" = "Leem", "Steele/PDAC_subset" = "Steele", "Elyada" = "Elyada",
           "Hwang/untreated" = "Hwang untreated", "Hwang/treated" = "Hwang treated")
pt$dataset <- short[pt$dataset]                                        # short names for the figure
th <- theme_classic(base_size = 7, base_family = "Arial") +
  theme(axis.text = element_text(colour = "black", size = 7), plot.title = element_text(size = 7, hjust = 0.5),
        legend.title = element_blank(), legend.key.size = unit(3, "mm"))
dim(pt); table(pt$dataset)

pt$tumor <- ifelse(pt$basal_frac > 0.5, "Basal-like", "Classical")    # majority of the patient's usable tumor cells
pt$caf   <- ifelse(pt$procaf_frac > 0.5, "proCAF", "restCAF")         # majority of the patient's usable fibroblasts
table(pt$caf, pt$tumor)
cmh <- mantelhaen.test(table(pt$caf, pt$tumor, pt$dataset), exact = TRUE)   # a 2x2 inside each dataset, then combined
cmh$p.value
a <- as.data.frame(table(caf = pt$caf, tumor = pt$tumor))
g_a <- ggplot(a, aes(tumor, Freq, fill = caf)) +
  geom_col(position = "fill", width = 0.6) +                          # stacked to 1 = share of patients
  geom_text(aes(label = Freq), position = position_fill(vjust = 0.5), colour = "white", size = 7 / .pt) +
  scale_fill_manual(values = c(proCAF = "#E74095", restCAF = "#288D92")) +
  labs(x = NULL, y = "Proportion of patients", title = paste0("CMH, p = ", format(signif(cmh$p.value, 2), scientific = FALSE))) + th
length(g_a$layers)

# Step 2: Fig 5b, proCAF share minus dataset mean, by tumor subtype (Wilcoxon)
pt$procaf_rel <- pt$procaf_frac - ave(pt$procaf_frac, pt$dataset)     # proCAF share minus its dataset's mean
w <- wilcox.test(procaf_rel ~ tumor, data = pt)
w$p.value; tapply(pt$procaf_rel, pt$tumor, median)
g_b <- ggplot(pt, aes(tumor, procaf_rel)) +
  geom_boxplot(aes(colour = tumor), outlier.shape = NA, width = 0.6) +
  geom_point(aes(fill = caf), shape = 21, stroke = 0, size = 0.9, position = position_jitter(width = 0.15, height = 0, seed = 1)) +   # fixed seed: same jitter every run
  scale_colour_manual(values = c(`Basal-like` = "#FFA400", Classical = "#0000FF"), guide = "none") +
  scale_fill_manual(values = c(proCAF = "#E74095", restCAF = "#288D92"), guide = "none") +
  labs(x = NULL, y = "proCAF share minus dataset mean", title = paste0("Wilcoxon, p = ", signif(w$p.value, 2))) + th
length(g_b$layers)



# Step 3: Spearman rho per unit, three versions (labels, master scores, SCISSORS scores)
rho_table <- function(x, y, p = pt) {
  res <- data.frame()
  for (d in unique(p$dataset)) {
    s <- p[p$dataset == d, ]                                         # patients of one dataset
    res <- rbind(res, data.frame(dataset = d, n = nrow(s), rho = cor(s[[x]], s[[y]], method = "spearman")))
  }
  res
}
rho <- list(labels   = rho_table("basal_frac", "procaf_frac"),
            master   = rho_table("tum_score_master", "caf_score_master"),
            scissors = rho_table("tum_score_scissors", "caf_score_scissors"))
rho


# Step 4: pooled rho per version (metafor::rma, DerSimonian-Laird); also patients with >= 20 cells in both
pool <- function(r) {
  r <- r[r$n >= 4, ]                                                      # Zhang (3 patients) drops out
  m <- rma(yi = atanh(r$rho), vi = 1.06 / (r$n - 3), method = "DL")      # random effects on Fisher z
  data.frame(datasets = nrow(r), patients = sum(r$n), rho = tanh(m$b[1]), lo = tanh(m$ci.lb), hi = tanh(m$ci.ub), p = m$pval)
}
pooled <- data.frame()
for (v in names(rho)) pooled <- rbind(pooled, data.frame(patients_set = "all", version = v, pool(rho[[v]])))

# sensitivity: only patients with >= 20 usable cells on both sides (06's patient threshold)
pt20  <- pt[pt$n_fib >= 20 & pt$n_epi >= 20, ]
rho20 <- list(labels   = rho_table("basal_frac", "procaf_frac", p = pt20),
              master   = rho_table("tum_score_master", "caf_score_master", p = pt20),
              scissors = rho_table("tum_score_scissors", "caf_score_scissors", p = pt20))
for (v in names(rho20)) pooled <- rbind(pooled, data.frame(patients_set = "min20", version = v, pool(rho20[[v]])))
pooled
write.csv(pooled, paste0(out, "pooled.csv"), row.names = FALSE)


# Step 5: Fig 5c, master vs SCISSORS rho per unit (paired Wilcoxon, no Elyada)
m <- rho$master; s <- rho$scissors                                     # same dataset order
k <- m$n >= 4 & m$dataset != "Elyada"                                  # pooled datasets, minus SCISSORS's home dataset
pw <- wilcox.test(m$rho[k], s$rho[k], paired = TRUE, alternative = "greater", exact = FALSE)
sum(m$rho[k] > s$rho[k]); sum(k); pw$p.value
c_df <- rbind(data.frame(dataset = m$dataset[k], list = "Master",   rho = m$rho[k]),
              data.frame(dataset = s$dataset[k], list = "SCISSORS", rho = s$rho[k]))
c_df$list <- factor(c_df$list, levels = c("SCISSORS", "Master"))       # SCISSORS on the left
g_c <- ggplot(c_df, aes(list, rho, group = dataset)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_line(colour = "grey60", linewidth = 0.3) +                       # one line per dataset
  geom_point(aes(colour = list), size = 1.2) +
  scale_colour_manual(values = c(SCISSORS = "grey60", Master = "#E74095"), guide = "none") +
  labs(x = NULL, y = "Spearman \u03c1 per dataset", title = paste0("Paired Wilcoxon, p = ", signif(pw$p.value, 2))) + th
length(g_c$layers)


# Step 6: Fig 5d, forest plot
vname <- c(labels = "Cluster labels", master = "Master list scores", scissors = "SCISSORS scores")
f <- data.frame()
for (v in names(rho)) f <- rbind(f, data.frame(version = vname[[v]], rho[[v]]))
f <- f[f$n >= 4, ]                                                     # same datasets as the pooling
f$lo <- tanh(atanh(f$rho) - 1.96 * sqrt(1.06 / (f$n - 3)))            # 95% CI of each dataset
f$hi <- tanh(atanh(f$rho) + 1.96 * sqrt(1.06 / (f$n - 3)))
write.csv(f, paste0(out, "rho_per_dataset.csv"), row.names = FALSE)
pl <- pooled[pooled$patients_set == "all", ]
pl$version <- vname[pl$version]
lab <- paste0(pl$version, "\npooled \u03c1 = ", round(pl$rho, 2), ", p = ", signif(pl$p, 2))   # strip titles carry the pooled test
names(lab) <- pl$version
f$row  <- paste0(f$dataset, " (", f$n, ")")
pl$row <- "Pooled"
lv <- c(unique(f$row[order(f$n)]), "Pooled")                           # bottom to top: small datasets, big ones, pooled
f$row  <- factor(f$row, levels = lv)
pl$row <- factor(pl$row, levels = lv)
g_d <- ggplot(f, aes(rho, row)) +
  geom_vline(xintercept = 0, linewidth = 0.25, colour = "grey60") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.3, colour = "grey40") +
  geom_point(aes(size = n), shape = 15, colour = "grey20") +            # square size = patients
  geom_errorbarh(data = pl, aes(xmin = lo, xmax = hi), height = 0, linewidth = 0.4) +
  geom_point(data = pl, shape = 18, size = 2.5) +                        # diamond = pooled
  facet_wrap(~ version, labeller = as_labeller(lab)) +
  scale_size_continuous(range = c(0.6, 2), guide = "none") +
  labs(x = "Spearman \u03c1, Basal-like vs proCAF across patients", y = NULL) + th +
  theme(strip.background = element_blank(), strip.text = element_text(size = 7, face = "bold"))
dim(f); head(f, 3); levels(f$row); length(g_d$layers)


# Step 7: one page (patchwork), 170 mm wide, cairo_pdf
g_a  <- g_a + theme(legend.position = "top")                          # legend above the bars, saves width
page <- free(g_a | g_b | g_c) / g_d + plot_layout(heights = c(1, 1.2)) + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 8, face = "bold"))
cairo_pdf(paste0(out, "fig5.pdf"), width = 170 / 25.4, height = 155 / 25.4, family = "Arial")
print(page)
dev.off()

# Step 8: save the tests behind a, b, c (manuscript/R/fig5.R reads this file)
coupling_tests <- data.frame(panel = c("a", "b", "c"),
                             test = c("Fisher's exact test stratified by dataset (exact CMH)",
                                      "Wilcoxon rank-sum test",
                                      "paired Wilcoxon signed-rank test, one-sided (master > SCISSORS)"),
                             n = c(nrow(pt), nrow(pt), sum(k)),
                             n_of = c("patients", "patients", "datasets"),
                             p = c(cmh$p.value, w$p.value, pw$p.value))
coupling_tests
write.csv(coupling_tests, paste0(out, "tests.csv"), row.names = FALSE)
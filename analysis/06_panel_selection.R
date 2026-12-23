# Step 6. Selection of the long-list models (Long lists 1 and 2), as originally run.
#
# The frozen models in R/panels.R were selected before validation. This script reruns that
# selection from the raw data and compares the result with R/panels.R.
#
# 1. Pre-screen: limma-trend, FGR vs control adjusted for cohort, on Discovery cohorts 1 and 2
#    together with the 51 samples of the Cambridge 20% interim release (17 FGR, 34 controls).
#    Proteins with BH FDR < 0.10 and |log2 fold change| > 0.05, top 200 by FDR.
#    The interim samples were part of this screen in the original analysis: 28 of the 200
#    candidates pass only because of them. They are therefore not independent of the long
#    lists, and the paper also reports validation on the other 205 Cambridge samples
#    (analysis/03_sap_validation.R).
# 2. CPOP (Cross-Platform Omics Prediction) on all pairwise log-ratios of the 200 candidates,
#    trained on cohort 1 and cohort 2 only (alpha = 0.3, n_features = 50). CPOP's internal
#    cross-validation is random, so the seed determines the pairs selected.
#    Long list 1: one CPOP fit, seed 4. Reproduces the paper's 35 pairs and their
#                 coefficients exactly.
#    Long list 2: pairs selected in at least 48 of 50 CPOP fits. The seeds of the original
#                 50 fits were not recorded; with seeds 101-150 (the default of the
#                 original script) all 20 pairs of the paper's Long list 2 are selected,
#                 together with any further pairs reported below.
# The four-protein short lists were selected by multi-objective optimisation; see
# analysis/07_short_lists.R.
#
# Needs the CPOP package (github.com/SydneyBioX/CPOP) and the objects from step 1.
# Takes about 10 minutes with 12 cores. Output: output/selection/
source("R/load_sce.R")
source("R/panels.R")
suppressPackageStartupMessages({
  library(limma)
  library(dplyr)
})
out_dir <- "output/selection"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
n_cores <- max(1, parallel::detectCores() - 2)

# ---- 1. pre-screen ----
m1 <- as.matrix(assay(sce_fgr_cohort1, "logcounts"))
m2 <- as.matrix(assay(sce_fgr_cohort2, "logcounts"))
m3 <- as.matrix(assay(sce_cambridge,   "logcounts"))   # Cambridge 20% interim release
rows <- Reduce(intersect, list(rownames(m1), rownames(m2), rownames(m3)))
X <- cbind(m1[rows, ], m2[rows, ], m3[rows, ])
info <- data.frame(
  cohort = factor(rep(c("Cohort1", "Cohort2", "Cambridge"), c(ncol(m1), ncol(m2), ncol(m3)))),
  label  = factor(c(as.character(sce_fgr_cohort1$Label), as.character(sce_fgr_cohort2$Label),
                    as.character(sce_cambridge$Label)), levels = c("Cohort", "FGR")))
fit <- eBayes(lmFit(X, model.matrix(~ 0 + cohort + label, info)), trend = TRUE)
screen <- topTable(fit, coef = "labelFGR", number = Inf, sort.by = "P")
screen$seqid <- rownames(screen)
candidates <- screen |>
  mutate(fdr = p.adjust(P.Value, "BH")) |>
  filter(fdr < 0.10, abs(logFC) > 0.05) |>
  arrange(fdr) |>
  slice_head(n = 200) |>
  pull(seqid)
stopifnot(length(candidates) == 200)
write.csv(data.frame(rank = seq_along(candidates), seqid = candidates),
          file.path(out_dir, "screen_candidates.csv"), row.names = FALSE)

# ---- 2. CPOP on the candidates (cohort 1 and cohort 2 only) ----
x1 <- t(logcounts(sce_fgr_cohort1[candidates, ]))
x2 <- t(logcounts(sce_fgr_cohort2[candidates, ]))
y1 <- factor(sce_fgr_cohort1$Label, levels = c("Cohort", "FGR"))
y2 <- factor(sce_fgr_cohort2$Label, levels = c("Cohort", "FGR"))
cpop_fit <- function(seed) {
  set.seed(seed)
  suppressWarnings(suppressMessages(
    CPOP::cpop_model(x1 = x1, x2 = x2, y1 = y1, y2 = y2,
                     family = "binomial", alpha = 0.3, n_features = 50)))
}

# Long list 1
ll1 <- cpop_fit(4)
coef_ll1 <- as.data.frame(ll1$coef_tbl)
write.csv(coef_ll1, file.path(out_dir, "long_list_1_coefficients.csv"), row.names = FALSE)
ll1_ok <- setequal(ll1$feature, pairs_long_cpop)

# Long list 2
seeds <- 101:150
runs <- parallel::mclapply(seeds, function(s) cpop_fit(s)$feature, mc.cores = n_cores)
inclusion <- as.data.frame(table(pair = unlist(runs)), stringsAsFactors = FALSE) |>
  rename(inclusion_n = Freq) |>
  arrange(desc(inclusion_n), pair) |>
  mutate(in_long_list_2 = pair %in% pairs_long_top_inclusion)
write.csv(inclusion, file.path(out_dir, "long_list_2_inclusion.csv"), row.names = FALSE)
top <- inclusion$pair[inclusion$inclusion_n >= 48]

# ---- comparison with the frozen models ----
summary <- c(
  sprintf("Pre-screen: %d candidate proteins (Discovery + Cambridge interim release)", length(candidates)),
  sprintf("Long list 1 (seed 4): %d pairs; identical to R/panels.R: %s",
          length(ll1$feature), ll1_ok),
  sprintf("Long list 2 (seeds %d-%d): %d pairs in >= 48 of 50 fits; all %d paper pairs among them: %s; additional pairs: %s",
          min(seeds), max(seeds), length(top), length(pairs_long_top_inclusion),
          all(pairs_long_top_inclusion %in% top),
          if (length(setdiff(top, pairs_long_top_inclusion))) paste(setdiff(top, pairs_long_top_inclusion), collapse = ", ") else "none"))
writeLines(summary, file.path(out_dir, "summary.txt"))
writeLines(summary)
stopifnot(ll1_ok, all(pairs_long_top_inclusion %in% top))

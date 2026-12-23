# Step 2. Every value in manuscript Tables 1-4.
#
# Tables 1-2 (single proteins, two-protein ratios): values from the Singles workbooks
#   (Discovery n = 303, Cambridge n = 256). The direction of each marker is set on Discovery.
# Tables 3-4 (long-list and four-protein models, as pre-specified in the SAP):
#   Cambridge  models fitted once on all Discovery samples, coefficients frozen, applied to
#              Cambridge (independent validation).
#   Discovery  10 x 5-fold stratified cross-validation on the 282 Discovery samples: the
#              panel or pair set is fixed and the model refitted within each fold; each
#              sample's out-of-fold predictions are averaged over the 10 repeats.
# Sensitivity at a target specificity: the highest sensitivity among thresholds whose
# specificity is at least the target, determined within each cohort. PPV and NPV at 3%
# prevalence. AUC 95% CI by DeLong.
# Output: output/tables/tables_1_4.csv
source("R/load_sce.R")
source("R/panel_models.R")
source("R/panels.R")
source("R/workbook_roc.R")
source("R/git_sha.R")
prev <- 0.03
# Operating point at a target specificity: "at_least" (default, used for all tables) = highest
# sensitivity among thresholds with specificity >= target; "closest" = observed specificity
# nearest the target (set threshold_rule before sourcing to compare).
threshold_rule <- if (exists("threshold_rule")) threshold_rule else "at_least"

# ---- metric helpers ----
op_point <- function(y, s, target, rule = threshold_rule) {
  r <- pROC::roc(y, s, levels = c("Cohort", "FGR"), direction = "<", quiet = TRUE)
  t <- data.frame(thr = r$thresholds, spec = r$specificities, sens = r$sensitivities)
  t <- t[is.finite(t$thr), ]
  if (rule == "at_least") {
    t <- t[t$spec >= target - 1e-12, ]; t <- t[order(-t$sens, -t$spec), ][1, ]   # best sens with spec >= target
  } else {
    t <- t[order(abs(t$spec - target), -t$spec, -t$sens), ][1, ]               # observed spec closest to target
  }
  t
}
row_metrics <- function(y, s, target) {
  y <- factor(y, levels = c("Cohort", "FGR"))
  r <- pROC::roc(y, s, levels = c("Cohort", "FGR"), direction = "<", quiet = TRUE)
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  o <- op_point(y, s, target)
  data.frame(auc = ci[2], auc_lo = ci[1], auc_hi = ci[3], sens = o$sens, spec = o$spec,
             ppv = o$sens * prev / (o$sens * prev + (1 - o$spec) * (1 - prev)),
             npv = o$spec * (1 - prev) / (o$spec * (1 - prev) + (1 - o$sens) * prev),
             lr_pos = o$sens / (1 - o$spec), lr_neg = (1 - o$sens) / o$spec)
}

# ---- Tables 1-2 ----
single_results <- run_workbook_roc("data/singles/Single molecule data.xlsx")
ratio_results  <- run_workbook_roc("data/singles/Ratio molecule data.xlsx")

rows <- list()
for (tab in list(list(name = "Table 1", res = single_results), list(name = "Table 2", res = ratio_results))) {
  for (bm in sort(unique(tab$res$discovery_roc_dat$biomarker))) {
    d <- dplyr::filter(tab$res$discovery_roc_dat, biomarker == bm)
    v <- dplyr::filter(tab$res$validation_roc_dat, biomarker == bm)
    sgn <- if (run_roc_safe(d)$pROC_direction == "<") 1 else -1   # direction from Discovery
    for (sp in c(0.90, 0.80)) {
      rows[[length(rows) + 1]] <- cbind(table = tab$name, marker = bm, cohort = "Discovery", n = nrow(d),
                                        target_spec = sp, row_metrics(d$status, sgn * d$score, sp))
      rows[[length(rows) + 1]] <- cbind(table = tab$name, marker = bm, cohort = "Cambridge", n = nrow(v),
                                        target_spec = sp, row_metrics(v$status, sgn * v$score, sp))
    }
  }
}

# ---- Tables 3-4: data ----
lab <- function(sce) setNames(as.character(sce$Label), colnames(sce))
cam <- sce_cambridge_full[, !is.na(sce_cambridge_full$Label)]
X_all   <- t(as.matrix(assay(sce_fgr, "logcounts")));  y_all <- lab(sce_fgr)
cohort  <- setNames(sce_fgr$`Discovery Group`, colnames(sce_fgr))
m_valid <- t(as.matrix(assay(cam, "logcounts")));      y_va  <- lab(cam)
feature_lookup <- read.csv("data/target_map.csv", row.names = 1)
colnames(feature_lookup) <- c("protein", "protein_name")

# fit on `tr` samples, predict `te` (te may be Cambridge via newX / newY)
predict_model <- function(spec, tr, newX, newY) {
  if (spec$type == "pairs") {
    tr1 <- tr[cohort[tr] == "Group 1"]; tr2 <- tr[cohort[tr] == "Group 2"]
    set.seed(123)
    res <- cpop_like_no_fs(pair_strings = spec$ids,
                           train1_mat = X_all[tr1, ], y_tr1 = y_all[tr1],
                           train2_mat = X_all[tr2, ], y_tr2 = y_all[tr2],
                           target_mat = newX, y_target = newY,
                           train_mode = "pooled", model = "glm", intercept = FALSE, verbose = FALSE)
  } else {
    res <- glm_on_protein_set(unname(spec$ids), X_all[tr, ], newX, y_all[tr], newY,
                              feature_lookup = feature_lookup, verbose = FALSE)
  }
  p <- res$predictions; p <- p[p$split == "valid", ]
  setNames(p$p_hat, p$sample_id)
}

models34 <- list(
  list(table = "Table 3", marker = "Long list 1 (CPOP, 35 pairs)",       type = "pairs", ids = pairs_long_cpop),
  list(table = "Table 3", marker = "Long list 2 (top inclusion, 20 pairs)", type = "pairs", ids = pairs_long_top_inclusion),
  list(table = "Table 4", marker = "Short list 1 (inclusion frequency)",  type = "panel", ids = panel_short_frequency),
  list(table = "Table 4", marker = "Short list 2 (biological relevance)", type = "panel", ids = panel_short_literature),
  list(table = "Table 4", marker = "Short list 3 (highest sensitivity)",  type = "panel", ids = panel_short_sensitivity))

n_rep <- 10; k <- 5
for (spec in models34) {
  # Discovery: repeated stratified CV
  oof <- matrix(NA_real_, length(y_all), n_rep, dimnames = list(names(y_all), NULL))
  for (r in seq_len(n_rep)) {
    set.seed(1000 + r)
    folds <- caret::createFolds(factor(y_all), k = k, list = TRUE)
    for (f in folds) {
      te <- names(y_all)[f]; tr <- setdiff(names(y_all), te)
      p <- predict_model(spec, tr, X_all[te, , drop = FALSE], y_all[te])
      oof[names(p), r] <- p
    }
  }
  s_disc <- rowMeans(oof, na.rm = TRUE)
  # Cambridge: model fitted on all Discovery samples
  s_cam <- predict_model(spec, names(y_all), m_valid, y_va)
  for (sp in c(0.90, 0.80)) {
    rows[[length(rows) + 1]] <- cbind(table = spec$table, marker = spec$marker, cohort = "Discovery (CV)",
                                      n = length(s_disc), target_spec = sp, row_metrics(y_all[names(s_disc)], s_disc, sp))
    rows[[length(rows) + 1]] <- cbind(table = spec$table, marker = spec$marker, cohort = "Cambridge",
                                      n = length(s_cam), target_spec = sp, row_metrics(y_va[names(s_cam)], s_cam, sp))
  }
}

out <- do.call(rbind, rows)
num <- vapply(out, is.numeric, logical(1)); out[num] <- lapply(out[num], round, 3)
dir.create("output/tables", showWarnings = FALSE, recursive = TRUE)
write.csv(out, sprintf("output/tables/tables_1_4%s.csv", if (threshold_rule == "at_least") "" else "_closest"), row.names = FALSE)
writeLines(c(paste("git:", git_sha()), capture.output(sessionInfo())), "output/tables/session_info.txt")
print(out, row.names = FALSE)

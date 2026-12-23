# Step 3. Frozen-model validation of the pre-specified models (statistical analysis plan,
# 11 Sep 2025) in the Cambridge cohort, with sensitivity analyses.
#
# Each model is fixed as specified (protein panel or log-ratio pairs), fitted once on all
# Discovery samples as in the paper, and scored on the labelled Cambridge samples.
# Metrics are reported for:
#   all      256 samples (80 FGR / 176 controls)  = SAP validation cohort
#   excl20   205 samples outside the 20% interim release (not used in any model development)
#   interim   51 samples of the 20% interim release (used in CPOP feature screening and in
#             comparing candidate short lists, so not independent)
#
# Output: output/sap_validation/metrics.csv (+ session_info.txt)
source("R/load_sce.R")
source("R/utils_metrics.R")
source("R/panel_models.R")
source("R/panels.R")
source("R/git_sha.R")

prevalence <- 0.03  # population prevalence of birthweight < 3rd centile
out_dir <- "output/sap_validation"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ---- Data ----
lab <- function(sce) setNames(as.character(sce$Label), colnames(sce))
cam <- sce_cambridge_full[, !is.na(sce_cambridge_full$Label)]
stopifnot(ncol(cam) == 256, sum(cam$Label == "FGR") == 80)

m_train  <- t(as.matrix(assay(sce_fgr, "logcounts")));          y_tr_all <- lab(sce_fgr)
m_train1 <- t(as.matrix(assay(sce_fgr_cohort1, "logcounts")));  y_tr1    <- lab(sce_fgr_cohort1)
m_train2 <- t(as.matrix(assay(sce_fgr_cohort2, "logcounts")));  y_tr2    <- lab(sce_fgr_cohort2)
m_valid  <- t(as.matrix(assay(cam, "logcounts")));              y_va_all <- lab(cam)

feature_lookup <- read.csv("data/target_map.csv", row.names = 1)
colnames(feature_lookup) <- c("protein", "protein_name")

interim_ids <- sub("_[0-9]+$", "", colnames(sce_cambridge))
stopifnot(all(interim_ids %in% colnames(cam)))
subsets <- list(
  all     = colnames(cam),
  excl20  = setdiff(colnames(cam), interim_ids),
  interim = interim_ids
)

# ---- Frozen models: predictions on the Cambridge samples ----
valid_preds <- function(res) {
  p <- res$predictions
  p <- p[p$split == "valid", c("sample_id", "y_true", "p_hat")]
  p$y_true <- as.character(p$y_true)
  p
}
fit_pairs <- function(pairs, model = "glm", ...) {
  set.seed(123)
  valid_preds(cpop_like_no_fs(
    pair_strings = pairs,
    train1_mat = m_train1, y_tr1 = y_tr1,
    train2_mat = m_train2, y_tr2 = y_tr2,
    target_mat = m_valid,  y_target = y_va_all,
    train_mode = "pooled", model = model, intercept = FALSE, verbose = FALSE, ...))
}
fit_panel <- function(ids) {
  valid_preds(glm_on_protein_set(
    unname(ids), m_train, m_valid, y_tr_all, y_va_all,
    feature_lookup = feature_lookup, verbose = FALSE))
}

models <- list(
  long_cpop_35pairs            = list(sap = "Long Model 1",  paper = "Table 3, Long list 1",
                                      pred = fit_pairs(pairs_long_cpop)),
  long_top_inclusion_20pairs   = list(sap = "Long Model 2",  paper = "Table 3, Long list 2 (GLM, as computed for the paper)",
                                      pred = fit_pairs(pairs_long_top_inclusion)),
  long_top_inclusion_20pairs_lasso = list(sap = "Long Model 2", paper = "Table 3, Long list 2 as described in the text (LASSO)",
                                      pred = fit_pairs(pairs_long_top_inclusion, model = "glmnet", alpha = 1)),
  short_frequency              = list(sap = "Short Model 2", paper = "Table 4, Short list 1",
                                      pred = fit_panel(panel_short_frequency)),
  short_literature             = list(sap = "Short Model 1", paper = "Table 4, Short list 2",
                                      pred = fit_panel(panel_short_literature)),
  short_sensitivity            = list(sap = "Short Model 3 (as evaluated)", paper = "Table 4, Short list 3",
                                      pred = fit_panel(panel_short_sensitivity)),
  short_sap_doc_model3         = list(sap = "Short Model 3 (as written in SAP)", paper = "not reported",
                                      pred = fit_panel(panel_short_sap_doc_model3))
)

# ---- Metrics ----
# Sensitivity at a fixed specificity is interpolated by pROC::coords (direction "<");
# LR+/LR- and PPV/NPV use that sensitivity and the target specificity.
metrics_one <- function(y, p, spec_targets = c(0.90, 0.80, 0.70)) {
  y <- factor(y, levels = c("Cohort", "FGR"))
  r <- roc_fixed(y, p)
  auc_ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  set.seed(2025)
  s90_ci <- pROC::ci.coords(r, x = 0.90, input = "specificity", ret = "sensitivity",
                            boot.n = 2000, boot.stratified = TRUE, progress = "none")$sensitivity
  row <- data.frame(n = length(y), n_fgr = sum(y == "FGR"),
                    auc = auc_ci[2], auc_lo = auc_ci[1], auc_hi = auc_ci[3],
                    sens90_lo = s90_ci[1], sens90_hi = s90_ci[3])
  for (sp in spec_targets) {
    s <- sens_at_spec(y, p, spec = sp)
    k <- sprintf("%02d", round(100 * sp))
    row[[paste0("sens", k)]]   <- s
    row[[paste0("lr_pos", k)]] <- s / (1 - sp)
    row[[paste0("lr_neg", k)]] <- (1 - s) / sp
    row[[paste0("ppv", k, "_prev3")]] <- s * prevalence / (s * prevalence + (1 - sp) * (1 - prevalence))
    row[[paste0("npv", k, "_prev3")]] <- sp * (1 - prevalence) / (sp * (1 - prevalence) + (1 - s) * prevalence)
  }
  row
}

res <- do.call(rbind, lapply(names(models), function(m) {
  pr <- models[[m]]$pred
  do.call(rbind, lapply(names(subsets), function(s) {
    d <- pr[pr$sample_id %in% subsets[[s]], ]
    cbind(model = m, sap = models[[m]]$sap, paper = models[[m]]$paper,
          cambridge_set = s, metrics_one(d$y_true, d$p_hat))
  }))
}))

num <- vapply(res, is.numeric, logical(1))
res[num] <- lapply(res[num], function(v) round(v, 4))
write.csv(res, file.path(out_dir, "metrics.csv"), row.names = FALSE)
writeLines(c(paste("git:", git_sha()),
             paste("prevalence for PPV/NPV:", prevalence),
             capture.output(sessionInfo())),
           file.path(out_dir, "session_info.txt"))
print(res[, c("model", "cambridge_set", "n", "n_fgr", "auc", "auc_lo", "auc_hi",
              "sens90", "sens90_lo", "sens90_hi", "sens80", "lr_pos90", "ppv90_prev3")])

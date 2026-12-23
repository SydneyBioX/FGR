# Shared metric helpers.
# Convention used everywhere:
#   * labels are a factor (or coercible) whose levels are (control, case), e.g.
#     c("Cohort", "FGR") or c("0", "1"); pass `levels` explicitly if not;
#   * scores are predicted probabilities of the case class, so higher = case and
#     the ROC direction is fixed to "<" (never chosen from the evaluation data).

# ROC curve with fixed level order and direction
roc_fixed <- function(y_true, score, levels = NULL) {
  y_true <- factor(y_true)
  if (is.null(levels)) levels <- levels(y_true)
  stopifnot(length(levels) == 2)
  pROC::roc(response = y_true, predictor = as.numeric(score),
            levels = levels, direction = "<", quiet = TRUE)
}

# Sensitivity at a fixed specificity (default 90%), interpolated by pROC::coords
sens_at_spec <- function(y_true, score, spec = 0.90, levels = NULL) {
  roc_obj <- roc_fixed(y_true, score, levels)
  as.numeric(pROC::coords(roc_obj, x = spec, input = "specificity",
                          ret = "sensitivity", transpose = FALSE)$sensitivity)
}

get_sens90 <- function(y_true, y_prob, spec = 0.90, levels = NULL) {
  sens_at_spec(y_true, y_prob, spec = spec, levels = levels)
}

# AUC
get_auc <- function(y_true, y_prob, levels = NULL) {
  as.numeric(pROC::auc(roc_fixed(y_true, y_prob, levels)))
}

# Spearman correlation between predicted probabilities and the 0/1 outcome
# (used as a "transferability" score in the exploratory scripts)
get_transferability <- function(prob1, prob2) {
  cor(prob1, prob2, method = "spearman", use = "complete.obs")
}

# Models for the short and long lists:
#   glm_on_protein_set()  logistic regression on a protein panel, trained on Discovery
#   cpop_like_no_fs()     GLM / glmnet on fixed log-ratio pairs (no feature selection)

# ---------- Common helpers ----------
.safe_div <- function(num, den) ifelse(den > 0, num / den, NA_real_)

.metrics_at_threshold <- function(y_true, p_hat, thr, pos_level) {
  if (is.na(thr)) {
    return(list(
      threshold = NA_real_, acc = NA_real_, sens = NA_real_, spec = NA_real_,
      ppv = NA_real_, npv = NA_real_, lr_pos = NA_real_, lr_neg = NA_real_,
      tp = NA_real_, fp = NA_real_, tn = NA_real_, fn = NA_real_,
      prevalence = NA_real_
    ))
  }
  y_true <- droplevels(y_true)
  levs <- levels(y_true)
  neg  <- setdiff(levs, pos_level)[1]
  keep <- !is.na(y_true) & !is.na(p_hat)
  y_   <- y_true[keep]
  p_   <- p_hat[keep]
  y_hat <- factor(ifelse(p_ >= thr, pos_level, neg), levels = levs)
  
  tp <- sum(y_ == pos_level & y_hat == pos_level)
  fp <- sum(y_ != pos_level & y_hat == pos_level)
  tn <- sum(y_ != pos_level & y_hat != pos_level)
  fn <- sum(y_ == pos_level & y_hat != pos_level)
  n  <- tp + fp + tn + fn
  
  sens <- .safe_div(tp, tp + fn)
  spec <- .safe_div(tn, tn + fp)
  ppv  <- .safe_div(tp, tp + fp)
  npv  <- .safe_div(tn, tn + fn)
  lr_p <- ifelse((1 - spec) > 0, sens / (1 - spec), Inf)
  lr_n <- ifelse(spec > 0, (1 - sens) / spec, NA_real_)
  
  list(
    threshold = thr,
    acc = .safe_div(tp + tn, n),
    sens = sens, spec = spec,
    ppv = ppv, npv = npv, lr_pos = lr_p, lr_neg = lr_n,
    tp = tp, fp = fp, tn = tn, fn = fn,
    prevalence = .safe_div(tp + fn, n)
  )
}

# Robust operating point: aim for specificity >= target; fallback via quantile on negatives
get_op_point <- function(y_true, p_hat, target_spec = 0.80, pos_level = levels(y_true)[2]) {
  y_true <- droplevels(y_true)
  stopifnot(length(levels(y_true)) == 2)
  pos <- pos_level
  neg <- setdiff(levels(y_true), pos)[1]
  
  keep <- !is.na(y_true) & !is.na(p_hat)
  y_   <- y_true[keep]
  p_   <- p_hat[keep]
  
  thr <- se <- sp <- NA_real_
  
  if (requireNamespace("pROC", quietly = TRUE)) {
    roc <- try(suppressWarnings(pROC::roc(y_, p_, levels = levels(y_true), direction = "<", quiet = TRUE)), silent = TRUE)
    if (!inherits(roc, "try-error") && !is.null(roc)) {
      spv <- roc$specificities
      thv <- roc$thresholds
      sev <- roc$sensitivities
      idx <- which(spv >= target_spec)
      if (length(idx) > 0) {
        j <- idx[which.min(spv[idx] - target_spec)]
        thr <- thv[j]; se <- sev[j]; sp <- spv[j]
      }
    }
  }
  
  if (is.na(thr)) {
    neg_scores <- p_[y_ == neg]
    if (length(neg_scores) > 0) {
      thr <- unname(stats::quantile(neg_scores, probs = target_spec, type = 8, na.rm = TRUE))
      m <- .metrics_at_threshold(y_, p_, thr, pos)
      se <- m$sens; sp <- m$spec
    }
  }
  
  list(threshold = thr, sens = se, spec = sp)
}

## Short lists
glm_on_protein_set <- function(
    proteins, train_mat, valid_mat, y_tr_all, y_va_all,
    feature_lookup = NULL,
    threshold = 0.5,
    rename_features_to = c("none", "names", "ids"),
    output_feature_labels = c("both", "names", "ids", "id_name"),
    return_fit = FALSE, return_design = FALSE, verbose = TRUE
) {
  `%||%` <- function(a, b) if (!is.null(a) && !all(is.na(a))) a else b
  
  stopifnot(is.character(proteins))
  rename_features_to    <- match.arg(rename_features_to)
  output_feature_labels <- match.arg(output_feature_labels)
  
  if (is.null(feature_lookup))
    stop("feature_lookup is required (with columns: protein, protein_name).")
  stopifnot(all(c("protein","protein_name") %in% names(feature_lookup)))
  feature_lookup <- unique(feature_lookup[, c("protein","protein_name")])
  
  tokens <- unique(proteins)
  
  id_hit    <- feature_lookup$protein[match(tokens, feature_lookup$protein)]
  name_hit  <- feature_lookup$protein[match(tokens, feature_lookup$protein_name)]
  mapped_ids <- ifelse(!is.na(id_hit), id_hit, name_hit)
  present_ids <- unique(stats::na.omit(mapped_ids))
  present_ids <- intersect(present_ids, intersect(colnames(train_mat), colnames(valid_mat)))
  
  if (verbose) message(sprintf("Requested: %d | Present (after mapping): %d",
                               length(tokens), length(present_ids)))
  if (!length(present_ids))
    stop("None of the requested features were found in the matrices (after ID/Name mapping).", call. = FALSE)
  
  x_tr <- train_mat[, present_ids, drop = FALSE]
  x_va <- valid_mat[, present_ids, drop = FALSE]
  
  if (rename_features_to != "none") {
    if (rename_features_to == "names") {
      newn <- feature_lookup$protein_name[match(colnames(x_tr), feature_lookup$protein)]
      newn[is.na(newn) | newn == ""] <- colnames(x_tr)[is.na(newn) | newn == ""]
      colnames(x_tr) <- colnames(x_va) <- newn
    } else if (rename_features_to == "ids") {
      ids <- feature_lookup$protein[match(colnames(x_tr), feature_lookup$protein)]
      ids[is.na(ids) | ids == ""] <- colnames(x_tr)[is.na(ids) | ids == ""]
      colnames(x_tr) <- colnames(x_va) <- ids
    }
  }
  
  align_labels <- function(X, y) if (!is.null(names(y))) y[rownames(X)] else y
  y_tr <- factor(align_labels(x_tr, y_tr_all))
  if (nlevels(y_tr) != 2L) stop("Training labels must have exactly 2 levels.")
  pos  <- levels(y_tr)[2]
  y_va <- factor(align_labels(x_va, y_va_all), levels = levels(y_tr))
  
  keep_tr <- !is.na(y_tr); keep_va <- !is.na(y_va)
  x_tr <- x_tr[keep_tr, , drop = FALSE]; y_tr <- y_tr[keep_tr]
  x_va <- x_va[keep_va, , drop = FALSE]; y_va <- y_va[keep_va]
  
  dat_tr <- data.frame(x_tr, .y = y_tr, check.names = FALSE)
  fit    <- stats::glm(.y ~ ., data = dat_tr, family = stats::binomial())
  
  # predictions
  p_tr <- as.numeric(stats::predict(fit, newdata = as.data.frame(x_tr), type = "response"))
  p_va <- as.numeric(stats::predict(fit, newdata = as.data.frame(x_va), type = "response"))
  
  # AUC (valid only)
  auc <- if (requireNamespace("pROC", quietly = TRUE)) {
    roc <- suppressWarnings(pROC::roc(y_va, p_va, levels = levels(y_va), direction = "<", quiet = TRUE))
    if (is.null(roc)) NA_real_ else as.numeric(roc$auc)
  } else NA_real_
  
  # robust OPs and metrics (train & valid)
  op90_tr <- get_op_point(y_tr, p_tr, 0.90, pos_level = pos)
  op80_tr <- get_op_point(y_tr, p_tr, 0.80, pos_level = pos)
  op90_va <- get_op_point(y_va, p_va, 0.90, pos_level = pos)
  op80_va <- get_op_point(y_va, p_va, 0.80, pos_level = pos)
  
  m_main_tr <- .metrics_at_threshold(y_tr, p_tr, threshold,        pos)
  m_90_tr   <- .metrics_at_threshold(y_tr, p_tr, op90_tr$threshold, pos)
  m_80_tr   <- .metrics_at_threshold(y_tr, p_tr, op80_tr$threshold, pos)
  
  m_main_va <- .metrics_at_threshold(y_va, p_va, threshold,        pos)
  m_90_va   <- .metrics_at_threshold(y_va, p_va, op90_va$threshold, pos)
  m_80_va   <- .metrics_at_threshold(y_va, p_va, op80_va$threshold, pos)
  
  # feature bookkeeping
  used <- data.frame(current = colnames(x_tr), stringsAsFactors = FALSE)
  used$protein      <- feature_lookup$protein[match(used$current, feature_lookup$protein)]
  used$protein_name <- feature_lookup$protein_name[match(used$current, feature_lookup$protein)]
  idx_by_name <- is.na(used$protein)
  if (any(idx_by_name)) {
    id2 <- feature_lookup$protein[match(used$current[idx_by_name], feature_lookup$protein_name)]
    nm2 <- feature_lookup$protein_name[match(id2, feature_lookup$protein)]
    used$protein[idx_by_name]      <- id2
    used$protein_name[idx_by_name] <- nm2
  }
  feature_label <- switch(
    output_feature_labels,
    "ids"     = used$protein,
    "names"   = used$protein_name %||% used$protein,
    "id_name" = paste0(used$protein, " (", used$protein_name %||% used$protein, ")"),
    "both"    = paste0(used$protein_name %||% used$protein, " (", used$protein, ")")
  )
  
  .mk_row <- function(split, m_main, m_90, m_80) {
    tibble::tibble(
      split        = split,
      n_train      = nrow(x_tr),
      n_val        = nrow(x_va),
      n_feat       = ncol(x_tr),
      threshold    = as.numeric(m_main$threshold),
      acc          = as.numeric(m_main$acc),
      sens         = as.numeric(m_main$sens),
      spec         = as.numeric(m_main$spec),
      ppv          = as.numeric(m_main$ppv),
      npv          = as.numeric(m_main$npv),
      lr_pos       = as.numeric(m_main$lr_pos),
      lr_neg       = as.numeric(m_main$lr_neg),
      prevalence   = as.numeric(m_main$prevalence),
      tp = as.numeric(m_main$tp), fp = as.numeric(m_main$fp),
      tn = as.numeric(m_main$tn), fn = as.numeric(m_main$fn),
      auc          = as.numeric(if (split == "valid") auc else NA_real_),
      thr_at_90    = as.numeric(m_90$threshold),
      sens_at_90   = as.numeric(m_90$sens),
      spec_at_90   = as.numeric(m_90$spec),
      ppv_at_90    = as.numeric(m_90$ppv),
      npv_at_90    = as.numeric(m_90$npv),
      lr_pos_at_90 = as.numeric(m_90$lr_pos),
      lr_neg_at_90 = as.numeric(m_90$lr_neg),
      thr_at_80    = as.numeric(m_80$threshold),
      sens_at_80   = as.numeric(m_80$sens),
      spec_at_80   = as.numeric(m_80$spec),
      ppv_at_80    = as.numeric(m_80$ppv),
      npv_at_80    = as.numeric(m_80$npv),
      lr_pos_at_80 = as.numeric(m_80$lr_pos),
      lr_neg_at_80 = as.numeric(m_80$lr_neg),
      feats_used_ids   = paste0(used$protein, collapse = ":"),
      feats_used_names = paste0(used$protein_name, collapse = ":"),
      feats_used_label = paste0(feature_label, collapse = ":"),
      feats_missing    = paste0(setdiff(tokens, union(colnames(train_mat), colnames(valid_mat))), collapse = ":")
    )
  }
  
  res <- dplyr::bind_rows(
    .mk_row("train", m_main_tr, m_90_tr, m_80_tr),
    .mk_row("valid", m_main_va, m_90_va, m_80_va)
  )
  
  # predictions tables (both splits)
  levs <- levels(y_tr); neg_tr <- setdiff(levs, pos)[1]
  yhat_tr <- factor(ifelse(p_tr >= threshold, pos, neg_tr), levels = levs)
  pred_train <- tibble::tibble(sample_id = rownames(x_tr), split = "train",
                               y_true = y_tr, p_hat = p_tr, y_hat = yhat_tr)
  
  levs_v <- levels(y_va); neg_v <- setdiff(levs_v, pos)[1]
  yhat_va <- factor(ifelse(p_va >= threshold, pos, neg_v), levels = levs_v)
  pred_valid <- tibble::tibble(sample_id = rownames(x_va), split = "valid",
                               y_true = y_va, p_hat = p_va, y_hat = yhat_va)
  
  out <- list(
    metrics     = res,
    predictions = dplyr::bind_rows(pred_train, pred_valid)
  )
  if (return_fit)    out$fit <- fit
  if (return_design) out$x   <- list(train = x_tr, valid = x_va)
  out
}


## Long list 
cpop_like_no_fs <- function(
    pair_strings,
    train1_mat, y_tr1,
    train2_mat, y_tr2,
    target_mat, y_target = NULL,
    model      = c("glmnet", "glm"),
    train_mode = c("avg_models", "pooled"),
    combine    = c("avg_prob", "avg_logit", "avg_coef"),
    intercept  = TRUE,
    alpha      = 0.5, nfolds = 5,
    seed       = NULL,
    threshold  = 0.5,
    return_fit = FALSE,
    return_design = FALSE,
    verbose    = TRUE
) {
  if (!is.null(seed)) set.seed(seed)
  model      <- match.arg(model)
  train_mode <- match.arg(train_mode)
  combine    <- match.arg(combine)
  
  build_design <- function(mat, pairs) {
    plist <- strsplit(pairs, "--", fixed = TRUE)
    ids   <- unique(unlist(plist, use.names = FALSE))
    miss  <- setdiff(ids, colnames(mat))
    if (length(miss)) stop("Missing IDs in matrix colnames: ", paste(miss, collapse = ", "))
    Z <- vapply(plist, function(p) mat[, p[1]] - mat[, p[2]], FUN.VALUE = numeric(nrow(mat)))
    Z <- as.data.frame(Z, check.names = FALSE)
    colnames(Z) <- pairs
    rownames(Z) <- rownames(mat)
    Z
  }
  
  align_labels <- function(X, y) {
    if (!is.null(rownames(X)) && !is.null(names(y)) && all(rownames(X) %in% names(y))) {
      y[rownames(X)]
    } else {
      y
    }
  }
  
  logit    <- function(p) log(p/(1-p))
  invlogit <- function(z) 1/(1+exp(-z))
  
  safe_auc <- function(y_true, p_hat, lev) {
    if (!requireNamespace("pROC", quietly = TRUE)) return(NA_real_)
    keep <- !is.na(y_true) & !is.na(p_hat)
    y_ <- droplevels(factor(y_true[keep], levels = lev))
    p_ <- p_hat[keep]
    if (length(unique(y_)) < 2) return(NA_real_)
    roc_obj <- try(
      suppressWarnings(pROC::roc(response = y_, predictor = p_, levels = lev, direction = "<", quiet = TRUE)),
      silent = TRUE
    )
    if (inherits(roc_obj, "try-error") || is.null(roc_obj)) return(NA_real_)
    as.numeric(pROC::auc(roc_obj))
  }
  
  X1 <- build_design(train1_mat, pair_strings)
  X2 <- build_design(train2_mat, pair_strings)
  Xt <- build_design(target_mat,  pair_strings)
  
  safe_names <- make.names(colnames(X1), unique = TRUE)
  name_map <- tibble::tibble(feature_orig = colnames(X1), feature_safe = safe_names)
  colnames(X1) <- name_map$feature_safe
  colnames(X2) <- name_map$feature_safe
  colnames(Xt) <- name_map$feature_safe
  
  y_tr1 <- factor(align_labels(X1, y_tr1)); stopifnot(nlevels(y_tr1) == 2)
  y_tr2 <- factor(align_labels(X2, y_tr2)); stopifnot(nlevels(y_tr2) == 2)
  lev <- union(levels(y_tr1), levels(y_tr2))
  y_tr1 <- factor(y_tr1, levels = lev)
  y_tr2 <- factor(y_tr2, levels = lev)
  pos <- lev[2]
  if (!is.null(y_target)) y_target <- factor(align_labels(Xt, y_target), levels = lev)
  
  coef_table <- NULL
  p1 <- p2 <- p <- rep(NA_real_, nrow(Xt))
  fit_tr1 <- fit_tr2 <- fit_pool <- NULL
  
  # ---- Train models + target probs ----
  if (train_mode == "avg_models") {
    if (model == "glm") {
      df1 <- data.frame(y = y_tr1, X1, check.names = TRUE)
      df2 <- data.frame(y = y_tr2, X2, check.names = TRUE)
      fml <- if (intercept) y ~ . else y ~ . - 1
      
      fit_tr1 <- stats::glm(fml, data = df1, family = stats::binomial())
      fit_tr2 <- stats::glm(fml, data = df2, family = stats::binomial())
      p1 <- as.numeric(stats::predict(fit_tr1, newdata = Xt, type = "response"))
      p2 <- as.numeric(stats::predict(fit_tr2, newdata = Xt, type = "response"))
      
      c1 <- tibble::tibble(feature_safe = names(stats::coef(fit_tr1)), coef_1 = unname(stats::coef(fit_tr1)))
      c2 <- tibble::tibble(feature_safe = names(stats::coef(fit_tr2)), coef_2 = unname(stats::coef(fit_tr2)))
      coef_table <- dplyr::full_join(c1, c2, by = "feature_safe") |>
        dplyr::mutate(
          coef_1 = dplyr::coalesce(coef_1, 0),
          coef_2 = dplyr::coalesce(coef_2, 0),
          coef_avg = (coef_1 + coef_2)/2
        ) |>
        dplyr::left_join(name_map, by = "feature_safe") |>
        dplyr::mutate(feature_id = dplyr::coalesce(feature_orig, feature_safe)) |>
        dplyr::select(feature_id, feature_safe, coef_1, coef_2, coef_avg)
      
      p <- switch(
        combine,
        "avg_prob"  = (p1 + p2)/2,
        "avg_logit" = invlogit((logit(p1) + logit(p2))/2),
        "avg_coef"  = {
          b0   <- if (intercept) coef_table$coef_avg[coef_table$feature_safe == "(Intercept)"] else 0
          beta <- coef_table[coef_table$feature_safe != "(Intercept)", c("feature_safe","coef_avg")]
          lin  <- as.numeric(b0 + as.matrix(Xt[, beta$feature_safe, drop = FALSE]) %*% beta$coef_avg)
          1/(1+exp(-lin))
        }
      )
      
    } else {
      stopifnot(requireNamespace("glmnet", quietly = TRUE))
      y1n <- as.integer(y_tr1 == pos)
      y2n <- as.integer(y_tr2 == pos)
      
      fit_tr1 <- glmnet::cv.glmnet(
        as.matrix(X1), y1n, family = "binomial",
        alpha = alpha, nfolds = nfolds,
        intercept = intercept, standardize = FALSE
      )
      fit_tr2 <- glmnet::cv.glmnet(
        as.matrix(X2), y2n, family = "binomial",
        alpha = alpha, nfolds = nfolds,
        intercept = intercept, standardize = FALSE
      )
      p1 <- as.numeric(predict(fit_tr1, newx = as.matrix(Xt), s = "lambda.min", type = "response"))
      p2 <- as.numeric(predict(fit_tr2, newx = as.matrix(Xt), s = "lambda.min", type = "response"))
      
      coef_at <- function(cvfit) {
        cf <- as.matrix(glmnet::coef.glmnet(cvfit$glmnet.fit, s = cvfit$lambda.min))
        tibble::tibble(feature_safe = rownames(cf), coef = as.numeric(cf[,1]))
      }
      
      b1 <- coef_at(fit_tr1) |> dplyr::rename(coef_1 = coef)
      b2 <- coef_at(fit_tr2) |> dplyr::rename(coef_2 = coef)
      coef_table <- dplyr::full_join(b1, b2, by = "feature_safe") |>
        dplyr::mutate(
          coef_1 = dplyr::coalesce(coef_1, 0),
          coef_2 = dplyr::coalesce(coef_2, 0),
          coef_avg = (coef_1 + coef_2)/2
        ) |>
        dplyr::left_join(name_map, by = "feature_safe") |>
        dplyr::mutate(feature_id = dplyr::coalesce(feature_orig, feature_safe)) |>
        dplyr::select(feature_id, feature_safe, coef_1, coef_2, coef_avg)
      
      p <- switch(
        combine,
        "avg_prob"  = (p1 + p2)/2,
        "avg_logit" = invlogit((logit(p1) + logit(p2))/2),
        "avg_coef"  = {
          b0   <- if (intercept) coef_table$coef_avg[coef_table$feature_safe == "(Intercept)"] else 0
          beta <- coef_table[coef_table$feature_safe != "(Intercept)", c("feature_safe","coef_avg")]
          lin  <- as.numeric(b0 + as.matrix(Xt[, beta$feature_safe, drop = FALSE]) %*% beta$coef_avg)
          1/(1+exp(-lin))
        }
      )
    }
    
  } else { # pooled
    if (model == "glm") {
      y_pool <- factor(c(as.character(y_tr1), as.character(y_tr2)), levels = lev)
      X_pool <- rbind(X1, X2)
      dfp    <- data.frame(y = y_pool, X_pool, check.names = TRUE)
      fml    <- if (intercept) y ~ . else y ~ . - 1
      
      fit_pool <- stats::glm(fml, data = dfp, family = stats::binomial())
      p <- as.numeric(stats::predict(fit_pool, newdata = Xt, type = "response"))
      
      coef_table <- tibble::tibble(
        feature_safe = names(stats::coef(fit_pool)),
        coef_pool    = unname(stats::coef(fit_pool))
      ) |>
        dplyr::left_join(name_map, by = "feature_safe") |>
        dplyr::mutate(feature_id = dplyr::coalesce(feature_orig, feature_safe)) |>
        dplyr::select(feature_id, feature_safe, coef_pool)
      
    } else {
      stopifnot(requireNamespace("glmnet", quietly = TRUE))
      y_pool <- factor(c(as.character(y_tr1), as.character(y_tr2)), levels = lev)
      ypn    <- as.integer(y_pool == pos)
      X_pool <- rbind(X1, X2)
      
      fit_pool <- glmnet::cv.glmnet(
        as.matrix(X_pool), ypn, family = "binomial",
        alpha = alpha, nfolds = nfolds,
        intercept = intercept, standardize = FALSE
      )
      p <- as.numeric(predict(fit_pool, newx = as.matrix(Xt), s = "lambda.min", type = "response"))
      
      cf <- as.matrix(glmnet::coef.glmnet(fit_pool$glmnet.fit, s = fit_pool$lambda.min))
      coef_table <- tibble::tibble(
        feature_safe = rownames(cf),
        coef_pool = as.numeric(cf[,1])
      ) |>
        dplyr::left_join(name_map, by = "feature_safe") |>
        dplyr::mutate(feature_id = dplyr::coalesce(feature_orig, feature_safe)) |>
        dplyr::select(feature_id, feature_safe, coef_pool)
    }
  }
  
  rows_metrics <- list()
  rows_preds   <- list()
  
  # ---- VALID/TARGET split ----
  if (!is.null(y_target)) {
    auc_val <- safe_auc(y_target, p, lev)
    
    op90_va <- get_op_point(y_target, p, 0.90, pos_level = pos)
    op80_va <- get_op_point(y_target, p, 0.80, pos_level = pos)
    m_main_va <- .metrics_at_threshold(y_target, p, threshold,         pos)
    m_90_va   <- .metrics_at_threshold(y_target, p, op90_va$threshold, pos)
    m_80_va   <- .metrics_at_threshold(y_target, p, op80_va$threshold, pos)
    
    rows_metrics[["valid"]] <- tibble::tibble(
      split = "valid",
      n_tr1 = nrow(X1), n_tr2 = nrow(X2), n_target = nrow(Xt), n_pairs = ncol(X1),
      threshold = as.numeric(m_main_va$threshold),
      acc = as.numeric(m_main_va$acc), sens = as.numeric(m_main_va$sens), spec = as.numeric(m_main_va$spec),
      ppv = as.numeric(m_main_va$ppv), npv = as.numeric(m_main_va$npv),
      lr_pos = as.numeric(m_main_va$lr_pos), lr_neg = as.numeric(m_main_va$lr_neg),
      prevalence = as.numeric(m_main_va$prevalence),
      tp = as.numeric(m_main_va$tp), fp = as.numeric(m_main_va$fp),
      tn = as.numeric(m_main_va$tn), fn = as.numeric(m_main_va$fn),
      auc = as.numeric(auc_val),
      thr_at_90 = as.numeric(m_90_va$threshold), sens_at_90 = as.numeric(m_90_va$sens), spec_at_90 = as.numeric(m_90_va$spec),
      ppv_at_90 = as.numeric(m_90_va$ppv), npv_at_90 = as.numeric(m_90_va$npv),
      lr_pos_at_90 = as.numeric(m_90_va$lr_pos), lr_neg_at_90 = as.numeric(m_90_va$lr_neg),
      thr_at_80 = as.numeric(m_80_va$threshold), sens_at_80 = as.numeric(m_80_va$sens), spec_at_80 = as.numeric(m_80_va$spec),
      ppv_at_80 = as.numeric(m_80_va$ppv), npv_at_80 = as.numeric(m_80_va$npv),
      lr_pos_at_80 = as.numeric(m_80_va$lr_pos), lr_neg_at_80 = as.numeric(m_80_va$lr_neg)
    )
    
    neg <- setdiff(lev, pos)[1]
    yhat_va <- factor(ifelse(p >= threshold, pos, neg), levels = lev)
    rows_preds[["valid"]] <- tibble::tibble(
      sample_id = rownames(Xt), split = "valid",
      y_true = y_target, p_hat = p, y_hat = yhat_va
    )
  }
  
  # ---- TRAIN split(s) ----
  if (train_mode == "pooled") {
    y_pool <- factor(c(as.character(y_tr1), as.character(y_tr2)), levels = lev)
    X_pool <- rbind(X1, X2)
    
    if (model == "glm") {
      p_pool <- as.numeric(stats::predict(fit_pool, newdata = X_pool, type = "response"))
    } else {
      p_pool <- as.numeric(predict(fit_pool, newx = as.matrix(X_pool), s = "lambda.min", type = "response"))
    }
    
    auc_tr <- safe_auc(y_pool, p_pool, lev)
    
    op90_tr <- get_op_point(y_pool, p_pool, 0.90, pos_level = pos)
    op80_tr <- get_op_point(y_pool, p_pool, 0.80, pos_level = pos)
    m_main_tr <- .metrics_at_threshold(y_pool, p_pool, threshold,         pos)
    m_90_tr   <- .metrics_at_threshold(y_pool, p_pool, op90_tr$threshold, pos)
    m_80_tr   <- .metrics_at_threshold(y_pool, p_pool, op80_tr$threshold, pos)
    
    rows_metrics[["train"]] <- tibble::tibble(
      split = "train",
      n_tr1 = nrow(X1), n_tr2 = nrow(X2), n_target = nrow(Xt), n_pairs = ncol(X1),
      threshold = as.numeric(m_main_tr$threshold),
      acc = as.numeric(m_main_tr$acc), sens = as.numeric(m_main_tr$sens), spec = as.numeric(m_main_tr$spec),
      ppv = as.numeric(m_main_tr$ppv), npv = as.numeric(m_main_tr$npv),
      lr_pos = as.numeric(m_main_tr$lr_pos), lr_neg = as.numeric(m_main_tr$lr_neg),
      prevalence = as.numeric(m_main_tr$prevalence),
      tp = as.numeric(m_main_tr$tp), fp = as.numeric(m_main_tr$fp),
      tn = as.numeric(m_main_tr$tn), fn = as.numeric(m_main_tr$fn),
      auc = as.numeric(auc_tr),
      thr_at_90 = as.numeric(m_90_tr$threshold), sens_at_90 = as.numeric(m_90_tr$sens), spec_at_90 = as.numeric(m_90_tr$spec),
      ppv_at_90 = as.numeric(m_90_tr$ppv), npv_at_90 = as.numeric(m_90_tr$npv),
      lr_pos_at_90 = as.numeric(m_90_tr$lr_pos), lr_neg_at_90 = as.numeric(m_90_tr$lr_neg),
      thr_at_80 = as.numeric(m_80_tr$threshold), sens_at_80 = as.numeric(m_80_tr$sens), spec_at_80 = as.numeric(m_80_tr$spec),
      ppv_at_80 = as.numeric(m_80_tr$ppv), npv_at_80 = as.numeric(m_80_tr$npv),
      lr_pos_at_80 = as.numeric(m_80_tr$lr_pos), lr_neg_at_80 = as.numeric(m_80_tr$lr_neg)
    )
    
    neg <- setdiff(lev, pos)[1]
    yhat_tr <- factor(ifelse(p_pool >= threshold, pos, neg), levels = lev)
    rows_preds[["train"]] <- tibble::tibble(
      sample_id = rownames(X_pool), split = "train",
      y_true = y_pool, p_hat = p_pool, y_hat = yhat_tr
    )
    
  } else { # avg_models
    # train1
    p_tr1 <- if (model == "glm") {
      as.numeric(stats::predict(fit_tr1, newdata = X1, type = "response"))
    } else {
      as.numeric(predict(fit_tr1, newx = as.matrix(X1), s = "lambda.min", type = "response"))
    }
    
    auc_tr1 <- safe_auc(y_tr1, p_tr1, lev)
    
    op90_tr1 <- get_op_point(y_tr1, p_tr1, 0.90, pos_level = pos)
    op80_tr1 <- get_op_point(y_tr1, p_tr1, 0.80, pos_level = pos)
    m_main_tr1 <- .metrics_at_threshold(y_tr1, p_tr1, threshold,          pos)
    m_90_tr1   <- .metrics_at_threshold(y_tr1, p_tr1, op90_tr1$threshold, pos)
    m_80_tr1   <- .metrics_at_threshold(y_tr1, p_tr1, op80_tr1$threshold, pos)
    
    rows_metrics[["train1"]] <- tibble::tibble(
      split = "train1",
      n_tr1 = nrow(X1), n_tr2 = nrow(X2), n_target = nrow(Xt), n_pairs = ncol(X1),
      threshold = as.numeric(m_main_tr1$threshold),
      acc = as.numeric(m_main_tr1$acc), sens = as.numeric(m_main_tr1$sens), spec = as.numeric(m_main_tr1$spec),
      ppv = as.numeric(m_main_tr1$ppv), npv = as.numeric(m_main_tr1$npv),
      lr_pos = as.numeric(m_main_tr1$lr_pos), lr_neg = as.numeric(m_main_tr1$lr_neg),
      prevalence = as.numeric(m_main_tr1$prevalence),
      tp = as.numeric(m_main_tr1$tp), fp = as.numeric(m_main_tr1$fp),
      tn = as.numeric(m_main_tr1$tn), fn = as.numeric(m_main_tr1$fn),
      auc = as.numeric(auc_tr1),
      thr_at_90 = as.numeric(m_90_tr1$threshold), sens_at_90 = as.numeric(m_90_tr1$sens), spec_at_90 = as.numeric(m_90_tr1$spec),
      ppv_at_90 = as.numeric(m_90_tr1$ppv), npv_at_90 = as.numeric(m_90_tr1$npv),
      lr_pos_at_90 = as.numeric(m_90_tr1$lr_pos), lr_neg_at_90 = as.numeric(m_90_tr1$lr_neg),
      thr_at_80 = as.numeric(m_80_tr1$threshold), sens_at_80 = as.numeric(m_80_tr1$sens), spec_at_80 = as.numeric(m_80_tr1$spec),
      ppv_at_80 = as.numeric(m_80_tr1$ppv), npv_at_80 = as.numeric(m_80_tr1$npv),
      lr_pos_at_80 = as.numeric(m_80_tr1$lr_pos), lr_neg_at_80 = as.numeric(m_80_tr1$lr_neg)
    )
    
    neg <- setdiff(lev, pos)[1]
    yhat_tr1 <- factor(ifelse(p_tr1 >= threshold, pos, neg), levels = lev)
    rows_preds[["train1"]] <- tibble::tibble(
      sample_id = rownames(X1), split = "train1",
      y_true = y_tr1, p_hat = p_tr1, y_hat = yhat_tr1
    )
    
    # train2
    p_tr2 <- if (model == "glm") {
      as.numeric(stats::predict(fit_tr2, newdata = X2, type = "response"))
    } else {
      as.numeric(predict(fit_tr2, newx = as.matrix(X2), s = "lambda.min", type = "response"))
    }
    
    auc_tr2 <- safe_auc(y_tr2, p_tr2, lev)
    
    op90_tr2 <- get_op_point(y_tr2, p_tr2, 0.90, pos_level = pos)
    op80_tr2 <- get_op_point(y_tr2, p_tr2, 0.80, pos_level = pos)
    m_main_tr2 <- .metrics_at_threshold(y_tr2, p_tr2, threshold,          pos)
    m_90_tr2   <- .metrics_at_threshold(y_tr2, p_tr2, op90_tr2$threshold, pos)
    m_80_tr2   <- .metrics_at_threshold(y_tr2, p_tr2, op80_tr2$threshold, pos)
    
    rows_metrics[["train2"]] <- tibble::tibble(
      split = "train2",
      n_tr1 = nrow(X1), n_tr2 = nrow(X2), n_target = nrow(Xt), n_pairs = ncol(X1),
      threshold = as.numeric(m_main_tr2$threshold),
      acc = as.numeric(m_main_tr2$acc), sens = as.numeric(m_main_tr2$sens), spec = as.numeric(m_main_tr2$spec),
      ppv = as.numeric(m_main_tr2$ppv), npv = as.numeric(m_main_tr2$npv),
      lr_pos = as.numeric(m_main_tr2$lr_pos), lr_neg = as.numeric(m_main_tr2$lr_neg),
      prevalence = as.numeric(m_main_tr2$prevalence),
      tp = as.numeric(m_main_tr2$tp), fp = as.numeric(m_main_tr2$fp),
      tn = as.numeric(m_main_tr2$tn), fn = as.numeric(m_main_tr2$fn),
      auc = as.numeric(auc_tr2),
      thr_at_90 = as.numeric(m_90_tr2$threshold), sens_at_90 = as.numeric(m_90_tr2$sens), spec_at_90 = as.numeric(m_90_tr2$spec),
      ppv_at_90 = as.numeric(m_90_tr2$ppv), npv_at_90 = as.numeric(m_90_tr2$npv),
      lr_pos_at_90 = as.numeric(m_90_tr2$lr_pos), lr_neg_at_90 = as.numeric(m_90_tr2$lr_neg),
      thr_at_80 = as.numeric(m_80_tr2$threshold), sens_at_80 = as.numeric(m_80_tr2$sens), spec_at_80 = as.numeric(m_80_tr2$spec),
      ppv_at_80 = as.numeric(m_80_tr2$ppv), npv_at_80 = as.numeric(m_80_tr2$npv),
      lr_pos_at_80 = as.numeric(m_80_tr2$lr_pos), lr_neg_at_80 = as.numeric(m_80_tr2$lr_neg)
    )
    
    yhat_tr2 <- factor(ifelse(p_tr2 >= threshold, pos, neg), levels = lev)
    rows_preds[["train2"]] <- tibble::tibble(
      sample_id = rownames(X2), split = "train2",
      y_true = y_tr2, p_hat = p_tr2, y_hat = yhat_tr2
    )
  }
  
  metrics_tbl <- dplyr::bind_rows(rows_metrics)
  pred_tbl    <- dplyr::bind_rows(rows_preds)
  
  out <- list(metrics = metrics_tbl, predictions = pred_tbl)
  
  if (return_fit) {
    if (train_mode == "avg_models") {
      out$fit_tr1 <- fit_tr1
      out$fit_tr2 <- fit_tr2
    } else {
      out$fit_pool <- fit_pool
    }
  }
  
  if (return_design) {
    out$design <- list(X_train1 = X1, X_train2 = X2, X_target = Xt)
  }
  
  if (verbose) {
    msg <- sprintf(
      "[%s/%s] n_pairs=%d  AUC(valid)=%.3f  Sens@90(valid)=%.3f  PPV@90(valid)=%.3f  LR+@90(valid)=%.2f",
      model, train_mode, ncol(X1),
      ifelse("valid" %in% metrics_tbl$split, metrics_tbl$auc[metrics_tbl$split == "valid"][1], NA_real_),
      ifelse("valid" %in% metrics_tbl$split, metrics_tbl$sens_at_90[metrics_tbl$split == "valid"][1], NA_real_),
      ifelse("valid" %in% metrics_tbl$split, metrics_tbl$ppv_at_90[metrics_tbl$split == "valid"][1], NA_real_),
      ifelse("valid" %in% metrics_tbl$split, metrics_tbl$lr_pos_at_90[metrics_tbl$split == "valid"][1], NA_real_)
    )
    message(msg)
  }
  
  out
}

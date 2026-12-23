# Single-protein and ratio ROC data from the Singles workbooks (Tables 1-2, Figs 2-3).
# Each workbook has one sheet per marker: columns 2-3 hold Discovery control / FGR values,
# columns 10-11 Validation (Cambridge) control / FGR values. The direction of each marker
# (higher or lower in FGR) is set on Discovery and carried to Validation.
suppressPackageStartupMessages({
  library(readxl)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(pROC)
})

read_biomarker_workbook <- function(file_path) {
  sheet_names <- excel_sheets(file_path)
  
  map_dfr(sheet_names, function(sheet) {
    read_excel(file_path, sheet = sheet, col_names = FALSE) |>
      slice(-1) |>
      transmute(
        biomarker = sheet,
        discovery_cohort = suppressWarnings(as.numeric(...2)),
        discovery_fgr = suppressWarnings(as.numeric(...3)),
        validation_cohort = suppressWarnings(as.numeric(...10)),
        validation_fgr = suppressWarnings(as.numeric(...11))
      )
  })
}

make_roc_data <- function(dat, cohort_col, fgr_col) {
  dat |>
    transmute(
      biomarker,
      Cohort = {{ cohort_col }},
      FGR = {{ fgr_col }}
    ) |>
    pivot_longer(
      cols = c(Cohort, FGR),
      names_to = "status",
      values_to = "score"
    ) |>
    filter(!is.na(score))
}

# Direction is chosen on the Discovery data ("Higher"/"Lower in FGR") and must be
# passed in (fixed_direction = "<" or ">") when scoring Validation data.
run_roc_safe <- function(roc_dat, fixed_direction = NULL) {
  if (!is.null(fixed_direction)) {
    roc_obj <- roc(
      response = roc_dat$status,
      predictor = roc_dat$score,
      levels = c("Cohort", "FGR"),
      direction = fixed_direction,
      quiet = TRUE
    )
    return(list(
      roc = roc_obj,
      auc = as.numeric(auc(roc_obj)),
      direction = ifelse(fixed_direction == "<", "Higher in FGR", "Lower in FGR"),
      pROC_direction = fixed_direction
    ))
  }
  roc_raw <- roc(
    response = roc_dat$status,
    predictor = roc_dat$score,
    levels = c("Cohort", "FGR"),
    direction = "<",
    quiet = TRUE
  )
  
  auc_raw <- as.numeric(auc(roc_raw))
  
  if (auc_raw < 0.5) {
    roc_obj <- roc(
      response = roc_dat$status,
      predictor = roc_dat$score,
      levels = c("Cohort", "FGR"),
      direction = ">",
      quiet = TRUE
    )
    direction <- "Lower in FGR"
  } else {
    roc_obj <- roc_raw
    direction <- "Higher in FGR"
  }
  
  list(
    roc = roc_obj,
    auc = as.numeric(auc(roc_obj)),
    direction = direction,
    pROC_direction = roc_obj$direction
  )
}

# fixed_directions: optional named vector (biomarker -> "<" / ">") from Discovery
summarise_auc_by_biomarker <- function(roc_dat, fixed_directions = NULL) {
  roc_dat |>
    group_by(biomarker) |>
    group_modify(~ {
      res <- run_roc_safe(.x, if (is.null(fixed_directions)) NULL else fixed_directions[[.y$biomarker]])
      tibble(
        auc = res$auc,
        direction = res$direction,
        pROC_direction = res$pROC_direction
      )
    }) |>
    ungroup()
}

# Long-format ROC data (biomarker, status, score) for Discovery and Validation
run_workbook_roc <- function(file_path) {
  biomarker_data <- read_biomarker_workbook(file_path)
  list(data = biomarker_data,
       discovery_roc_dat  = make_roc_data(biomarker_data, discovery_cohort, discovery_fgr),
       validation_roc_dat = make_roc_data(biomarker_data, validation_cohort, validation_fgr))
}

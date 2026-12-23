# Generic loader for discovery-style SOMAscan Excel exports
load_sce_from_excel <- function(path,
                                # columns in the *metadata* (left block before protein info)
                                label_col       = "Label",
                                # column with class labels
                                label_levels    = c("Cohort", "FGR"),
                                # order matters; 2nd = positive
                                positive_level  = "FGR",
                                # currently unused: the positive class is label_levels[2]
                                group_col       = NULL,
                                # e.g., "Discovery Group" (optional)
                                group_keep      = NULL,
                                # e.g., c("Group 1") or c("Group 1","Group 2")
                                sample_id_col   = c("SampleId", "SampleID"),
                                # sample filtering
                                deleted_samples = character(),
                                # vector of SampleIds to remove
                                # internals / heuristics
                                header_markers  = c("SampleID", "PlateID"),
                                # used to detect the header row
                                conflict_mode = "drop"  # or "prefer_positive" / "prefer_control"
                                )
                                {
                                  library(readxl)
                                  library(dplyr)
                                  library(stringr)
                                  library(SingleCellExperiment)
                                  library(scater)
                                  
                                  # ---------- helpers ----------
                                  first_blank_row_after <- function(df, start_row) {
                                    blanks <- which(apply(df, 1, \(row) all(is.na(row))))
                                    blanks <- blanks[blanks > start_row]
                                    if (length(blanks) > 0)
                                      blanks[1] - 1
                                    else
                                      nrow(df)
                                  }
                                  first_nonempty_col_above <- function(df, end_row) {
                                    which(colSums(!is.na(df[seq_len(end_row), , drop = FALSE])) > 0)[1]
                                  }
                                  normalize_meta_names <- function(x) {
                                    x <- trimws(gsub("\\s+", " ", as.character(x)))
                                    x <- gsub("^SampleID$", "SampleId", x, ignore.case = TRUE)
                                    x <- gsub("^PlateID$", "PlateId", x, ignore.case = TRUE)
                                    x <- gsub("^Case\\s*CONTROL$", "Label", x, ignore.case = TRUE)
                                    x
                                  }
                                  
                                  original <- read_excel(path, col_names = FALSE)
                                  
                                  # detect header row/blocks (as you had)
                                  header_row_idx <- which(apply(original, 1, \(row) any(grepl(
                                    paste(header_markers, collapse = "|"), row, ignore.case = TRUE
                                  ))))[1]
                                  stopifnot(!is.na(header_row_idx))
                                  
                                  protein_info_end_row   <- header_row_idx - 1L
                                  metadata_start_row     <- header_row_idx + 1L
                                  metadata_end_row       <- first_blank_row_after(original, metadata_start_row)
                                  protein_info_start_col <- first_nonempty_col_above(original, protein_info_end_row)
                                  
                                  # metadata header + block
                                  meta_header <- as.character(unlist(original[header_row_idx, 1:(protein_info_start_col - 1L)]))
                                  meta_header <- normalize_meta_names(meta_header)
                                  
                                  metadata_all <- as.data.frame(original[metadata_start_row:metadata_end_row, 1:length(meta_header)], stringsAsFactors = FALSE)
                                  colnames(metadata_all) <- meta_header
                                  
                                  # sample id column
                                  sid_col <- sample_id_col[sample_id_col %in% names(metadata_all)][1]
                                  if (is.na(sid_col))
                                    stop("Could not find a sample ID column. Tried: ",
                                         paste(sample_id_col, collapse = ", "))
                                  sid_vec <- as.character(metadata_all[[sid_col]])
                                  
                                  # --- FILTER SampleType FIRST ---
                                  keep_idx <- rep(TRUE, nrow(metadata_all))
                                  if ("SampleType" %in% names(metadata_all)) {
                                    st_norm  <- tolower(trimws(as.character(metadata_all$SampleType)))
                                    keep_idx <- !is.na(st_norm) &
                                      st_norm == "sample"
                                  }
                                  metadata <- metadata_all[keep_idx, , drop = FALSE]
                                  rownames(metadata) <- metadata[[sid_col]]
                                  
                                  # ensure plain data.frame (tibbles ignore rownames<-)
                                  protein_info_raw <- as.data.frame(original[1:protein_info_end_row, protein_info_start_col:ncol(original), drop = FALSE],
                                                                    stringsAsFactors = FALSE,
                                                                    check.names = FALSE)
                                  
                                  # safer normaliser: lowercase + trim + drop spaces/underscores only
                                  .norm <- function(x) {
                                    x <- trimws(as.character(x))
                                    x <- iconv(x, to = "ASCII//TRANSLIT")
                                    tolower(gsub("[_\\s]+", "", x, perl = TRUE))
                                  }
                                  
                                  # define in-scope BEFORE usage
                                  desired_protein_info_row_names <- c(
                                    "SeqId",
                                    "SeqIdVersion",
                                    "SomaId",
                                    "TargetFullName",
                                    "Target",
                                    "UniProt",
                                    "EntrezGeneID",
                                    "EntrezGeneSymbol",
                                    "Organism",
                                    "Units",
                                    "Type",
                                    "Dilution",
                                    "PlateScale_Reference",
                                    "CalReference",
                                    "Cal_PLT19834",
                                    "ColCheck",
                                    "CalQcRatio_PLT19834_200170",
                                    "QcReference_200170",
                                    "Cal_PLT19833",
                                    "CalQcRatio_PLT19833_200170",
                                    "Cal_PLT19898",
                                    "CalQcRatio_PLT19898_200170"
                                  )
                                  
                                  # ensure plain data.frame (tibbles ignore rownames<-)
                                  protein_info_raw <- as.data.frame(protein_info_raw,
                                                                    stringsAsFactors = FALSE,
                                                                    check.names = FALSE)
                                  
                                  use_col1_as_rownames <- FALSE
                                  if (ncol(protein_info_raw) >= 1) {
                                    col1_vals_raw <- as.vector(protein_info_raw[[1]])
                                    frac_match <- mean(.norm(col1_vals_raw) %in% .norm(desired_protein_info_row_names),
                                                       na.rm = TRUE)
                                    
                                    if (is.finite(frac_match) &&
                                        frac_match >= 0.5) {
                                      rn <- trimws(as.character(col1_vals_raw))
                                      na_or_empty <- is.na(rn) |
                                        rn == ""
                                      if (any(na_or_empty))
                                        rn[na_or_empty] <- paste0("V", seq_len(sum(na_or_empty)))
                                      rownames(protein_info_raw) <- make.unique(rn)
                                      protein_info_raw <- protein_info_raw[, -1, drop = FALSE]
                                      use_col1_as_rownames <- TRUE
                                    }
                                  }
                                  
                                  # fallback if 1st col not used and rownames are trivial
                                  if (!use_col1_as_rownames &&
                                      (is.null(rownames(protein_info_raw)) ||
                                       all(rownames(protein_info_raw) == "") ||
                                       (all(grepl(
                                         "^\\d+$", rownames(protein_info_raw)
                                       )) &&
                                       identical(as.integer(
                                         rownames(protein_info_raw)
                                       ), seq_len(
                                         nrow(protein_info_raw)
                                       ))))) {
                                    if (nrow(protein_info_raw) == length(desired_protein_info_row_names)) {
                                      rownames(protein_info_raw) <- desired_protein_info_row_names
                                    } else {
                                      warning(
                                        sprintf(
                                          "Protein info rows (%d) != desired default names (%d). Using generic V1..Vn.",
                                          nrow(protein_info_raw),
                                          length(desired_protein_info_row_names)
                                        )
                                      )
                                      rownames(protein_info_raw) <- paste0("V", seq_len(nrow(protein_info_raw)))
                                    }
                                  }
                                  
                                  # now transpose
                                  protein_info <- as.data.frame(t(protein_info_raw), stringsAsFactors = FALSE)
                                  
                                  # final row names preference
                                  if ("SeqId" %in% names(protein_info)) {
                                    rownames(protein_info) <- make.unique(trimws(as.character(protein_info$SeqId)))
                                  } else {
                                    rownames(protein_info) <- make.unique(rownames(protein_info))
                                  }
                                  
                                  # Determine the measurement start column for anml
                                  meas_start_col <- protein_info_start_col
                                  if (use_col1_as_rownames) {
                                    meas_start_col <- protein_info_start_col + 1L
                                  }
                                  
                                  # expression matrix (proteins x samples)
                                  anml <- apply(original[metadata_start_row:metadata_end_row, meas_start_col:ncol(original), drop = FALSE], 2, function(x)
                                    suppressWarnings(as.numeric(x)))
                                  anml <- t(anml)
                                  
                                  # Align rownames and filter
                                  rownames(anml) <- rownames(protein_info)
                                  colnames(anml) <- sid_vec               # unfiltered metadata order
                                  anml <- anml[, keep_idx, drop = FALSE]  # SampleType == "Sample" filter
                                  
                                  # Sanity check
                                  stopifnot(identical(colnames(anml), rownames(metadata)))
                                  
                                  # build SCE
                                  sce <- SingleCellExperiment(
                                    assays  = list(counts = anml),
                                    rowData = protein_info,
                                    colData = metadata
                                  )
                                  
                                  # ---------- label collapsing with configurable positive ----------
                                  collapse_labels <- function(sce,
                                                              label_col,
                                                              label_levels,
                                                              # c(<control>, <disease>)
                                                              positive_level,
                                                              # one of label_levels: "FGR" or "Preeclampsia"
                                                              control_aliases   = c("control", "cohort"),
                                                              fgr_aliases       = c("fgr"),
                                                              pe_aliases        = c("preeclampsia"),
                                                              conflict_cp       = c("prefer_positive", "prefer_control", "drop"),
                                                              drop_other_positive = TRUE,
                                                              # drop the *other* disease if present
                                                              overwrite_label_col = TRUE) {
                                    conflict_cp <- match.arg(conflict_cp)
                                    stopifnot(length(label_levels) == 2, positive_level %in% label_levels)
                                    stopifnot(label_col %in% colnames(colData(sce)))
                                    
                                    control_level <- label_levels[1]
                                    disease_level <- label_levels[2]          # the “candidate” disease in label_levels
                                    pos_level     <- positive_level            # which disease we want as positive
                                    
                                    # Choose which alias set is POSITIVE, and which is "other" disease
                                    pos_aliases   <- if (tolower(pos_level) == "preeclampsia")
                                      pe_aliases
                                    else
                                      fgr_aliases
                                    other_aliases <- if (tolower(pos_level) == "preeclampsia")
                                      fgr_aliases
                                    else
                                      pe_aliases
                                    
                                    # Normalize strings like "FGR/ Preeclampsia" -> "fgr/preeclampsia"
                                    raw  <- as.character(colData(sce)[[label_col]])
                                    norm <- raw |>
                                      gsub("\\s*/\\s*", "/", x = _) |>
                                      gsub("\\s+", "", x = _) |>
                                      tolower()
                                    
                                    has_any <- function(keys) {
                                      if (length(keys) == 0)
                                        return(rep(FALSE, length(norm)))
                                      grepl(paste(keys, collapse = "|"), norm)
                                    }
                                    
                                    is_control <- has_any(control_aliases)
                                    is_pos     <- has_any(pos_aliases)
                                    is_other   <- has_any(other_aliases)
                                    
                                    out    <- rep(NA_character_, length(norm))
                                    reason <- rep("unmapped", length(norm))
                                    
                                    # Optionally drop the “other” disease entirely (e.g., drop FGR when PE is positive)
                                    drop_idx <- if (drop_other_positive)
                                      is_other
                                    else
                                      rep(FALSE, length(norm))
                                    reason[drop_idx] <- "other-disease->drop"
                                    
                                    # Control only
                                    idx <- is_control &
                                      !is_pos & !drop_idx
                                    out[idx]    <- control_level
                                    reason[idx] <- "control"
                                    
                                    # Positive only (chosen disease)
                                    idx <- is_pos &
                                      !is_control & !drop_idx
                                    out[idx]    <- pos_level
                                    reason[idx] <- "positive"
                                    
                                    # Control + Positive conflict (no “other”)
                                    idx <- is_control &
                                      is_pos & !drop_idx
                                    if (any(idx)) {
                                      if (conflict_cp == "prefer_positive") {
                                        out[idx]    <- pos_level
                                        reason[idx] <- "control+positive->positive"
                                      } else if (conflict_cp == "prefer_control") {
                                        out[idx]    <- control_level
                                        reason[idx] <- "control+positive->control"
                                      } else {
                                        reason[idx] <- "control+positive->drop"  # leave NA
                                      }
                                    }
                                    
                                    # Final collapsed factor strictly follows c(control, pos_level)
                                    sce$Label_collapsed <- factor(out, levels = c(control_level, pos_level))
                                    sce$Label_reason    <- factor(reason)
                                    
                                    keep_idx   <- !is.na(sce$Label_collapsed)
                                    sce_kept   <- sce[, keep_idx, drop = FALSE]
                                    sce_dropped <- sce[, !keep_idx |
                                                         drop_idx, drop = FALSE]
                                    
                                    # Overwrite the original label in kept (optional)
                                    if (overwrite_label_col &&
                                        ncol(sce_kept) > 0) {
                                      colData(sce_kept)[[label_col]] <- droplevels(sce_kept$Label_collapsed)
                                    }
                                    
                                    # Add binary (0 = control_level, 1 = pos_level)
                                    bin_col <- paste0(label_col, "_Binary")
                                    if (ncol(sce_kept) > 0) {
                                      sce_kept[[bin_col]] <- factor(ifelse(sce_kept[[label_col]] == pos_level, "1", "0"),
                                                                    levels = c("0", "1"))
                                    }
                                    
                                    list(raw     = sce,
                                         kept    = sce_kept,
                                         dropped = sce_dropped)
                                  }
                                  
                                  # ---- apply collapsing and enforce binary from positive_level ----
                                  if (!is.null(label_col) &&
                                      label_col %in% colnames(colData(sce))) {
                                    # choose your positive each time you call: "FGR" or "Preeclampsia"
                                    positive_level <- label_levels[2]  # or override per-call
                                    
                                    sce_label <- collapse_labels(
                                      sce,
                                      label_col          = label_col,
                                      label_levels       = label_levels,
                                      # c(control, other-disease)
                                      positive_level     = positive_level,
                                      # "FGR" or "Preeclampsia"
                                      conflict_cp        = conflict_mode,
                                      drop_other_positive = TRUE
                                    )
                                    
                                    sce <- sce_label$kept
                                    sce[[label_col]] <- factor(sce[[label_col]], levels = c(label_levels[1], positive_level))
                                    sce <- sce[, !is.na(sce[[label_col]]), drop = FALSE]
                                    
                                    bin_col <- paste0(label_col, "_Binary")
                                    sce[[bin_col]] <- factor(ifelse(sce[[label_col]] == positive_level, "1", "0"), levels = c("0", "1"))
                                  }
                                  
                                  # ---------- optional group filtering ----------
                                  if (!is.null(group_col)) {
                                    if (!group_col %in% colnames(colData(sce))) {
                                      stop(sprintf("Group column '%s' not found in metadata.", group_col))
                                    }
                                    if (!is.null(group_keep)) {
                                      sce <- sce[, sce[[group_col]] %in% group_keep, drop = FALSE]
                                    }
                                  }
                                  
                                  # ---------- optional sample removal ----------
                                  if (length(deleted_samples)) {
                                    sce <- sce[, !(sce[[sid_col]] %in% deleted_samples), drop = FALSE]
                                  }
                                  
                                  # normalize once
                                  sce <- logNormCounts(sce)
                                  # assay(sce) <- assay(sce, "logcounts")   # replace default assay with logcounts
                                  
                                  sce
                                }
                                
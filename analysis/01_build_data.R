# Step 1. Build the analysis objects from the raw SomaScan exports.
#   output/sce/sce_fgr.rds            Discovery (cohorts 1 and 2), FGR vs control:
#                                     282 samples (cohort 1: 126, cohort 2: 156)
#   output/sce/sce_cambridge.rds      Cambridge, 20% interim release (51 samples)
#   output/sce/sce_cambridge_full.rds Cambridge, full release: 311 rows, of which 256 are
#                                     labelled control (176) or FGR (80) = validation cohort
# The objects contain participant-level data and stay in output/ (not in git).
source("R/sce_from_excel.R")  # load_sce_from_excel()

out_dir <- "output/sce"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
discovery_xlsx <- "data/Discovery Cohort 7000 plex.anmlSMP_Data with Maternal Characteristics.xlsx"
cambridge_xlsx <- "data/cambridge/JK-SS-2476148_v4.1_EDTAPlasma.hybNorm.medNormInt.plateScale.calibrate.anmlQC.qcCheck.anmlSMP_20%_POPS.xlsx"
deleted_samples <- c("141_A", "72_A", "158_A")  # removed by the study team

sce_fgr <- load_sce_from_excel(
  path = discovery_xlsx,
  group_col = "Discovery Group",
  group_keep = c("Group 1", "Group 2"),
  deleted_samples = deleted_samples,
  label_col = "Label",
  label_levels = c("Cohort", "FGR"))

sce_cambridge <- load_sce_from_excel(
  path = cambridge_xlsx,
  label_col = "Label",
  label_levels = c("Cohort", "FGR"))

# ---- Cambridge, full release ----
# Labels come from the 100% maternal-characteristics sheet; anything other than
# Cohort / FGR (stillbirths, and buffer, QC and calibrator wells) gets Label = NA.
cambridge_adat  <- "data/cambridge/SS-2476148_v4.1_EDTAPlasma.hybNorm.medNormInt.plateScale.calibrate.anmlQC.qcCheck.anmlSMP.adat"
cambridge_label <- "data/cambridge/100% Maternal Characteristics_POPS_SS2476148.xlsx"

cambridge_full <- SomaDataIO::read_adat(cambridge_adat)
feat_info <- SomaDataIO::getAnalyteInfo(cambridge_full)
feats     <- cambridge_full[, colnames(cambridge_full) %in% feat_info$AptName]  # samples x features

id_clean <- trimws(as.character(cambridge_full$SubjectID))
na_or_blank <- is.na(id_clean) | id_clean == ""
id_clean[na_or_blank] <- paste0("NA_", seq_len(sum(na_or_blank)))
id_clean <- make.unique(id_clean, sep = "_dup")
rownames(feats) <- id_clean
colnames(feats) <- as.character(feat_info$SeqId)

row_info <- feat_info[match(colnames(feats), feat_info$SeqId), , drop = FALSE]
rownames(row_info) <- colnames(feats)

labels <- readxl::read_excel(cambridge_label)[, c("study_code", "Case  CONTROL...2")]
colnames(labels) <- c("ID", "Label")
labels <- dplyr::filter(dplyr::mutate(labels, ID = trimws(as.character(ID))), !is.na(ID) & ID != "")

meta <- cambridge_full[, !colnames(cambridge_full) %in% feat_info$AptName]
meta <- dplyr::left_join(dplyr::mutate(meta, SubjectID = trimws(as.character(SubjectID))),
                         labels, by = c("SubjectID" = "ID"))
meta$Label <- factor(ifelse(meta$Label %in% c("Cohort", "FGR"), meta$Label, NA))
rownames(meta) <- id_clean

sce_cambridge_full <- SingleCellExperiment(
  assays  = list(counts = t(as.matrix(feats))),
  rowData = row_info,
  colData = meta)
sce_cambridge_full <- scuttle::logNormCounts(sce_cambridge_full)

stopifnot(ncol(sce_fgr) == 282,
          sum(sce_fgr$`Discovery Group` == "Group 1") == 126,
          ncol(sce_cambridge) == 51,
          sum(sce_cambridge_full$Label == "FGR", na.rm = TRUE) == 80,
          sum(sce_cambridge_full$Label == "Cohort", na.rm = TRUE) == 176)

saveRDS(sce_fgr,          file.path(out_dir, "sce_fgr.rds"))
saveRDS(sce_cambridge,    file.path(out_dir, "sce_cambridge.rds"))
saveRDS(sce_cambridge_full, file.path(out_dir, "sce_cambridge_full.rds"))

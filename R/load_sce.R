# Load the analysis objects built by analysis/01_build_data.R and split Discovery
# into its two cohorts.
library(SingleCellExperiment)
sce_fgr            <- readRDS("output/sce/sce_fgr.rds")             # Discovery, 282 samples
sce_cambridge      <- readRDS("output/sce/sce_cambridge.rds")       # Cambridge 20% interim release (51)
sce_cambridge_full <- readRDS("output/sce/sce_cambridge_full.rds")  # Cambridge full release; 256 labelled

sce_fgr_cohort1 <- sce_fgr[, sce_fgr$`Discovery Group` == "Group 1"]
sce_fgr_cohort2 <- sce_fgr[, sce_fgr$`Discovery Group` == "Group 2"]

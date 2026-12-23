# Reproduce every table, figure and statistical test in the manuscript from the raw data.
#   Rscript run_all.R               # steps 1-5
#   Rscript run_all.R --selection   # also step 6: rerun the long-list selection (needs CPOP)
# Run from the repository root, with the input files listed in data/manifest.csv in data/
# (see data/README.md).
#
# 1. check the input files against their recorded MD5 checksums
# 2. analysis/01_build_data.R     raw exports      -> output/sce/*.rds
# 3. analysis/02_paper_tables.R   Tables 1-4       -> output/tables/tables_1_4.csv
#    analysis/03_sap_validation.R SAP validation   -> output/sap_validation/metrics.csv
#    analysis/04_paper_figures.R  Figs 1-5, Extended Data Figs 1-5, DeLong tests -> output/figures/
#    analysis/05_tables_xlsx.R    Tables 1-4 as a formatted workbook -> output/tables/Tables_1-4.xlsx
#    analysis/06_panel_selection.R long-list selection, compared with R/panels.R (optional)
#    analysis/07_short_lists.R    short lists derived from the MOO output, compared with R/panels.R
# 4. if output/ already held results, compare the new tables with them
# Each step runs in a fresh R session.

run <- function(script, label, args = character(0)) {
  message("== ", label, " (", script, ")")
  t0 <- Sys.time()
  status <- system2(file.path(R.home("bin"), "Rscript"), c(script, args), stdout = FALSE, stderr = FALSE)
  if (status != 0) stop(script, " failed (exit ", status, "); run it directly to see the error.")
  message("   done in ", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), " min")
}

# ---- 1. inputs ----
manifest <- read.csv("data/manifest.csv")
missing  <- manifest$file[!file.exists(manifest$file)]
if (length(missing)) stop("Missing input files (see data/README.md):\n  ", paste(missing, collapse = "\n  "))
md5 <- unname(tools::md5sum(manifest$file))
changed <- manifest$file[md5 != manifest$md5]
if (length(changed)) stop("Input files differ from data/manifest.csv:\n  ", paste(changed, collapse = "\n  "))
message("== inputs: ", nrow(manifest), " files match their recorded checksums")

# Extended Data Fig. 1 (study design) needs the illustrations in data/artwork/, which are
# not distributed; without them every other figure is still drawn.
artwork <- file.path("data/artwork", c("poster_pregnancy.png", "poster_plasma_tube.png",
                                       "poster_placenta_fgr_vs_control.png"))
fig_args <- if (all(file.exists(artwork))) character(0) else {
  message("== data/artwork/ incomplete: Extended Data Fig. 1 will be skipped")
  c("fig1", "fig2", "fig3", "fig4", "fig5", "ed2", "ed3", "ed4", "ed5", "delong")
}

# ---- keep any previous results for comparison ----
outputs <- c("output/tables/tables_1_4.csv", "output/sap_validation/metrics.csv")
before <- lapply(setNames(outputs, outputs), function(p) if (file.exists(p)) read.csv(p) else NULL)

# ---- 2-3. build and analyse ----
run("analysis/01_build_data.R",     "build data objects from the raw exports")
run("analysis/02_paper_tables.R",   "Tables 1-4")
run("analysis/03_sap_validation.R", "SAP frozen-model validation")
run("analysis/04_paper_figures.R",  "figures and DeLong tests", fig_args)
run("analysis/05_tables_xlsx.R",    "Tables 1-4 workbook")
run("analysis/07_short_lists.R",    "short lists from the MOO output (compared with R/panels.R)")
if ("--selection" %in% commandArgs(trailingOnly = TRUE))
  run("analysis/06_panel_selection.R", "long-list selection (compared with R/panels.R)")

# ---- 4. compare with previous results ----
compare <- function(path, tol = 1e-6) {
  old <- before[[path]]
  if (is.null(old)) { message("   ", path, ": written (no previous version to compare)"); return(invisible(NA)) }
  new <- read.csv(path)
  same_shape <- identical(dim(old), dim(new)) && identical(names(old), names(new))
  num <- vapply(new, is.numeric, logical(1))
  diff <- if (same_shape) max(abs(as.matrix(old[num]) - as.matrix(new[num])), 0, na.rm = TRUE) else Inf
  ok <- same_shape && diff <= tol && identical(old[!num], new[!num])
  message(sprintf("   %s: %s (max numeric difference %.2g)", path, if (ok) "REPRODUCED" else "DIFFERS", diff))
  invisible(ok)
}
message("== comparison with previous results")
res <- vapply(outputs, compare, logical(1))
if (any(!res, na.rm = TRUE)) stop("Outputs differ from the previous results.")
message("== done: outputs in output/")

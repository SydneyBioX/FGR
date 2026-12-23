# Step 7. Derivation of the four-protein short lists from the MOO output.
#
# moo/moo_output.csv holds the panels returned by the multi-objective optimisation (see
# moo/README.md). This script derives Short lists 1 and 3 from it and compares them with
# the frozen definitions in R/panels.R. Short list 2 was chosen by biological relevance.
#
# Short list 1: the four SeqIds appearing in the most MOO panels.
# Short list 3: the four SeqIds with the highest mean sensitivity at 90% specificity
#               (sens_valid) across the MOO panels that contain them.
#
# Needs no participant data. Output: output/selection/short_lists_*.csv, short_lists.txt
source("R/panels.R")
out_dir <- "output/selection"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

moo <- read.csv("moo/moo_output.csv", check.names = FALSE, colClasses = c(MOO_repeat = "integer"))
long <- do.call(rbind, lapply(1:4, function(k) data.frame(
  seqid = moo[[paste0("protein_", k)]], protein = moo[[paste0("protein_", k, "_name")]],
  MOO_repeat = moo$MOO_repeat, sens_valid = moo$sens_valid, auc_valid = moo$auc_valid)))

by_seqid <- do.call(rbind, lapply(split(long, long$seqid), function(d) data.frame(
  seqid = d$seqid[1], protein = d$protein[1], n_panels = nrow(d),
  n_runs = length(unique(d$MOO_repeat)), mean_sens_valid = mean(d$sens_valid),
  mean_auc_valid = mean(d$auc_valid))))
rownames(by_seqid) <- NULL

freq <- by_seqid[order(-by_seqid$n_panels, -by_seqid$mean_sens_valid), ]
sens <- by_seqid[order(-by_seqid$mean_sens_valid, -by_seqid$n_panels), ]
write.csv(freq, file.path(out_dir, "short_lists_moo_frequency.csv"), row.names = FALSE)
write.csv(sens, file.path(out_dir, "short_lists_moo_sensitivity.csv"), row.names = FALSE)

sl1 <- head(freq$seqid, 4)
sl3 <- head(sens$seqid, 4)
sl1_ok <- setequal(sl1, panel_short_frequency)
# The paper evaluates IL-22BP as 5087-5 (first SeqId in the lookup table); the MOO selected 9456-34.
il22bp <- c("9456-34" = "5087-5")
sl3_mapped <- ifelse(sl3 %in% names(il22bp), il22bp[sl3], sl3)
sl3_ok <- setequal(sl3_mapped, panel_short_sensitivity)

fmt <- function(d) paste(sprintf("%s %s", d$protein, d$seqid), collapse = ", ")
summary <- c(
  sprintf("MOO output: %d panels from %d runs; %d distinct SeqIds",
          nrow(moo), length(unique(moo$MOO_repeat)), nrow(by_seqid)),
  sprintf("Short list 1 (most frequent): %s; panel counts %s; identical to R/panels.R: %s",
          fmt(freq[1:4, ]), paste(freq$n_panels[1:4], collapse = "/"), sl1_ok),
  sprintf("  next: %s (%d panels)", fmt(freq[5, ]), freq$n_panels[5]),
  sprintf("Short list 3 (highest mean sens_valid): %s; means %s; identical to R/panels.R: %s",
          fmt(sens[1:4, ]), paste(sprintf("%.3f", sens$mean_sens_valid[1:4]), collapse = "/"), sl3_ok),
  sprintf("  next: %s (%.3f)", fmt(sens[5, ]), sens$mean_sens_valid[5]),
  "  IL-22BP: the MOO selected aptamer 9456-34; the paper evaluates 5087-5 (R/panels.R).",
  "Short list 2 (biological relevance) is not derived from the MOO output.")
writeLines(summary, file.path(out_dir, "short_lists.txt"))
writeLines(summary)
stopifnot(sl1_ok, sl3_ok)

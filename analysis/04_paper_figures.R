# Step 4. Manuscript figures and DeLong tests, drawn to the Nature research journals'
# final-artwork guide (see R/figure_theme.R).
#
#   Fig. 1  Discovery proteomics: a volcano (cohorts 1+2), b cohort 1 vs cohort 2, c pathways
#   Fig. 2  ROC, single proteins (BMP1, MAN1A2, SEMA6A, SVEP1), discovery and validation
#   Fig. 3  ROC, two-protein ratios (SORCS1/SVEP1, SORCS1/SEMA6A, SCARA5/SEMA6A)
#   Fig. 4  ROC, long-list models (SAP Long lists 1-2)
#   Fig. 5  ROC, four-protein models (SAP Short lists)
#   Extended Data Fig. 1  Study design
#   Extended Data Figs 2-3  ROC, further SAP two-protein ratios
#   Extended Data Fig. 4  Feature selection for the four-protein panels (MOO schematic)
#   Extended Data Fig. 5  Network of the Long list 2 protein pairs
#   DeLong tests comparing the AUCs of Figs 2-5 (no figure; a table for the legends and text)
#
#   Rscript analysis/04_paper_figures.R            # all figures, then the DeLong tests
#   Rscript analysis/04_paper_figures.R fig1 ed2   # selected figures
#   Rscript analysis/04_paper_figures.R delong     # DeLong tests (redraws Figs 2-5, which supply the scores)
#
# Output: output/figures/<name>.{pdf,tiff,png}  (PDF = vector file for submission)
#         output/figures/source_data/<name>.csv (values plotted, for the source-data files)
#         output/figures/figure_numbers.csv     (every number printed in a figure)
#         output/figures/delong_tests.csv       (AUC comparisons, DeLong's test)
#
# Numbers use the same definitions as analysis/02_paper_tables.R: direction fixed on Discovery,
# AUC 95% CI by DeLong, sensitivity = highest sensitivity with specificity >= target.
source("R/figure_theme.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(readxl)
})

args <- commandArgs(trailingOnly = TRUE)
want <- function(x) length(args) == 0 || x %in% args ||
  ("delong" %in% args && x %in% c("fig2", "fig3", "fig4", "fig5"))
OUT  <- "output/figures"
dir.create(file.path(OUT, "source_data"), recursive = TRUE, showWarnings = FALSE)
numbers <- list()
scores  <- list()   # per-sample scores behind each ROC curve (direction applied), for DeLong tests
log_numbers <- function(fig, df) numbers[[fig]] <<- cbind(figure = fig, df)
write_source <- function(name, df) write.csv(df, file.path(OUT, "source_data", paste0(name, ".csv")),
                                             row.names = FALSE)

DISC <- "Discovery"
VAL  <- "Validation"
cols_dv <- setNames(c(COL[["discovery"]], COL[["validation"]]), c(DISC, VAL))

# =====================================================================================
# Single proteins and ratios (Fig. 1, Extended Data Fig. 2): Singles workbooks
# (Discovery n = 303, Cambridge n = 256), as for paper Tables 1-2.
# =====================================================================================
read_workbook <- function(path) {
  bind_rows(lapply(excel_sheets(path), function(sh) {
    d <- suppressMessages(read_excel(path, sheet = sh, col_names = FALSE, .name_repair = "minimal"))
    num <- function(j) suppressWarnings(as.numeric(unlist(d[-1, j])))
    id_d <- as.character(unlist(d[-1, 1])); id_v <- sub("_[0-9]+$", "", as.character(unlist(d[-1, 9])))
    bind_rows(
      tibble(marker = sh, cohort = DISC, id = id_d, status = "Cohort", score = num(2)),
      tibble(marker = sh, cohort = DISC, id = id_d, status = "FGR",    score = num(3)),
      tibble(marker = sh, cohort = VAL,  id = id_v, status = "Cohort", score = num(10)),
      tibble(marker = sh, cohort = VAL,  id = id_v, status = "FGR",    score = num(11))
    ) |> filter(!is.na(score))
  }))
}

# ROC panel for one marker, Discovery vs Validation; direction set on Discovery
marker_panel <- function(dat, mk, title, tag = NULL) {
  d <- filter(dat, marker == mk)
  disc <- filter(d, cohort == DISC)
  sgn <- if (as.numeric(pROC::auc(roc_nm(disc$status, disc$score))) < 0.5) -1 else 1
  paths <- bind_rows(lapply(c(DISC, VAL), function(cc) {
    x <- filter(d, cohort == cc); roc_path(x$status, sgn * x$score, cc) }))
  summ <- bind_rows(lapply(c(DISC, VAL), function(cc) {
    x <- filter(d, cohort == cc); roc_summary(x$status, sgn * x$score, cc) }))
  summ$marker <- mk; summ$direction <- if (sgn < 0) "lower in FGR" else "higher in FGR"
  if ("id" %in% names(d)) scores[[title]] <<- transmute(d, cohort, id, status, score = sgn * score)
  list(plot = roc_panel(paths, summ, cols_dv, title = title, tag = tag),
       summ = summ, paths = mutate(paths, marker = mk))
}

roc_figure <- function(dat, markers, titles, name, ncol, height, width = FIG_W2) {
  pan <- lapply(seq_along(markers), function(i) marker_panel(dat, markers[i], titles[i], letters[i]))
  p <- roc_collect(wrap_plots(lapply(pan, `[[`, "plot"), ncol = ncol))
  save_fig(p, name, width, height)
  summ <- bind_rows(lapply(pan, `[[`, "summ"))
  log_numbers(name, summ)
  write_source(name, bind_rows(lapply(pan, `[[`, "paths")))
  summ
}

if (want("fig2") || want("fig3")) {
  ratios  <- read_workbook("data/singles/Ratio molecule data.xlsx")
  singles <- read_workbook("data/singles/Single molecule data.xlsx")
}

if (want("fig2")) {
  # Order as in the legend: a BMP1, b MAN1A2, c SEMA6A, d SVEP1
  print(roc_figure(singles, c("BMP1", "MAN1A2", "SEMA6A", "SVEP1"),
                   c("BMP1", "MAN1A2", "SEMA6A", "SVEP1"),
                   "Fig2", ncol = 2, height = 128, width = 120))
}

if (want("fig3")) {
  # Order as in the legend: a SORCS1/SVEP1, b SORCS1/SEMA6A, c SCARA5/SEMA6A
  # a and b on the first row, c below; same canvas as Fig. 2 so panels match in size
  print(roc_figure(ratios, c("SORCS1_SVEP1", "SORCS1_SEMA6A", "SCARA5_SEMA6A"),
                   c("SORCS1/SVEP1", "SORCS1/SEMA6A", "SCARA5/SEMA6A"),
                   "Fig3", ncol = 2, height = 128, width = 120))
}

# =====================================================================================
# SomaScan data (Fig. 1, Figs 4-5, Extended Data Figs 2-3 and 5)
# =====================================================================================
if (any(sapply(c("fig1", "fig4", "fig5", "ed2", "ed3", "ed5"), want))) {
  suppressPackageStartupMessages(library(SingleCellExperiment))
  source("R/load_sce.R")
  target_of <- setNames(as.character(rowData(sce_fgr)$Target), rownames(sce_fgr))
  # Labels: gene symbols as in the text; SeqId added where a gene has several aptamers
  sym <- as.character(rowData(sce_fgr)$EntrezGeneSymbol)
  sym[is.na(sym) | sym == ""] <- target_of[is.na(sym) | sym == ""]
  sym_of <- setNames(sym, rownames(sce_fgr))
  # gene symbol, with the SeqId added only where two aptamers of one gene are shown together
  label_of <- function(ids) {
    g <- sym_of[ids]; d <- g %in% g[duplicated(g)]
    unname(ifelse(d, paste0(g, " (", ids, ")"), g))
  }
  cam <- sce_cambridge_full[, !is.na(sce_cambridge_full$Label)]
  stopifnot(ncol(cam) == 256, sum(cam$Label == "FGR") == 80)
}

# ---- Discovery samples as in the Singles workbooks (n = 303) ----
# Fig. 1 and the ratios of Extended Data Figs 2-3 use the same 303 Discovery samples as
# Figs 2-3 (119 FGR, 184 controls; labels from the workbook). The workbook's 303 samples
# include 15 that are not in the 282-sample analysis set (12 FGR with preeclampsia, one
# "Cohort/ FGR" conflict and the 141_A / 158_A removals), so abundances are read from the
# Discovery export directly: raw RFU, log2. Row 1 holds SeqIds; row 23 the metadata header.
if (any(sapply(c("fig1", "ed2", "ed3"), want))) {
  wb <- suppressMessages(read_excel("data/singles/Single molecule data.xlsx", sheet = "BMP1",
                                    col_names = FALSE, .name_repair = "minimal"))[-(1:2), ]
  wb_lab <- function(id, c_val, f_val) tibble(id = id, status = ifelse(!is.na(f_val), "FGR", "Cohort"))[
    !is.na(id) & (!is.na(c_val) | !is.na(f_val)), ]
  disc_lab <- wb_lab(unlist(wb[, 1]), unlist(wb[, 2]), unlist(wb[, 3]))
  val_lab  <- wb_lab(sub("_[0-9]+$", "", unlist(wb[, 9])), unlist(wb[, 10]), unlist(wb[, 11]))
  raw <- suppressMessages(read_excel(
    "data/Discovery Cohort 7000 plex.anmlSMP_Data with Maternal Characteristics.xlsx",
    sheet = 1, col_names = FALSE, .name_repair = "minimal"))
  seq_row <- as.character(unlist(raw[1, ])); hdr <- as.character(unlist(raw[23, ]))
  body <- raw[-(1:23), ]; rm(raw)
  pid  <- as.character(unlist(body[, which(hdr == "Plasma ID")]))
  keep_col <- !is.na(pid) & !duplicated(pid)
  disc_grp <- setNames(as.character(unlist(body[, which(hdr == "Discovery Group")])), pid)[keep_col]
  # log2 RFU, aptamers (SeqIds) x samples (Plasma IDs)
  raw_log2 <- function(ids) {
    m <- vapply(ids, function(s) log2(as.numeric(unlist(body[, which(seq_row == s)]))), numeric(nrow(body)))
    m <- t(m); dimnames(m) <- list(ids, pid); m[, keep_col, drop = FALSE]
  }
  stopifnot(nrow(disc_lab) == 303, sum(disc_lab$status == "FGR") == 119,
            all(disc_lab$id %in% names(disc_grp)), !anyNA(disc_grp[disc_lab$id]))
}

# ---- Fig. 1: differential abundance in Discovery (cohorts 1 + 2), and pathways ----
# limma-trend on log2 RFU, FGR vs control, adjusted for cohort, human protein
# aptamers only. Per-cohort fits (panel b) use the same model without the cohort term.
# Pathways: preranked GSEA (fgsea) of the moderated t statistic on Reactome (MSigDB C2
# CP:REACTOME via msigdbr), one aptamer per gene (largest |t|), all measured genes as the
# background; redundant pathways collapsed with fgsea::collapsePathways.
if (want("fig1")) {
  suppressPackageStartupMessages(library(data.table))
  prot <- rownames(sce_fgr)[rowData(sce_fgr)$Type == "Protein"]
  X <- raw_log2(prot)[, disc_lab$id]
  stopifnot(!anyNA(X))
  y <- factor(disc_lab$status, levels = c("Cohort", "FGR"))
  g <- factor(disc_grp[disc_lab$id])
  fit_da <- function(X, design) {
    fit <- limma::eBayes(limma::lmFit(X, design), trend = TRUE)
    tt  <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
    tibble(seqid = rownames(tt), gene = sym_of[rownames(tt)], target = target_of[rownames(tt)],
           logFC = tt$logFC, t = tt$t, P = tt$P.Value, adjP = tt$adj.P.Val)
  }
  da  <- fit_da(X, model.matrix(~ y + g))
  in1 <- g == "Group 1"; in2 <- g == "Group 2"
  da1 <- fit_da(X[, in1], model.matrix(~ y[in1]))
  da2 <- fit_da(X[, in2], model.matrix(~ y[in2]))
  n_desc <- function(k) sprintf("%d FGR, %d control", sum(y[k] == "FGR"), sum(y[k] == "Cohort"))
  dir_lev <- c("Lower in FGR", "Higher in FGR", "Not significant")
  dir_col <- c("Lower in FGR" = COL[["discovery"]], "Higher in FGR" = COL[["validation"]],
               "Not significant" = COL[["lightgrey"]])
  da <- da |> mutate(dir = factor(case_when(adjP >= 0.05 ~ "Not significant",
                                            logFC < 0 ~ "Lower in FGR", TRUE ~ "Higher in FGR"),
                                  levels = dir_lev))
  singles_id <- c(BMP1 = "3348-49", MAN1A2 = "9077-10", SEMA6A = "5122-92", SVEP1 = "11178-21")
  lab_style <- list(fill = "white", linewidth = 0, label.padding = unit(0.2, "mm"),
                    label.r = unit(0, "mm"), size = 6.5 / PT, family = FIG_FONT,
                    colour = COL[["ink"]], segment.size = 0.25 * LWD,
                    segment.colour = COL[["grey"]], min.segment.length = 0,
                    max.overlaps = Inf, seed = 1)
  repel <- function(data, mapping = aes(), ...) {
    mp <- modifyList(aes(label = lab), mapping); class(mp) <- class(aes())
    do.call(ggrepel::geom_label_repel, c(list(data = data, mapping = mp), lab_style, list(...)))
  }
  dir_guide <- guides(colour = guide_legend(override.aes = list(size = 1.6, alpha = 1)))

  # a: volcano
  lab_a <- da |> filter(adjP < 0.05) |> arrange(P) |> slice_head(n = 10) |>
    bind_rows(filter(da, seqid %in% singles_id)) |> distinct(seqid, .keep_all = TRUE) |>
    mutate(lab = label_of(seqid), y = -log10(adjP))
  n_lo <- sum(da$dir == "Lower in FGR"); n_hi <- sum(da$dir == "Higher in FGR")
  xr <- max(abs(da$logFC)) * 1.02
  pa <- ggplot(arrange(da, desc(dir)), aes(logFC, -log10(adjP))) +
    geom_hline(yintercept = -log10(0.05), linetype = "22", linewidth = 0.4 * LWD, colour = COL[["grey"]]) +
    geom_vline(xintercept = 0, linewidth = 0.4 * LWD, colour = COL[["lightgrey"]]) +
    geom_point(aes(colour = dir), size = 0.45, stroke = 0, alpha = 0.85) +
    repel(lab_a, aes(x = logFC, y = y), box.padding = 0.35, point.padding = 0.15, force = 8,
          force_pull = 0.5, max.iter = 2e6, max.time = 30, xlim = c(-xr, -0.02),
          ylim = c(-log10(0.05) + 4, NA)) +
    scale_colour_manual(NULL, values = dir_col, drop = FALSE) + dir_guide +
    scale_x_continuous(limits = c(-xr, xr), labels = lab_minus) +
    scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.08))) +
    labs(x = "log<sub>2</sub> fold change (FGR vs control)", y = "−log<sub>10</sub> adjusted *P*",
         title = "Discovery, cohorts 1 and 2", tag = "a") +
    theme_nm()

  # b: cohort 1 vs cohort 2 fold changes
  m <- inner_join(select(da1, seqid, logFC1 = logFC), select(da2, seqid, logFC2 = logFC), by = "seqid") |>
    inner_join(select(da, seqid, dir), by = "seqid") |> arrange(desc(dir))
  sig <- m$dir != "Not significant"
  r_all <- cor(m$logFC1, m$logFC2); r_sig <- cor(m$logFC1[sig], m$logFC2[sig])
  same  <- mean(sign(m$logFC1[sig]) == sign(m$logFC2[sig]))
  lab_b <- filter(m, seqid %in% singles_id) |> mutate(lab = label_of(seqid))
  lim_b <- range(c(m$logFC1, m$logFC2))
  pb <- ggplot(m, aes(logFC1, logFC2)) +
    geom_hline(yintercept = 0, linewidth = 0.4 * LWD, colour = COL[["lightgrey"]]) +
    geom_vline(xintercept = 0, linewidth = 0.4 * LWD, colour = COL[["lightgrey"]]) +
    geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = 0.4 * LWD, colour = COL[["grey"]]) +
    geom_point(aes(colour = dir), size = 0.45, stroke = 0, alpha = 0.85) +
    repel(lab_b, box.padding = 0.4, point.padding = 0.2, force = 4, max.iter = 1e5,
          nudge_x = -0.05, nudge_y = 0.12) +
    scale_colour_manual(NULL, values = dir_col, drop = FALSE) + dir_guide +
    scale_x_continuous(limits = lim_b, labels = lab_minus) +
    scale_y_continuous(limits = lim_b, labels = lab_minus) +
    coord_equal() +
    labs(x = "log<sub>2</sub> fold change, cohort 1", y = "log<sub>2</sub> fold change, cohort 2",
         title = "Cohort 1 vs cohort 2", tag = "b") +
    theme_nm()

  # c: Reactome GSEA
  stats_t <- da |> filter(!is.na(gene), gene != "", !grepl("[| ]", gene)) |>
    group_by(gene) |> slice_max(abs(t), n = 1, with_ties = FALSE) |> ungroup()
  stats_t <- setNames(stats_t$t, stats_t$gene)
  gs <- msigdbr::msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:REACTOME")
  pw <- split(gs$gene_symbol, gs$gs_name)
  set.seed(1)
  fg <- fgsea::fgsea(pw, stats_t, minSize = 15, maxSize = 500, eps = 0)
  fg <- as.data.table(fg)[order(padj)]
  top_side <- function(neg, k = 8) {
    s <- fg[padj < 0.05 & (NES < 0) == neg]
    if (!nrow(s)) return(s)
    set.seed(1)
    main <- fgsea::collapsePathways(s, pw, stats_t)$mainPathways
    head(s[pathway %in% main][order(padj)], k)
  }
  # Reactome names in sentence case, keeping acronyms
  pretty_pw <- function(x) {
    x <- gsub("_", " ", sub("^REACTOME_", "", x))
    w <- strsplit(tolower(x), " ")
    keep <- c("rna", "mrna", "rrna", "trna", "dna", "nmd", "hiv", "ecm", "gpcr", "eph", "ii", "iii",
              "nfe2l2", "eif2ak4", "gcn2", "runx1", "clec7a", "uch", "hats", "robo", "robos", "slits",
              "sars", "cov", "hs", "gag", "gags", "nf", "kb", "tlr", "il", "rho", "gtpases", "mapk",
              "erk", "pi3k", "akt", "wnt", "tgf", "vegf", "pdgf", "fgfr", "egfr", "nk", "tnf", "b2")
    vapply(w, function(v) {
      v <- ifelse(v %in% keep, toupper(v), v)
      v <- sub("^GTPASES$", "GTPases", sub("^HATS$", "HATs", sub("^GAGS$", "GAGs", v)))
      s <- paste(v, collapse = " "); paste0(toupper(substr(s, 1, 1)), substr(s, 2, nchar(s)))
    }, "") |>
      sub(pattern = "pre MRNA", replacement = "pre-mRNA", fixed = TRUE) |>
      sub(pattern = "MRNA", replacement = "mRNA", fixed = TRUE) |>
      sub(pattern = "RRNA", replacement = "rRNA", fixed = TRUE) |>
      sub(pattern = "golgi", replacement = "Golgi", fixed = TRUE) |>
      sub(pattern = "EPH ephrin", replacement = "EPH–ephrin", fixed = TRUE) |>
      sub(pattern = "Class b 2 secretin family receptors", replacement = "Class B/2 (secretin family) receptors", fixed = TRUE) |>
      sub(pattern = "^([NO]) linked", replacement = "\\1-linked") |>
      sub(pattern = "intron containing", replacement = "intron-containing", fixed = TRUE) |>
      sub(pattern = "SARS COV 2", replacement = "SARS-CoV-2", fixed = TRUE)
  }
  pc <- rbind(top_side(TRUE), top_side(FALSE)) |> as_tibble() |>
    mutate(dir = factor(ifelse(NES < 0, "Lower in FGR", "Higher in FGR"), levels = dir_lev),
           name = pretty_pw(pathway),
           name = stringr::str_wrap(name, 62),
           q_lab = vapply(padj, function(q) {
             e <- floor(log10(q)); sprintf("%.1f %%*%% 10^%d", q / 10^e, e) }, ""))
  pc <- pc |> arrange(NES) |> mutate(name = factor(name, levels = name))
  xr_c <- ceiling(max(abs(pc$NES)) * 2) / 2
  pcp <- ggplot(pc, aes(NES, name, fill = dir)) +
    geom_col(width = 0.7) +
    geom_vline(xintercept = 0, linewidth = 0.4 * LWD, colour = COL[["ink"]]) +
    scale_fill_manual(NULL, values = dir_col, drop = TRUE, guide = "none") +
    scale_x_continuous(limits = c(-xr_c, xr_c), labels = lab_minus, breaks = seq(-3, 3, 1)) +
    labs(x = "Normalised enrichment score", y = NULL, tag = "c",
         title = "Reactome pathways, gene set enrichment analysis") +
    theme_nm() + theme(axis.text.y = element_text(size = 6.5, lineheight = 0.9),
                       axis.ticks.y = element_blank(), axis.line.y = element_blank())

  # free(): panel c's long pathway names must not push the plot areas of a and b
  top <- (pa | pb) + plot_layout(widths = c(1.2, 1), guides = "collect") &
    theme(legend.position = "bottom")
  p <- wrap_elements(full = top) / free(pcp) + plot_layout(heights = c(1.15, 1))
  save_fig(p, "Fig1", FIG_W2, 175)

  log_numbers("Fig1", bind_rows(
    tibble(panel = "a", quantity = c("n_aptamers", "n_fdr05", "n_lower", "n_higher"),
           value = c(nrow(da), n_lo + n_hi, n_lo, n_hi)),
    tibble(panel = "a", quantity = paste0("adjP_", names(singles_id)),
           value = da$adjP[match(singles_id, da$seqid)]),
    tibble(panel = "b", quantity = c("r_all", "r_fdr05", "same_direction_fdr05"),
           value = c(r_all, r_sig, same)),
    tibble(panel = "c", quantity = paste0("NES|padj: ", pc$pathway),
           value = pc$NES)))
  write_source("Fig1a_differential_abundance",
               left_join(da, select(m, seqid, logFC_cohort1 = logFC1, logFC_cohort2 = logFC2), by = "seqid"))
  write_source("Fig1c_reactome_gsea",
               mutate(as.data.frame(fg[, .(pathway, pval, padj, NES, size)]),
                      leading_edge = vapply(fg$leadingEdge, paste, "", collapse = ";"),
                      shown_in_figure = pathway %in% pc$pathway))
  message(sprintf("Fig. 1: %d aptamers, %d FDR < 0.05 (%d lower, %d higher); r = %.2f (all), %.2f (FDR < 0.05)",
                  nrow(da), n_lo + n_hi, n_lo, n_hi, r_all, r_sig))
}

# ---- Extended Data Figs 2-3: further two-protein ratios (SAP), from SomaScan ----
# The Singles workbooks hold only the three ratios of Fig. 3, so these ratios are
# computed from the SomaScan exports (log2 RFU difference), on the same samples as the
# workbooks: Discovery n = 303 and Cambridge n = 256. Aptamers: the ones the workbooks
# correlate with (SEMA6A 5122-92, SVEP1 11178-21); CSH1|CSH2 = 13103-125 (the CSH aptamer
# in the CPOP models).
if (want("ed2") || want("ed3")) {
  apt <- c(AP1B1 = "24954-83", MAN1A2 = "9077-10", CCL27 = "2192-63", SEMA6A = "5122-92",
           TAGLN3 = "17775-8", BMP1 = "3348-49", `CSH1|CSH2` = "13103-125",
           SORCS1 = "15636-49", SCARA5 = "10419-1", SVEP1 = "11178-21")
  lc_disc <- raw_log2(unname(apt)); rownames(lc_disc) <- apt
  lc_val  <- log2(assay(cam, "counts"))
  stopifnot(all(val_lab$id %in% colnames(cam)), nrow(val_lab) == 256,
            all(val_lab$status == as.character(cam$Label[match(val_lab$id, colnames(cam))])))
  ratio_data <- function(num, den) {
    mk <- paste0(num, "_", den)
    bind_rows(
      tibble(marker = mk, cohort = DISC, status = disc_lab$status,
             score = lc_disc[apt[[num]], disc_lab$id] - lc_disc[apt[[den]], disc_lab$id]),
      tibble(marker = mk, cohort = VAL, status = val_lab$status,
             score = lc_val[apt[[num]], val_lab$id] - lc_val[apt[[den]], val_lab$id]))
  }
  # Check: the Fig. 3 ratios computed this way, against the workbook values
  chk <- bind_rows(ratio_data("SORCS1", "SVEP1"), ratio_data("SORCS1", "SEMA6A"),
                   ratio_data("SCARA5", "SEMA6A")) |>
    group_by(marker, cohort) |>
    summarise(auc = as.numeric(pROC::auc(roc_nm(status, score))), .groups = "drop")
  message("Fig. 3 ratios recomputed from SomaScan (compare with the workbook AUCs):")
  print(as.data.frame(chk))
}
if (want("ed2")) {
  pr <- list(c("AP1B1", "MAN1A2"), c("CCL27", "SEMA6A"), c("TAGLN3", "BMP1"), c("AP1B1", "SEMA6A"))
  d  <- bind_rows(lapply(pr, function(x) ratio_data(x[1], x[2])))
  print(roc_figure(d, sapply(pr, paste, collapse = "_"), sapply(pr, paste, collapse = "/"),
                   "ExtendedDataFig2", ncol = 2, height = 128, width = 120))
}
if (want("ed3")) {
  pr <- list(c("CCL27", "BMP1"), c("CCL27", "CSH1|CSH2"), c("TAGLN3", "MAN1A2"))
  d  <- bind_rows(lapply(pr, function(x) ratio_data(x[1], x[2])))
  print(roc_figure(d, sapply(pr, paste, collapse = "_"), sapply(pr, paste, collapse = "/"),
                   "ExtendedDataFig3", ncol = 3, height = 70))
}

# ---- Frozen SAP models (Figs 4-5, Extended Data Fig. 5) ----
if (any(sapply(c("ed5", "fig4", "fig5"), want))) {
  source("R/utils_metrics.R"); source("R/panel_models.R"); source("R/panels.R")
  lab_of  <- function(sce) setNames(as.character(sce$Label), colnames(sce))
  X_all   <- t(as.matrix(assay(sce_fgr, "logcounts")));  y_all <- lab_of(sce_fgr)
  cohort  <- setNames(sce_fgr$`Discovery Group`, colnames(sce_fgr))
  m_valid <- t(as.matrix(assay(cam, "logcounts")));      y_va  <- lab_of(cam)
  feature_lookup <- read.csv("data/target_map.csv", row.names = 1)
  colnames(feature_lookup) <- c("protein", "protein_name")
  # as in analysis/02_paper_tables.R
  fit_model <- function(spec, tr, newX, newY, ...) {
    if (spec$type == "pairs") {
      tr1 <- tr[cohort[tr] == "Group 1"]; tr2 <- tr[cohort[tr] == "Group 2"]
      set.seed(123)
      cpop_like_no_fs(pair_strings = spec$ids,
                      train1_mat = X_all[tr1, ], y_tr1 = y_all[tr1],
                      train2_mat = X_all[tr2, ], y_tr2 = y_all[tr2],
                      target_mat = newX, y_target = newY,
                      train_mode = "pooled", model = "glm", intercept = FALSE, verbose = FALSE, ...)
    } else {
      glm_on_protein_set(unname(spec$ids), X_all[tr, ], newX, y_all[tr], newY,
                         feature_lookup = feature_lookup, verbose = FALSE)
    }
  }
  predict_model <- function(spec, tr, newX, newY) {
    p <- fit_model(spec, tr, newX, newY)$predictions; p <- p[p$split == "valid", ]
    setNames(p$p_hat, p$sample_id)
  }
  cv_scores <- function(spec, n_rep = 10, k = 5) {
    oof <- matrix(NA_real_, length(y_all), n_rep, dimnames = list(names(y_all), NULL))
    for (r in seq_len(n_rep)) {
      set.seed(1000 + r)
      folds <- caret::createFolds(factor(y_all), k = k, list = TRUE)
      for (f in folds) {
        te <- names(y_all)[f]; tr <- setdiff(names(y_all), te)
        p <- predict_model(spec, tr, X_all[te, , drop = FALSE], y_all[te]); oof[names(p), r] <- p
      }
    }
    rowMeans(oof, na.rm = TRUE)
  }
  model_roc_figure <- function(specs, cols, name, height = 82, titles = NULL) {
    res <- lapply(names(specs), function(nm) {
      s_d <- cv_scores(specs[[nm]])
      s_v <- predict_model(specs[[nm]], names(y_all), m_valid, y_va)
      scores[[nm]] <<- bind_rows(
        tibble(cohort = DISC, id = names(s_d), status = unname(y_all[names(s_d)]), score = unname(s_d)),
        tibble(cohort = VAL,  id = names(s_v), status = unname(y_va[names(s_v)]),  score = unname(s_v)))
      list(d = list(path = roc_path(y_all[names(s_d)], s_d, nm), summ = roc_summary(y_all[names(s_d)], s_d, nm)),
           v = list(path = roc_path(y_va[names(s_v)], s_v, nm),  summ = roc_summary(y_va[names(s_v)], s_v, nm)))
    })
    get <- function(set, what) bind_rows(lapply(res, function(r) r[[set]][[what]]))
    if (is.null(titles)) titles <- c(sprintf("Discovery, cross-validated (n = %d)", length(y_all)),
                                     sprintf("Validation (n = %d)", length(y_va)))
    pd <- roc_panel(get("d", "path"), get("d", "summ"), cols, title = titles[1], tag = "a")
    pv <- roc_panel(get("v", "path"), get("v", "summ"), cols, title = titles[2], tag = "b")
    save_fig(roc_collect(pd | pv), name, 120, height)
    summ <- bind_rows(mutate(get("d", "summ"), set = "Discovery (10 x 5-fold CV)"),
                      mutate(get("v", "summ"), set = "Validation"))
    log_numbers(name, summ)
    write_source(name, bind_rows(mutate(get("d", "path"), set = "Discovery CV"),
                                 mutate(get("v", "path"), set = "Validation")))
    summ
  }
}

if (want("fig4")) {
  specs <- list(`Long list 1` = list(type = "pairs", ids = pairs_long_cpop),
                `Long list 2` = list(type = "pairs", ids = pairs_long_top_inclusion))
  print(model_roc_figure(specs, setNames(c(COL[["discovery"]], COL[["validation"]]), names(specs)),
                         "Fig4", height = 70, titles = c(DISC, VAL)))
}

if (want("fig5")) {
  # Short list 1: highest inclusion frequency; 2: biological relevance; 3: highest sensitivity
  specs <- list(`Short list 1` = list(type = "panel", ids = panel_short_frequency),
                `Short list 2` = list(type = "panel", ids = panel_short_literature),
                `Short list 3` = list(type = "panel", ids = panel_short_sensitivity))
  print(model_roc_figure(specs, setNames(c(COL[["discovery"]], COL[["validation"]], COL[["third"]]), names(specs)),
                         "Fig5", height = 70, titles = c(DISC, VAL)))
}

# ---- Extended Data Fig. 5: Long list 2 (20 top-inclusion log-ratio pairs) ----
# Coefficients of the frozen model (pooled GLM on all Discovery samples, no intercept),
# i.e. the model validated in Fig. 4 / Supplementary Table 4. A pair "A--B" enters as
# log2(A) - log2(B): a positive coefficient means a higher A/B ratio raises the odds of FGR.
if (want("ed5")) {
  suppressPackageStartupMessages({ library(igraph); library(ggraph) })
  fit <- fit_model(list(type = "pairs", ids = pairs_long_top_inclusion), names(y_all), m_valid, y_va,
                   return_fit = TRUE)
  cf  <- coef(fit$fit_pool)   # no intercept; columns in the order of the pair strings
  stopifnot(length(cf) == length(pairs_long_top_inclusion),
            identical(names(cf), make.names(pairs_long_top_inclusion, unique = TRUE)))
  nodes <- unique(unlist(strsplit(pairs_long_top_inclusion, "--")))
  node_lab <- setNames(label_of(nodes), nodes)
  ed <- tibble(feature_id = pairs_long_top_inclusion, coef_pool = unname(cf)) |>
    mutate(from = sub("--.*", "", feature_id), to = sub(".*--", "", feature_id),
           num = node_lab[from], den = node_lab[to], coef = coef_pool,
           sign = factor(ifelse(coef > 0, "Positive", "Negative"), levels = c("Positive", "Negative")),
           pair = paste0(num, " / ", den))
  stopifnot(!anyNA(ed$num), !anyNA(ed$den))
  sign_cols <- c(Positive = COL[["validation"]], Negative = COL[["discovery"]])
  g <- graph_from_data_frame(select(ed, from, to, coef, sign), directed = FALSE)
  V(g)$label <- label_of(V(g)$name)
  # Put each label just outside its node, pointing away from the node's neighbours, so labels
  # never sit on an edge (components are 2-3 nodes). A middle node of a 3-node chain is
  # labelled perpendicular to the chain.
  place_labels <- function(lay) {
    xy <- as.matrix(lay[, c("x", "y")]); off <- 0.035 * max(diff(range(xy[, 1])), diff(range(xy[, 2])))
    dirs <- t(vapply(seq_len(nrow(xy)), function(i) {
      nb <- as.integer(neighbors(g, i)); v <- xy[i, ] - colMeans(xy[nb, , drop = FALSE])
      if (length(nb) > 1) { d <- xy[nb[2], ] - xy[nb[1], ]; v <- c(-d[2], d[1]) }
      v / sqrt(sum(v^2))
    }, numeric(2)))
    lay$lx <- xy[, 1] + off * dirs[, 1]; lay$ly <- xy[, 2] + off * dirs[, 2]
    lay$hj <- 0.5 - 0.5 * dirs[, 1];     lay$vj <- 0.5 - 0.5 * dirs[, 2]
    lay
  }
  # Smallest clearance (mm, approximate: panel ~95 x 72 mm, 5.5 pt Arial ~1.25 mm per capital)
  # between any label box and another label box, another node, or any edge. Negative = overlap.
  label_clearance <- function(lay) {
    sx <- 95 / diff(range(lay$x)); sy <- 72 / diff(range(lay$y))
    w <- nchar(lay$label) * 1.25; h <- 2.2
    x0 <- lay$lx * sx - lay$hj * w; x1 <- x0 + w; y0 <- lay$ly * sy - lay$vj * h; y1 <- y0 + h
    box_gap <- function(i, px, py) pmax(pmax(x0[i] - px, px - x1[i], 0), pmax(y0[i] - py, py - y1[i], 0)) *
      ifelse(px > x0[i] & px < x1[i] & py > y0[i] & py < y1[i], -1, 1)
    el <- igraph::as_edgelist(g, names = FALSE); t <- seq(0, 1, length.out = 25)
    ex <- as.vector(outer(t, lay$x[el[, 2]] - lay$x[el[, 1]]) + rep(lay$x[el[, 1]], each = 25)) * sx
    ey <- as.vector(outer(t, lay$y[el[, 2]] - lay$y[el[, 1]]) + rep(lay$y[el[, 1]], each = 25)) * sy
    n <- nrow(lay); gaps <- c()
    for (i in seq_len(n)) {
      others <- setdiff(seq_len(n), i)
      gaps <- c(gaps, min(box_gap(i, lay$x[others] * sx, lay$y[others] * sy)) - 1,   # node radius ~1 mm
                min(box_gap(i, ex, ey)))
      for (j in others[others > i]) {
        gx <- max(x0[j] - x1[i], x0[i] - x1[j]); gy <- max(y0[j] - y1[i], y0[i] - y1[j])
        gaps <- c(gaps, if (gx < 0 && gy < 0) max(gx, gy) else max(gx, gy, 0))
      }
    }
    min(gaps)
  }
  # Try 60 force-directed layouts; keep the one whose labels have the most clearance.
  cand <- lapply(1:60, function(sd) { set.seed(sd); place_labels(create_layout(g, layout = "fr", niter = 2000)) })
  clear <- vapply(cand, label_clearance, 0)
  lay <- cand[[which.max(clear)]]
  message(sprintf("ED5 network: layout seed %d, label clearance %.1f mm", which.max(clear), max(clear)))
  pa <- ggraph(lay) +
    geom_edge_link(aes(colour = sign, edge_width = abs(coef))) +
    geom_node_point(shape = 21, size = 1.8, fill = "white", colour = COL[["ink"]], stroke = 0.4) +
    geom_text(aes(lx, ly, label = label, hjust = hj, vjust = vj), size = 6.5 / PT, family = FIG_FONT,
              colour = COL[["ink"]]) +
    coord_cartesian(clip = "off") +
    scale_edge_colour_manual("Coefficient", values = sign_cols) +
    scale_edge_width_continuous("Absolute coefficient", range = c(0.3, 1.6)) +
    labs(tag = "a") + theme_nm() +
    theme(axis.line = element_blank(), axis.text = element_blank(), axis.ticks = element_blank(),
          axis.title.x = element_blank(), axis.title.y = element_blank(),
          legend.position = "bottom", legend.box = "vertical",
          legend.spacing.y = unit(0, "mm"))
  ed <- ed |> arrange(coef) |> mutate(pair = factor(pair, levels = pair))
  pb <- ggplot(ed, aes(coef, pair, colour = sign)) +
    geom_vline(xintercept = 0, linewidth = 0.4 * LWD, colour = COL[["grey"]]) +
    geom_segment(aes(x = 0, xend = coef, yend = pair), linewidth = 0.6 * LWD) +
    geom_point(size = 1.3) +
    scale_colour_manual(NULL, values = sign_cols, guide = "none") +
    scale_x_continuous(labels = lab_minus) +
    labs(x = "Coefficient (log odds per unit log<sub>2</sub> ratio)", y = NULL, tag = "b") +
    theme_nm()
  p <- pa + pb + plot_layout(widths = c(1.35, 1))
  save_fig(p, "ExtendedDataFig5", FIG_W2, 100)
  log_numbers("ExtendedDataFig5", select(ed, feature_id, pair, coef))
  write_source("ExtendedDataFig5", select(ed, feature_id, numerator = num, denominator = den, coef))
}

# =====================================================================================
# Schematics (Extended Data Figs 1 and 4), drawn as vector graphics. Coordinates in mm
# from the top-left corner.
# =====================================================================================
tint <- c(disc = "#DCEBF5", val = "#F8E3D6", c2 = "#DAF0E8", grey = "#EFEFEF", white = "white")
sch_box <- function(x0, x1, y0, y1, label, fill = "white", size = 6.5, face = "plain",
                    border = COL[["ink"]], lty = "solid", hjust = 0.5) {
  list(annotate("rect", xmin = x0, xmax = x1, ymin = -y1, ymax = -y0, fill = fill,
                colour = border, linewidth = 0.5 * LWD, linetype = lty),
       annotate("text", x = if (hjust == 0) x0 + 1.5 else (x0 + x1) / 2, y = -(y0 + y1) / 2,
                label = label, size = size / PT, family = FIG_FONT, fontface = face,
                lineheight = 0.95, hjust = hjust, colour = COL[["ink"]]))
}
# (ggplot2 4.0: annotate() with arrow = NULL draws nothing, so pass arrow only if wanted)
sch_arrow <- function(x, y, xend, yend, head = TRUE) {
  args <- list("segment", x = x, y = -y, xend = xend, yend = -yend, linewidth = 0.5 * LWD,
               colour = COL[["ink"]])
  if (head) args$arrow <- arrow(length = unit(1.2, "mm"), type = "closed")
  do.call(annotate, args)
}
sch_path <- function(xs, ys, head = TRUE) {
  n <- length(xs)
  c(lapply(seq_len(n - 2), function(i) sch_arrow(xs[i], ys[i], xs[i + 1], ys[i + 1], head = FALSE)),
    list(sch_arrow(xs[n - 1], ys[n - 1], xs[n], ys[n], head = head)))
}
sch_text <- function(x, y, label, size = 7, face = "plain", hjust = 0.5)
  annotate("text", x = x, y = -y, label = label, size = size / PT, family = FIG_FONT,
           fontface = face, hjust = hjust, colour = COL[["ink"]], lineheight = 0.95)
sch_canvas <- function(layers, w, h)
  ggplot() + layers + coord_fixed(xlim = c(0, w), ylim = c(-h, 0), expand = FALSE) +
  theme_void(base_family = FIG_FONT) + theme(plot.margin = margin(0, 0, 0, 0))

# ---- schematic artwork ----
# rounded rectangle in figure mm (y measured downwards)
pg_rrect <- function(x0, x1, y0, y1, r, fill, colour = NA, lw = 0.5, lty = "solid")
  ggforce::geom_shape(data = data.frame(x = c(x0, x1, x1, x0), y = -c(y0, y0, y1, y1)),
                      aes(x, y), radius = unit(r, "mm"), fill = fill, colour = colour,
                      linewidth = lw * LWD, linetype = lty, inherit.aes = FALSE)
# Illustration from data/artwork/ (not distributed; see data/README.md) placed at (x0, y0) with width w mm;
# returns the layer and the height it takes
ART <- "data/artwork"
art <- function(file, x0, y0, w) {
  im <- png::readPNG(file.path(ART, file)); h <- w * dim(im)[1] / dim(im)[2]
  structure(list(annotation_raster(im, xmin = x0, xmax = x0 + w, ymin = -(y0 + h), ymax = -y0,
                                   interpolate = TRUE)), height = h)
}

if (want("ed1")) {
  W <- 180; H <- 140
  band <- c(green = "#DCEFD3", green_b = "#93C285", orange = "#FDE5C4", orange_b = "#E5AE68",
            purple = "#E7DCF1", purple_b = "#AE97C8", rose = "#F8D7D1", rose_b = "#D9968A",
            blue = "#D3E3F3", blue_b = "#86AED6")
  box <- function(x0, x1, y0, y1, label, face = "plain", size = 6.5)
    list(pg_rrect(x0, x1, y0, y1, 1, "white", COL[["ink"]], 0.5),
         sch_text((x0 + x1) / 2, (y0 + y1) / 2, label, size = size, face = face))
  bandr <- function(x0, x1, y0, y1, f) pg_rrect(x0, x1, y0, y1, 3, band[[f]], band[[paste0(f, "_b")]], 0.6)
  rowlab <- function(y0, y1, label)
    annotate("text", x = 8, y = -(y0 + y1) / 2, label = label, angle = 90, size = 7 / PT,
             family = FIG_FONT, fontface = "bold", colour = COL[["ink"]])
  L <- c(
    # -- sample pathway: illustrations --
    art("poster_pregnancy.png", 17, 1, 13.6),
    art("poster_plasma_tube.png", 31, 6, 41),
    sch_arrow(75, 13.5, 83, 13.5),
    pg_rrect(85, 112, 7.5, 19.5, 2, "#5B50C8", "#2B2470", 0.8),
    annotate("text", x = 98.5, y = -13.5, label = "SomaScan 7k\n~7,000 proteins", size = 7 / PT,
             family = FIG_FONT, fontface = "bold", colour = "white", lineheight = 0.95),
    sch_arrow(114, 13.5, 122, 13.5),
    art("poster_placenta_fgr_vs_control.png", 123, 5.5, 55),
    sch_text(136.5, 24.5, "Control", size = 6.5, face = "bold"),
    sch_text(164.5, 24.5, "FGR", size = 6.5, face = "bold"),
    sch_text(54, 31, "Maternal plasma at 36 weeks' gestation", size = 6.5),
    sch_text(98.5, 31, "Proteomic profiling", size = 6.5),
    sch_text(150.5, 31, "FGR: birthweight below the 3rd centile", size = 6.5),
    # -- column headers --
    pg_rrect(14, 124, 37.5, 46, 2, band[["blue"]], band[["blue_b"]], 0.6),
    sch_text(69, 41.75, "Discovery: model development\n(Melbourne, Australia)", face = "bold"),
    pg_rrect(130, 178, 37.5, 46, 2, band[["blue"]], band[["blue_b"]], 0.6),
    sch_text(154, 41.75, "Independent validation\n(Cambridge, UK)", face = "bold"),
    # -- row 1: cohorts --
    rowlab(49, 67, "Cohorts"),
    bandr(14, 124, 49, 67, "green"), bandr(130, 178, 49, 67, "green"),
    box(18, 66, 52, 64, "Cohort 1: FLAG and BUMPS\nn = 140"),
    box(72, 120, 52, 64, "Cohort 2: BUMPS\nn = 163"),
    box(134, 174, 52, 64, "Cohort 3: POP study\nn = 256"),
    # -- row 2: outcome --
    rowlab(71, 89, "Outcome"),
    bandr(14, 124, 71, 89, "orange"), bandr(130, 178, 71, 89, "orange"),
    box(18, 66, 74, 86, "69 FGR (49.3%)\n71 controls"),
    box(72, 120, 74, 86, "50 FGR (30.7%)\n113 controls"),
    box(134, 174, 74, 86, "80 FGR (31.3%)\n176 controls"),
    sch_arrow(42, 64, 42, 74), sch_arrow(96, 64, 96, 74), sch_arrow(154, 64, 154, 74),
    # -- row 3: analysis (discovery) and evaluation (validation) --
    rowlab(93, 137, "Analysis"),
    bandr(14, 124, 93, 137, "purple"), bandr(130, 178, 93, 137, "rose"),
    box(18, 120, 96, 104.5, "Differential abundance, FGR vs control (limma; Fig. 1); top 200 aptamers per cohort"),
    sch_arrow(42, 86, 42, 96), sch_arrow(96, 86, 96, 96),
    box(18, 50, 109, 130, "Single proteins and\ntwo-protein ratios\n\nFigs 2, 3;\nExtended Data Figs 2, 3"),
    box(53.5, 86.5, 109, 130, "Long lists:\nlog-ratio models (CPOP),\n35 and 20 pairs\n\nFig. 4;\nExtended Data Fig. 5"),
    box(90, 120, 109, 130, "Short lists:\nfour-protein panels\nby multi-objective\noptimisation\n\nFig. 5;\nExtended Data Fig. 4"),
    sch_arrow(34, 104.5, 34, 109), sch_arrow(70, 104.5, 70, 109), sch_arrow(86.5, 119.5, 90, 119.5),
    box(134, 174, 96, 104.5, "Models fixed on\ndiscovery data"),
    box(134, 174, 109, 130, "AUC (95% CI)\n\nSensitivity at 90%\nand 80% specificity"),
    sch_arrow(154, 86, 154, 96), sch_arrow(154, 104.5, 154, 109),
    sch_path(c(34, 34, 127, 127, 134), c(130, 133.5, 133.5, 100.25, 100.25)),
    sch_arrow(70, 130, 70, 133.5, head = FALSE), sch_arrow(105, 130, 105, 133.5, head = FALSE)
  )
  p <- sch_canvas(L, W, H)
  save_fig(p, "ExtendedDataFig1", W, H)
}

if (want("ed4")) {
  W <- 180; H <- 106
  L <- c(
    # outer repetition frame
    annotate("rect", xmin = 27, xmax = 179, ymin = -104, ymax = -1, fill = "#F7F7F7",
             colour = COL[["grey"]], linewidth = 0.5 * LWD, linetype = "22"),
    sch_text(28.5, 101.8, "Repeated 50 times", size = 6.5, hjust = 0),
    # full cohorts
    sch_box(1, 23, 26, 38, "Cohort 1\nfull dataset", fill = tint[["disc"]], face = "bold"),
    sch_box(1, 23, 66, 78, "Cohort 2\nfull dataset", fill = tint[["c2"]], face = "bold"),
    # 70/30 split
    sch_box(30, 54, 4, 15, "30% cohort 1\nheld out for\nexternal validation", fill = tint[["disc"]]),
    sch_box(30, 54, 27, 37, "70% cohort 1\nmodel building", fill = tint[["disc"]]),
    sch_box(30, 54, 67, 77, "70% cohort 2\nmodel building", fill = tint[["c2"]]),
    sch_box(30, 54, 89, 100, "30% cohort 2\nheld out for\nexternal validation", fill = tint[["c2"]]),
    # junction at x = 25, clear of the dashed frame edge at x = 27 (0.5 mm apart read as one smudged line)
    sch_path(c(23, 25, 25, 30), c(32, 32, 9.5, 9.5)), sch_arrow(25, 32, 30, 32),
    sch_path(c(23, 25, 25, 30), c(72, 72, 94.5, 94.5)), sch_arrow(25, 72, 30, 72),
    # internal splits
    annotate("rect", xmin = 57, xmax = 82, ymin = -88, ymax = -16, fill = "white",
             colour = COL[["grey"]], linewidth = 0.5 * LWD, linetype = "22"),
    sch_text(69.5, 85.5, "5 initialisations", size = 6.5),
    sch_box(59, 80, 19, 28, "49% cohort 1\ntraining", fill = tint[["disc"]]),
    sch_box(59, 80, 31, 40, "21% cohort 1\ninternal validation", fill = tint[["disc"]]),
    sch_box(59, 80, 61, 70, "49% cohort 2\ntraining", fill = tint[["c2"]]),
    sch_box(59, 80, 73, 82, "21% cohort 2\ninternal validation", fill = tint[["c2"]]),
    sch_path(c(54, 56.5, 56.5, 59), c(32, 32, 23.5, 23.5)), sch_path(c(56.5, 56.5, 59), c(32, 35.5, 35.5)),
    sch_path(c(54, 56.5, 56.5, 59), c(72, 72, 65.5, 65.5)), sch_path(c(56.5, 56.5, 59), c(72, 77.5, 77.5)),
    # MOO
    annotate("rect", xmin = 85, xmax = 125, ymin = -88, ymax = -7.5, fill = "#FFFBEA",
             colour = COL[["grey"]], linewidth = 0.5 * LWD, linetype = "22"),
    sch_text(105, 11, "Multi-objective optimisation", face = "bold"),
    sch_text(105, 85.5, "Repeated 10 times", size = 6.5),
    sch_box(87, 123, 15.5, 37, "Train: 49% cohort 1\nEvaluate: 21% cohort 2\n\nObjective 1: mean sensitivity\nat 90% specificity\nObjective 3: variance of\nsensitivity at 90% specificity"),
    sch_box(87, 123, 59, 81, "Train: 49% cohort 2\nEvaluate: 21% cohort 1\n\nObjective 2: mean sensitivity\nat 90% specificity\nObjective 4: variance of\nsensitivity at 90% specificity"),
    sch_box(87, 123, 42, 54, "Objective 5:\n|objective 1 − objective 2|"),
    sch_arrow(80, 23.5, 87, 23.5), sch_arrow(80, 77.5, 87, 77.5),
    sch_path(c(80, 82.6, 82.6, 87), c(35.5, 35.5, 70, 70)), sch_path(c(80, 84.2, 84.2, 87), c(65.5, 65.5, 30, 30)),
    sch_arrow(105, 37, 105, 42), sch_arrow(105, 59, 105, 54),
    # post-hoc
    sch_box(130, 160, 9.5, 17, "Pareto-optimal panels", fill = tint[["grey"]]),
    sch_box(130, 160, 21, 32, "Filter: sensitivity at\n90% specificity > 0.5\nin both directions", fill = tint[["grey"]]),
    sch_box(130, 160, 37, 54, "Post-hoc selection\n1 inclusion frequency\n2 highest sensitivity\n3 biological pathway", fill = tint[["grey"]]),
    sch_box(130, 160, 59, 67, "Top four-protein panels", fill = tint[["grey"]], face = "bold"),
    sch_box(130, 160, 72, 80, "GLM fitted on\n70% subsets", fill = tint[["grey"]]),
    sch_path(c(125, 127.5, 127.5, 130), c(46.5, 46.5, 13.25, 13.25)),
    sch_arrow(145, 17, 145, 21), sch_arrow(145, 32, 145, 37), sch_arrow(145, 54, 145, 59),
    sch_arrow(145, 67, 145, 72),
    # external validation
    sch_box(163, 178, 64, 88, "External\nvalidation\n\nAUC and\nsensitivity\nat 90%\nspecificity", fill = tint[["val"]]),
    sch_arrow(160, 76, 163, 76),
    sch_path(c(54, 170.5, 170.5), c(5.5, 5.5, 64)),
    sch_path(c(54, 170.5, 170.5), c(94.5, 94.5, 88))
  )
  p <- sch_canvas(L, W, H)
  save_fig(p, "ExtendedDataFig4", W, H)
}

# ---- DeLong tests: AUC comparisons for Figs 2-5 ----
# Paired DeLong tests (same women scored by both markers) within each cohort, and unpaired
# DeLong tests between Discovery and Validation for each marker. Scores are those plotted
# (direction fixed on Discovery; models: Discovery = 10 x 5-fold CV, Validation = frozen
# model). Model vs ratio comparisons are in Validation only: the ratios were chosen on the
# Discovery samples, and the models' CV scores cover the 282-sample analysis set, not the
# 303 of the workbooks. Holm adjustment within each comparison family and cohort.
if (want("delong")) {
  singles_ <- c("BMP1", "MAN1A2", "SEMA6A", "SVEP1")
  ratios_  <- c("SORCS1/SVEP1", "SORCS1/SEMA6A", "SCARA5/SEMA6A")
  models_  <- c("Long list 1", "Long list 2", "Short list 1", "Short list 2", "Short list 3")
  stopifnot(all(c(singles_, ratios_, models_) %in% names(scores)))
  roc_of <- function(mk, cc, ids = NULL) {
    x <- filter(scores[[mk]], cohort == cc)
    if (!is.null(ids)) x <- x[match(ids, x$id), ]
    roc_nm(x$status, x$score)
  }
  paired <- function(family, a, b, cc) {
    ids <- intersect(filter(scores[[a]], cohort == cc)$id, filter(scores[[b]], cohort == cc)$id)
    ya <- filter(scores[[a]], cohort == cc); yb <- filter(scores[[b]], cohort == cc)
    stopifnot(identical(ya$status[match(ids, ya$id)], yb$status[match(ids, yb$id)]))
    r1 <- roc_of(a, cc, ids); r2 <- roc_of(b, cc, ids)
    t <- pROC::roc.test(r1, r2, method = "delong", paired = TRUE)
    tibble(family = family, cohort = cc, marker_1 = a, marker_2 = b, design = "paired",
           n = length(ids), n_fgr = sum(r1$response == "FGR"),
           auc_1 = as.numeric(pROC::auc(r1)), auc_2 = as.numeric(pROC::auc(r2)),
           diff = auc_1 - auc_2, diff_lo = t$conf.int[1], diff_hi = t$conf.int[2],
           z = unname(t$statistic), p = t$p.value)
  }
  unpaired <- function(family, mk) {
    r1 <- roc_of(mk, DISC); r2 <- roc_of(mk, VAL)
    t <- pROC::roc.test(r1, r2, method = "delong", paired = FALSE)
    tibble(family = family, cohort = "Discovery vs Validation", marker_1 = mk, marker_2 = mk,
           design = "unpaired", n = length(r1$response) + length(r2$response),
           n_fgr = sum(r1$response == "FGR") + sum(r2$response == "FGR"),
           auc_1 = as.numeric(pROC::auc(r1)), auc_2 = as.numeric(pROC::auc(r2)),
           diff = auc_1 - auc_2, diff_lo = NA_real_, diff_hi = NA_real_,
           z = unname(t$statistic), p = t$p.value)
  }
  cmb <- function(v) asplit(t(combn(v, 2)), 1)
  grid <- function(a, b) asplit(as.matrix(expand.grid(a, b, stringsAsFactors = FALSE)), 1)
  dl <- bind_rows(
    lapply(c(DISC, VAL), function(cc) bind_rows(
      lapply(cmb(singles_), function(x) paired("Fig. 2: single vs single", x[1], x[2], cc)),
      lapply(grid(ratios_, singles_), function(x) paired("Fig. 3: ratio vs single", x[1], x[2], cc)))),
    lapply(grid(models_[1:2], ratios_), function(x) paired("Fig. 4: long list vs ratio", x[1], x[2], VAL)),
    lapply(grid(models_[3:5], ratios_), function(x) paired("Fig. 5: four-protein model vs ratio", x[1], x[2], VAL)),
    lapply(c(singles_, ratios_, models_), function(mk) unpaired("Discovery vs Validation", mk))
  ) |>
    group_by(family, cohort) |> mutate(p_holm = p.adjust(p, "holm")) |> ungroup()
  write.csv(dl, file.path(OUT, "delong_tests.csv"), row.names = FALSE)
  print(as.data.frame(mutate(dl, across(c(auc_1, auc_2, diff, diff_lo, diff_hi, z), \(v) round(v, 3)),
                             across(c(p, p_holm), \(v) signif(v, 2)))))
}

# ---- every number shown in a figure ----
if (length(numbers)) {
  f <- file.path(OUT, "figure_numbers.csv")
  old <- if (file.exists(f)) read.csv(f) else NULL
  new <- bind_rows(lapply(numbers, function(d) mutate(d, across(everything(), as.character))))
  if (!is.null(old)) old <- filter(mutate(old, across(everything(), as.character)), !figure %in% names(numbers))
  write.csv(bind_rows(old, new), f, row.names = FALSE)
}

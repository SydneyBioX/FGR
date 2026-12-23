# Shared figure style for the manuscript (Nature Medicine final-artwork specifications).
#
# Nature research journals, "Guide to preparing final artwork":
#   * width: 88 mm (one column) or 180 mm (two columns); height <= ~185-225 mm (two columns)
#   * sans-serif text (Arial/Helvetica), 5-7 pt; panel labels lowercase bold (7 pt, within the 5-7 pt rule)
#   * RGB colour; graphs and schematics as editable vector files (PDF/EPS/AI);
#     bitmaps >= 300 dpi
#   * Extended Data: each figure fits on one page
# Colours: Okabe-Ito, checked for colour-vision deficiency (deutan/protan/tritan).
suppressPackageStartupMessages({
  library(ggplot2)
  library(patchwork)
})

FIG_FONT   <- "Arial"
FIG_W1     <- 88      # mm, one column
FIG_W2     <- 180     # mm, two columns
PT         <- ggplot2::.pt          # mm per pt for geom text sizes
LWD        <- 1 / 2.845276          # 1 pt in ggplot linewidth units (mm-ish)

# Okabe-Ito colours; validated as a set (scripts/validate_palette.js, all checks pass)
COL <- c(
  discovery  = "#0072B2",   # blue
  validation = "#D55E00",   # vermillion
  third      = "#009E73",   # bluish green
  grey       = "#8C8C8C",
  lightgrey  = "#D9D9D9",
  ink        = "#000000"   # pure black: dark grey text reads as faded at 5-7 pt
)

theme_nm <- function(base_size = 7) {
  # `+` (not %+replace%) so every element keeps family = FIG_FONT from the base theme;
  # replacing `text` dropped the family and axis text fell back to the device's Helvetica.
  theme_classic(base_size = base_size, base_family = FIG_FONT) +
    theme(
      text              = element_text(family = FIG_FONT, colour = COL[["ink"]], size = base_size),
      axis.text         = element_text(colour = COL[["ink"]], size = 6.5),
      # markdown titles: log<sub>2</sub> renders as a real Arial subscript (0.8 x 7 = 5.6 pt);
      # Arial has no Unicode subscript digits, so "log₂" fell back to another font
      axis.title.x      = ggtext::element_markdown(size = 7, margin = margin(t = 2.75)),
      axis.title.y      = ggtext::element_markdown(size = 7, angle = 90, margin = margin(r = 2.75)),
      axis.line         = element_line(linewidth = 0.5 * LWD, colour = COL[["ink"]]),
      axis.ticks        = element_line(linewidth = 0.5 * LWD, colour = COL[["ink"]]),
      axis.ticks.length = unit(1, "mm"),
      plot.title        = element_text(size = 7, face = "plain", hjust = 0.5,
                                       margin = margin(b = 1.5)),
      plot.subtitle     = element_text(size = 6.5, hjust = 0.5),
      legend.text       = element_text(size = 6.5),
      legend.title      = element_text(size = 7),
      legend.key.size   = unit(3, "mm"),
      legend.background = element_blank(),
      strip.background  = element_blank(),
      strip.text        = element_text(size = 7),
      plot.tag          = element_text(size = 7, face = "bold", family = FIG_FONT),
      plot.margin       = margin(2, 2, 2, 2, "mm")
    )
}

# Axis numbers with a true minus sign (U+2212) rather than a hyphen
lab_minus <- scales::label_number(style_negative = "minus")

# Lowercase bold panel tags, as in Nature journals
tag_panels <- function(p) p + plot_annotation(tag_levels = "a") &
  theme(plot.tag = element_text(size = 7, face = "bold", family = FIG_FONT),
        plot.tag.position = c(0, 1))

# PDF device. On macOS use Quartz: it places glyphs at exact fractional positions and embeds
# Arial. cairo_pdf (Pango 1.50) rounds every glyph position to a whole point, which at 5-7 pt
# gives visibly uneven letter spacing. Both draw plotmath Greek (e.g. expression(beta)) from
# the Symbol font, as Nature asks.
pdf_device <- function(filename, width, height, ...) {
  if (capabilities("aqua")) {
    grDevices::quartz(type = "pdf", file = filename, width = width, height = height, ...)
  } else {
    grDevices::cairo_pdf(filename, width = width, height = height, ...,
                         symbolfamily = grDevices::cairoSymbolFont("Symbol"))
  }
}

# Save a figure as vector PDF (submission), 300-dpi TIFF (Extended Data upload) and
# 300-dpi PNG (for embedding in Word drafts).
save_fig <- function(p, name, width = FIG_W2, height, dir = "output/figures") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  f <- file.path(dir, name)
  ggsave(paste0(f, ".pdf"), p, width = width, height = height, units = "mm", bg = "white",
         device = pdf_device)
  ggsave(paste0(f, ".tiff"), p, width = width, height = height, units = "mm", bg = "white",
         dpi = 300, device = ragg::agg_tiff, compression = "lzw")
  ggsave(paste0(f, ".png"), p, width = width, height = height, units = "mm", bg = "white",
         dpi = 300, device = ragg::agg_png)
  invisible(f)
}

# ---- ROC helpers (same definitions as analysis/02_paper_tables.R) ----
# Levels (Cohort, FGR), direction "<" (higher score = FGR); callers flip the sign of a
# marker whose direction (set on Discovery) is "lower in FGR".
roc_nm <- function(y, s) pROC::roc(factor(y, levels = c("Cohort", "FGR")), s,
                                   levels = c("Cohort", "FGR"), direction = "<", quiet = TRUE)

# Highest sensitivity among thresholds with specificity >= target
sens_at <- function(r, target) {
  t <- data.frame(thr = r$thresholds, spec = r$specificities, sens = r$sensitivities)
  t <- t[is.finite(t$thr) & t$spec >= target - 1e-12, ]
  max(t$sens)
}

roc_summary <- function(y, s, curve, targets = c(0.90, 0.80, 0.70)) {
  r  <- roc_nm(y, s)
  ci <- as.numeric(pROC::ci.auc(r, method = "delong"))
  data.frame(curve = curve, n = length(y), n_fgr = sum(y == "FGR"),
             auc = ci[2], auc_lo = ci[1], auc_hi = ci[3],
             t(setNames(vapply(targets, function(t) sens_at(r, t), 0),
                        sprintf("sens%02d", round(100 * targets)))),
             check.names = FALSE)
}

roc_path <- function(y, s, curve) {
  r <- roc_nm(y, s)
  d <- data.frame(fpr = 1 - r$specificities, tpr = r$sensitivities)
  d <- d[order(d$fpr, d$tpr), ]
  d$curve <- curve
  d
}

fmt_auc <- function(a, lo, hi) sprintf("%.2f (%.2f–%.2f)", a, lo, hi)

# One ROC panel in the style of recent Nature Medicine papers: square plot, unit axes,
# diagonal reference, and underneath a compact key-table giving, for each curve, its
# colour, AUC (95% CI) and sensitivity at 90% and 80% specificity.
#   paths:  rows from roc_path(); summ: rows from roc_summary(); cols: named colours
# Key under each ROC panel: "legend" (default) = colour key only, collected once per figure by
# roc_collect(); the AUCs and sensitivities go in the figure legend and Supplementary Tables.
# "table" = the earlier key-table with AUC (95% CI) and sensitivity printed under each panel.
ROC_KEY <- "legend"
roc_collect <- function(p) {
  if (ROC_KEY == "legend") p + plot_layout(guides = "collect") & theme(legend.position = "bottom")
  else p
}

roc_panel <- function(paths, summ, cols, title = NULL, tag = NULL, key = ROC_KEY) {
  summ$curve  <- factor(summ$curve, levels = names(cols))
  summ        <- summ[order(summ$curve), ]
  paths$curve <- factor(paths$curve, levels = names(cols))
  ax <- function(nm) list(name = nm, limits = c(0, 1), breaks = seq(0, 1, 0.2),
                          labels = c("0", "0.2", "0.4", "0.6", "0.8", "1.0"),
                          expand = expansion(add = 0.015))
  g <- ggplot(paths, aes(fpr, tpr, colour = curve)) +
    geom_abline(slope = 1, intercept = 0, colour = COL[["grey"]], linewidth = 0.5 * LWD,
                linetype = "22") +
    geom_step(direction = "hv", linewidth = 1 * LWD) +
    scale_colour_manual(NULL, values = cols,
                        guide = if (key == "legend") guide_legend(override.aes = list(linewidth = 1.6 * LWD))
                                else "none") +
    do.call(scale_x_continuous, ax("1 – specificity")) +
    do.call(scale_y_continuous, ax("Sensitivity")) +
    coord_fixed() + theme_nm()
  if (!is.null(title)) g <- g + ggtitle(title)
  if (!is.null(tag))   g <- g + labs(tag = tag)
  if (key == "legend") return(g + theme(legend.key.width = unit(5, "mm")))

  # key-table, x in table units (0-9.7 spans the panel): swatch 0-0.5, name from 0.65,
  # AUC (95% CI) left-aligned at 3.05, sensitivity columns centred at 7.65 and 9.0 under a
  # two-line spanner (one line would be wider than its two columns at 6 pt).
  nr  <- nrow(summ)
  txt <- function(x, y, lab, hjust = 0.5)
    annotate("text", x = x, y = y, label = lab, hjust = hjust, size = 6 / PT,
             family = FIG_FONT, colour = COL[["ink"]])
  xa <- 3.05; x90 <- 7.65; x80 <- 9.0; xs <- (x90 + x80) / 2
  rows <- seq_len(nr) + 2.2
  t <- ggplot() +
    txt(xs, -0.25, "Sensitivity at") + txt(xs, 0.4, "specificity") +
    annotate("segment", x = x90 - 0.45, xend = x80 + 0.45, y = 0.9, yend = 0.9,
             linewidth = 0.3 * LWD, colour = COL[["ink"]]) +
    txt(xa, 1.45, "AUC (95% CI)", hjust = 0) + txt(x90, 1.45, "90%") + txt(x80, 1.45, "80%") +
    annotate("segment", x = 0, xend = 9.7, y = 1.95, yend = 1.95, linewidth = 0.4 * LWD,
             colour = COL[["ink"]]) +
    annotate("segment", x = 0, xend = 0.5, y = rows, yend = rows, colour = cols[as.character(summ$curve)],
             linewidth = 1.6 * LWD) +
    txt(0.65, rows, as.character(summ$curve), hjust = 0) +
    txt(xa, rows, fmt_auc(summ$auc, summ$auc_lo, summ$auc_hi), hjust = 0) +
    txt(x90, rows, sprintf("%.2f", summ$sens90)) +
    txt(x80, rows, sprintf("%.2f", summ$sens80)) +
    scale_y_reverse(limits = c(max(rows) + 0.5, -0.75), expand = c(0, 0)) +
    scale_x_continuous(limits = c(0, 9.7), expand = c(0, 0)) +
    coord_cartesian(clip = "off") +
    theme_void(base_family = FIG_FONT)
  g / t + plot_layout(heights = c(1, 0.075 * (nr + 2.95)))
}

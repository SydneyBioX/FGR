# FGR

Analysis code for **"A two-protein maternal plasma signature predicts fetal growth restriction"**
(Bartho, Kang et al.; citation to be added on publication).

Maternal plasma at 36 weeks' gestation was profiled with the SomaScan 7K assay in two
Melbourne case cohorts (Discovery, cohorts 1 and 2) and an independent Cambridge cohort
from the Pregnancy Outcome Prediction study (Validation, cohort 3). Fetal growth
restriction (FGR) is defined as birthweight below the 3rd centile.

This repository reproduces every table, figure and statistical test in the manuscript from
the raw SomaScan exports. The models in Tables 3-4 and Figs 4-5 were selected beforehand
(CPOP and multi-objective optimisation, see Methods) and are included as frozen definitions
in [`R/panels.R`](R/panels.R); step 6 reruns the selection of the two long lists and step 7
derives the short lists from the optimisation output in [`moo/`](moo).

## Data

The data are participant-level and are **not** included. They are available from the study
investigators under a data-sharing agreement. [`data/README.md`](data/README.md) lists the
files required and where to put them; [`data/manifest.csv`](data/manifest.csv) records
their MD5 checksums so that `run_all.R` can confirm the inputs are the ones analysed.

## Running

From the repository root, with the input files in `data/`:

```sh
Rscript run_all.R
```

This checks the inputs, runs steps 1-5 and 7 in fresh R sessions and writes everything to
`output/` (git-ignored). It takes about 3 minutes. `Rscript run_all.R --selection` also
runs step 6 (about 10 more minutes; needs the CPOP package). Steps can also be run on
their own, after step 1:

| Step | Script | Produces |
|---|---|---|
| 1 | [`analysis/01_build_data.R`](analysis/01_build_data.R) | Analysis objects from the raw exports (`output/sce/`): Discovery 282 samples; Cambridge 256 labelled samples (80 FGR, 176 controls) |
| 2 | [`analysis/02_paper_tables.R`](analysis/02_paper_tables.R) | Every value in Tables 1-4 (`output/tables/tables_1_4.csv`) |
| 3 | [`analysis/03_sap_validation.R`](analysis/03_sap_validation.R) | Validation of the pre-specified models in Cambridge, with sensitivity analyses (`output/sap_validation/metrics.csv`) |
| 4 | [`analysis/04_paper_figures.R`](analysis/04_paper_figures.R) | Figs 1-5, Extended Data Figs 1-5 and the DeLong tests (`output/figures/`, with the plotted values in `output/figures/source_data/`) |
| 5 | [`analysis/05_tables_xlsx.R`](analysis/05_tables_xlsx.R) | Tables 1-4 as a formatted workbook (`output/tables/Tables_1-4.xlsx`) |
| 6 | [`analysis/06_panel_selection.R`](analysis/06_panel_selection.R) | Reruns the selection of Long lists 1 and 2 and compares it with `R/panels.R` (`output/selection/`) |
| 7 | [`analysis/07_short_lists.R`](analysis/07_short_lists.R) | Derives Short lists 1 and 3 from the MOO output (`moo/moo_output.csv`) and compares them with `R/panels.R` (`output/selection/short_lists.txt`); needs no participant data |

`Rscript analysis/04_paper_figures.R fig1 fig3` draws selected figures only.

Shared code is in [`R/`](R):

| File | Contents |
|---|---|
| `sce_from_excel.R`, `load_sce.R` | Read the SomaScan exports into `SingleCellExperiment` objects; load them |
| `panels.R` | The frozen long-list (log-ratio pairs) and short-list (four-protein) models |
| `panel_models.R` | Model fitting: logistic regression on a protein panel; GLM on fixed log-ratio pairs |
| `workbook_roc.R` | Single-protein and ratio values from the Singles workbooks (Tables 1-2, Figs 2-3) |
| `utils_metrics.R` | AUC and sensitivity at fixed specificity |
| `figure_theme.R` | Figure style (Nature final-artwork specifications) and ROC helpers |
| `git_sha.R` | Records the code version next to each output |

## Methods in brief

- **Long lists (CPOP).** CPOP on all pairwise log-ratios of 200 candidate proteins,
  trained on cohorts 1 and 2. The candidates came from a differential-abundance pre-screen
  (step 6). Step 6 reproduces Long list 1 exactly (35 pairs, same coefficients). Long list
  2 is the pairs selected in at least 48 of 50 CPOP fits; the seeds of the original fits
  were not recorded, and with seeds 101-150 all 20 of its pairs are selected
  (`output/selection/summary.txt`).
- **Short lists (MOO).** A multi-objective evolutionary search over four-protein panels,
  scored on cohorts 1 and 2 only (code and output in [`moo/`](moo); see
  [`moo/README.md`](moo/README.md)). Step 7 derives Short list 1 (the most frequent
  proteins among the returned panels) and Short list 3 (the highest mean sensitivity) from
  the output. Short list 2 was chosen by biological relevance. The search was not seeded
  and cannot be rerun to give identical panels; the panels are fixed inputs to every
  analysis.
- **Use of the Cambridge cohort.** The 51 samples of the Cambridge 20% interim release
  (17 FGR, 34 controls) were part of the CPOP pre-screen and were used when comparing
  candidate short lists. The other 205 Cambridge samples (63 FGR) were not used at any
  stage of model development; every model is validated on all 256 samples and on these
  205 separately (`output/sap_validation/metrics.csv`, `cambridge_set = "excl20"`).
- **Validation.** Models are fitted once on all Discovery samples; the coefficients are
  frozen and applied unchanged to Cambridge.
- **Discovery performance** for the multi-protein models (Tables 3-4, Figs 4-5) is
  estimated by 10 × 5-fold stratified cross-validation on the 282 Discovery samples, with
  the model refitted within each fold.
- **Operating points.** Sensitivity at 90% or 80% specificity is the highest sensitivity
  among thresholds with at least that specificity, determined within each cohort. PPV and
  NPV are calculated at 3% prevalence. AUC 95% CIs by DeLong; AUCs are compared with
  DeLong's test, Holm-adjusted within each comparison family. All tests are two-sided.
- **Differential abundance** (Fig. 1): limma-trend on log2 RFU, FGR vs control adjusted for
  cohort, Benjamini-Hochberg FDR; pathway enrichment by preranked GSEA (fgsea) on Reactome.

## Software

Run with R 4.5.0. Packages (version used):

- CRAN: caret 7.0.1, data.table 1.18.2.1, dplyr 1.2.0, ggforce 0.5.0, ggplot2 4.0.2,
  ggraph 2.2.2, ggrepel 0.9.7, ggtext 0.1.2, glmnet 4.1.10, igraph 2.2.2, msigdbr 25.1.1,
  openxlsx 4.2.8.1, patchwork 1.3.2, png 0.1.8, pROC 1.19.0.1, purrr 1.2.1, ragg 1.5.0,
  readxl 1.4.5, scales 1.4.0, SomaDataIO 6.5.0, stringr 1.6.0, tibble 3.3.1, tidyr 1.3.2
- Bioconductor: fgsea 1.36.2, limma 3.66.0, scater 1.38.0, scuttle 1.20.0,
  SingleCellExperiment 1.32.0
- GitHub, step 6 only: CPOP 0.1.0
  (`remotes::install_github("SydneyBioX/CPOP@46232a31344ae38495ee035967fc53d81405b10b")`)
- The MOO code in `moo/code/` (not run by `run_all.R`) uses Python 3 with numpy, pandas,
  scikit-learn and scanpy.

Figures use the Arial font. Each run writes `sessionInfo()` and the git commit to
`output/tables/session_info.txt` and `output/sap_validation/session_info.txt`.

## Licence

[CC0 1.0 Universal](LICENSE). If you use this code, please cite the paper.

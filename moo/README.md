# Multi-objective optimisation (MOO) for the four-protein short lists

This folder holds the optimisation code (by Wenze Ding, September 2025) and the panels it
returned, from which Short lists 1 and 3 were derived.

## Code

| File | Role |
|---|---|
| [`code/main.py`](code/main.py) | Driver: runs the evolutionary search over four-protein panels (population 15, 1,000 panel evaluations, 10 in parallel) and calls `step.R` to score each panel |
| [`code/evo.py`](code/evo.py) | Evolutionary algorithm: random initial panels, single-protein mutation, survival by non-dominated sorting with reference-direction niching |
| [`code/step.R`](code/step.R) | Scores one panel on Discovery cohorts 1 and 2 (below) |

Scoring of a panel (`step.R`): a logistic regression on the four log-transformed protein
levels is fitted on a random 60% of one cohort and tested on 60% of the other, in both
directions (cohort 1 → 2 and 2 → 1), recording AUC and sensitivity at 90% specificity; this
is repeated over three random splits. A model fitted on the pooled 60% of both cohorts is
then tested on the remaining 40% (`auc_valid`, `sens_valid`). These metrics are the
objectives of the search. Only Discovery data are used; no Cambridge samples enter the
optimisation.

`step.R` starts from a `SingleCellExperiment` object `sce` of the Discovery data. In the
author's other scripts of the same period, `sce` holds the ANML-normalised values (RFU,
log-transformed in the model) from the Discovery workbook, with pre-eclampsia cases
excluded and the label in `Case_CONTROL_using` (1 = FGR); those scripts also drop samples
141_A, 72_A and 158_A from cohort 1, which `step.R` itself does not do.

The code is provided as run, to document the procedure. It cannot be rerun to reproduce
the panels exactly: the random number generators were not seeded, the search space (the
JSON list of candidate SeqIds read by `main.py`) was not kept, and `step.R` is the scoring
core without the wrapper that loads the data and the panel passed by `main.py`.

## Output

[`moo_output.csv`](moo_output.csv) contains the panels returned by the search. It holds
panel-level results only, with no participant data.

| Column | Content |
|---|---|
| `MOO_repeat` | MOO run (1-5) |
| `protein_1` … `protein_4` | SomaScan SeqIds of the panel |
| `protein_1_name` … `protein_4_name` | Protein names |
| `auc_valid`, `sens_valid` | AUC and sensitivity at 90% specificity on the pooled 40% held-out Discovery samples (`step.R`) |

The file has 50 panels from 5 runs (11, 10, 6, 15 and 8 panels). Every panel has
`sens_valid` > 0.5, the filter applied to the MOO solutions before the short lists were
chosen.

## Short lists

[`analysis/07_short_lists.R`](../analysis/07_short_lists.R) derives the short lists from
`moo_output.csv` and compares them with [`R/panels.R`](../R/panels.R):

- **Short list 1**: the four SeqIds that appear in the most panels.
- **Short list 3**: the four SeqIds with the highest mean `sens_valid` across the panels
  that contain them. The MOO selected IL-22BP aptamer 9456-34; the paper evaluates
  IL-22BP as 5087-5, the first SeqId for IL-22BP in the lookup table.
- **Short list 2** was chosen by biological relevance and is not derived from this file.

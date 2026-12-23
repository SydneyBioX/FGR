# Multi-objective optimisation (MOO) output

[`moo_output.csv`](moo_output.csv) contains the four-protein panels returned by the
multi-objective optimisation run of September 2025, from which Short lists 1 and 3 were
derived. It holds panel-level results only, with no participant data.

| Column | Content |
|---|---|
| `MOO_repeat` | MOO run (1-5) |
| `protein_1` … `protein_4` | SomaScan SeqIds of the panel |
| `protein_1_name` … `protein_4_name` | Protein names |
| `auc_valid`, `sens_valid` | AUC and sensitivity at 90% specificity of the panel, as reported by the MOO run |

The file has 50 panels from 5 runs (11, 10, 6, 15 and 8 panels). Every panel has
`sens_valid` > 0.5, the filter applied to the MOO solutions before the short lists were
chosen. The validation metrics were computed on Discovery data (cohorts 1 and 2): the
values are not consistent with the 17 FGR cases of the Cambridge interim release.

[`analysis/07_short_lists.R`](../analysis/07_short_lists.R) derives the short lists from
this file and compares them with [`R/panels.R`](../R/panels.R):

- **Short list 1**: the four SeqIds that appear in the most panels.
- **Short list 3**: the four SeqIds with the highest mean `sens_valid` across the panels
  that contain them. The MOO selected IL-22BP aptamer 9456-34; the paper evaluates
  IL-22BP as 5087-5, the first SeqId for IL-22BP in the lookup table.
- **Short list 2** was chosen by biological relevance and is not derived from this file.

The code of the optimisation itself is not yet included.

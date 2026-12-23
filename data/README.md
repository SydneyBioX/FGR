# Input data

The input files contain participant-level data and are not distributed with this
repository. They are available from the study investigators under a data-sharing
agreement. Place them here with the names below; `run_all.R` checks each one against the
MD5 checksum in [`manifest.csv`](manifest.csv) before running.

```
data/
├── Discovery Cohort 7000 plex.anmlSMP_Data with Maternal Characteristics.xlsx
├── target_map.csv
├── cambridge/
│   ├── SS-2476148_v4.1_EDTAPlasma.hybNorm.medNormInt.plateScale.calibrate.anmlQC.qcCheck.anmlSMP.adat
│   ├── JK-SS-2476148_v4.1_EDTAPlasma.hybNorm.medNormInt.plateScale.calibrate.anmlQC.qcCheck.anmlSMP_20%_POPS.xlsx
│   └── 100% Maternal Characteristics_POPS_SS2476148.xlsx
├── singles/
│   ├── Single molecule data.xlsx
│   └── Ratio molecule data.xlsx
└── artwork/            (optional, Extended Data Fig. 1 only)
    ├── poster_pregnancy.png
    ├── poster_plasma_tube.png
    └── poster_placenta_fgr_vs_control.png
```

| File | Content |
|---|---|
| Discovery Cohort 7000 plex … .xlsx | SomaScan 7K, ANML-normalised: Melbourne cohorts 1 and 2, with group labels |
| `target_map.csv` | SomaScan SeqId to protein name |
| `cambridge/…anmlSMP.adat` | SomaScan 7K, ANML-normalised: Cambridge (POP study), full release |
| `cambridge/…_20%_POPS.xlsx` | Cambridge 20% interim release (51 samples): CPOP pre-screen (step 6) and subset analysis |
| `cambridge/100% Maternal Characteristics…` | Cambridge FGR / control labels |
| `singles/*.xlsx` | Per-marker values for the single proteins and two-protein ratios (one sheet per marker; Discovery and Cambridge columns), used for Tables 1-2 and Figs 2-3 |
| `artwork/*.png` | Illustrations for Extended Data Fig. 1. Not distributed; without them `run_all.R` draws every other figure |

The SomaScan data were processed by SomaLogic (hybridisation normalisation, plate scaling
and calibration, adaptive normalisation by maximum likelihood) before analysis.

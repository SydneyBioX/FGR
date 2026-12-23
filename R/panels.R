# Models evaluated in the paper (Tables 3-4, Figs 4-5), frozen as SomaScan SeqIds.
# They were selected before validation and pre-specified in the statistical analysis plan
# (11 Sep 2025): the long lists by CPOP (Cross-Platform Omics Prediction) feature selection
# (analysis/06_panel_selection.R), the short lists by multi-objective optimisation (MOO);
# see the paper's Methods. Besides Discovery cohorts 1 and 2, the 51 samples of the
# Cambridge 20% interim release were used in the CPOP pre-screen and when comparing
# candidate short lists. Where a protein has several aptamers, the first SeqId in the
# lookup table is used (e.g. IL-22BP = 5087-5).

# Short lists (four proteins)
panel_short_frequency   <- c(ODO2 = "23699-61", `Alcadein-beta` = "6291-55",
                             `Semaphorin-6A` = "5122-92", `SVEP1:EGF-like domains 4-6` = "11178-21")
panel_short_literature  <- c(`Ferritin light chain` = "15324-58", SOD = "2794-60",
                             `SVEP1:EGF-like domains 4-6` = "11178-21", NET4 = "3327-27")
# Short list 1: highest inclusion frequency; Short list 2: biological relevance;
# Short list 3: top four proteins by mean MOO sensitivity. Lists 1 and 3 are derived from
# moo/moo_output.csv in analysis/07_short_lists.R. For IL-22BP the MOO selected aptamer
# 9456-34; Short list 3 uses 5087-5 (see above).
panel_short_sensitivity <- c(`IL-22BP` = "5087-5", NET4 = "3327-27", Epo = "5813-58", LIRB4 = "6453-70")
# Short Model 3 as written in the SAP (the single best MOO four-protein panel); differs
# from Short list 3 evaluated in the paper. Used only in the deviation analysis
# (analysis/03_sap_validation.R).
panel_short_sap_doc_model3 <- c(`F171B:ECD` = "8851-42", `Ferritin light chain` = "15324-58",
                                `SVEP1:EGF-like domains 4-6` = "11178-21", PTPS = "12014-19")

# Long lists (log-ratio pairs "A--B" = log2 A - log2 B), frozen as in the SAP.
# Long list 1: the final CPOP model (35 pairs). Long list 2: the pairs selected in at
# least 48 of 50 repeated CPOP runs (20 pairs).
pairs_long_cpop <- c(
  "10438-19--8225-86",
  "11178-21--2981-9",
  "20137-49--3327-27",
  "2617-56--2714-78",
  "3294-55--3323-37",
  "5542-22--9216-100",
  "5934-1--8348-4",
  "6927-7--9715-15",
  "15324-58--6453-70",
  "17456-53--20221-26",
  "19333-4--22808-59",
  "3294-55--3322-52",
  "3326-58--6373-54",
  "10438-19--2794-60",
  "12014-19--21768-9",
  "13062-4--13103-125",
  "15426-5--5722-78",
  "19176-27--3171-57",
  "19446-1--7921-65",
  "22808-59--7085-81",
  "2421-7--5656-53",
  "2697-7--7922-5",
  "2790-54--5060-62",
  "6039-24--8240-207",
  "6383-90--7190-50",
  "10438-19--3043-49",
  "21827-7--21945-4",
  "25484-120--4450-26",
  "3504-58--9901-28",
  "10438-19--19176-27",
  "10627-87--7986-98",
  "21766-50--2421-7",
  "21768-9--6410-26",
  "21813-171--5934-1",
  "5122-92--8786-6")

pairs_long_top_inclusion <- c(
  "10438-19--2794-60",
  "10438-19--3043-49",
  "11178-21--2981-9",
  "15324-58--6453-70",
  "17456-53--20221-26",
  "2617-56--2714-78",
  "3294-55--3322-52",
  "3294-55--3323-37",
  "3326-58--6373-54",
  "5542-22--9216-100",
  "5934-1--8348-4",
  "6039-24--8240-207",
  "6383-90--7190-50",
  "6927-7--9715-15",
  "13062-4--13103-125",
  "19333-4--22808-59",
  "19446-1--7921-65",
  "21766-50--2421-7",
  "2421-7--5656-53",
  "2697-7--7922-5")
stopifnot(length(pairs_long_cpop) == 35, length(pairs_long_top_inclusion) == 20,
          all(pairs_long_top_inclusion %in% pairs_long_cpop))

# head_to_head_bootstrap - scope note

This directory contains a sensitivity analysis, not the primary manuscript comparison. Three distinct artifacts exist:

| Artifact | Contexts | Comparison |
|---|---|---|
| head_to_head_auc.csv (head_to_head.py AUC matrix; output not shipped) | 9 (training cohort included; GSE273763 not covered by this script) | all features, incl. PTGS2/NFE2L2 two-gene mean-z and frozen-logistic comparators |
| signature_vs_PTGS2_bootstrap.csv | 8 (training excluded) | signature vs PTGS2 single gene (from the published comparator pair), paired bootstrap |
| Manuscript Table S18 (ESM_25.csv) | 12 (the training cohort plus 11 non-training rows, three of them GSE273763 normalization variants) | the primary PTGS2/NFE2L2 two-gene comparison reported in the text |

The manuscript reports this head-to-head as a relative comparison over the non-training contexts of ESM_25; the direction of the mean difference is stable under every tabulated subset, and the result derives from ESM_25, not from this directory. GSE273763 scoring is covered by additional_analyses/gse273763_delong/.
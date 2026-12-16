# head_to_head_bootstrap - scope note

This directory contains a sensitivity analysis, not the primary manuscript comparison. Three distinct artifacts exist:

| Artifact | Contexts | Comparison |
|---|---|---|
| head_to_head_auc.csv (head_to_head.py AUC matrix; output not shipped) | 9 (training cohort included; GSE273763 not covered by this script) | all features, incl. PTGS2/NFE2L2 two-gene mean-z and frozen-logistic comparators |
| signature_vs_PTGS2_bootstrap.csv | 8 (training excluded) | signature vs PTGS2 single gene (from the published comparator pair), paired bootstrap |
| Manuscript Table S18 (ESM_24.csv) | 12 (training cohort, the ten validation contexts of the text, and the DESeq2 median-of-ratios sensitivity normalization) | the primary PTGS2/NFE2L2 two-gene comparison reported in the text |

The manuscript’s 0.858-vs-0.766 ten-context result derives from ESM_24, not from this directory. GSE273763 scoring is covered by additional_analyses/gse273763_delong/.
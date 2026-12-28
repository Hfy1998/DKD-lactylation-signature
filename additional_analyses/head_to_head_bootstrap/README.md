# Head-to-head paired bootstrap (signature versus PTGS2)

`signature_vs_PTGS2_bootstrap.csv` reports a paired-bootstrap comparison of the signature against PTGS2 single-gene scores over the eight non-training validation contexts (training excluded; B = 2,000 resamples).

Related outputs: `head_to_head.py` builds the AUC matrix across the training and validation contexts for all features (including PTGS2/NFE2L2 mean-z and frozen-logistic comparators; GSE273763 not covered by this script). Table S18 (ESM_25.csv) covers 11 contexts including the two GSE273763 normalization calibers (log2(CPM+1) and DESeq2 median-of-ratios); GSE273763 scoring is in `pipeline/09_validation.R` (raw-count matrix M, both calibers).

# Head-to-head paired bootstrap (signature versus PTGS2)

`signature_vs_PTGS2_bootstrap.csv` reports a paired-bootstrap comparison of the signature against PTGS2 single-gene scores over the eight non-training validation contexts (training excluded; B = 2,000 resamples).

Related outputs: `head_to_head.py` builds the AUC matrix across the training and validation contexts for all features (including PTGS2/NFE2L2 mean-z and frozen-logistic comparators; GSE273763 not covered by this script). Table S18 (ESM_25.csv) covers 12 contexts including the three GSE273763 normalization variants; GSE273763 scoring is in `additional_analyses/gse273763_delong/`.

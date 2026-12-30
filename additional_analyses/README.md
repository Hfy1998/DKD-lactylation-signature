# Additional exploratory analyses

One-off sensitivity and exploratory analyses referenced in the manuscript
that are not part of the `pipeline/`. Each sub-folder holds the
analysis script together with its frozen output table.

| Folder | Manuscript item | Script | Frozen output |
|---|---|---|---|
| `single_vs_signature_S9/` | Table S9 - single-gene versus signature AUCs with DeLong tests; `18b` recomputes the single-gene AUCs and DeLong tests under the as-trained (training-direction) scoring convention (the training-direction values referenced in the Table S9 note) | `18_single_vs_signature.R`, `18b_single_vs_signature_astrained.R` | `TableS9_single_vs_signature.csv`, `single_vs_signature_astrained.csv` |
| `control_sensitivity_S10/` | Table S10 - GSE104948 control-source sensitivity (living-donor / hypertensive-nephropathy controls) | `19_ld_sensitivity.R`, `19b_ld_direction.R` | `TableS10_control_sensitivity.csv` |
| `disease_arbitration_S15a/` | Table S15a - disease arbitration, proxy correlations, PDK2-PDK4 asymmetry (10,000-resample dependent-correlation bootstrap; all-sample and DKD-only paired bootstrap); `24b` stress-score-adjusted partials; `24c` macrophage specificity of the PDK2 coupling versus dendritic-cell scores - Table S31 (bootstrap dependent-overlapping-correlation tests; tubule/fibrosis-adjusted partial Spearman correlations). Partial Spearman correlations in 24/24b/24c follow the ppcor definition (Pearson correlation of the residuals after regressing the rank-transformed variables on the covariate ranks; two-sided P from the t approximation with n - k - 2 degrees of freedom) | `24_disease_arbitration.R`, `24b_stress_module_adjust.R`, `24c_macro_idc_asymmetry.R` | `TableS15a_disease_arbitration.csv` (built by `24e_build_tableS15a.py` from the 24 output, the 19g fixed-anchor medians, the `24d` FFPE proxy rows, and the GSE294519 tubular-proxy recomputation), `stress_adjusted.csv`, `macro_idc_asymmetry.csv` |
| `cytokine_podocyte_S15b/` | Table S15b - cytokine-axis and podocyte-module correlations | `26c_s15b_complete.R` | `TableS15b_cytokine_podocyte_module.csv` |
| `gse273763_immune_nnls_S17/` | Table S17 - GSE273763 ssGSEA and NNLS B-cell fractions under the two matrix-M calibers (log2CPM; DESeq2 median-of-ratios) | `step1_immune_gse273763.R`, `step1b_immune_nnls_gate.py`, `step1c_s17_corr_full.py`, `step2_build_tableS17.py` (joins the frozen step outputs into the formal 186-row table) | `TableS17_gse273763_immune.csv` (formal) + intermediate CSVs |
| `gse273763_delong/` | Archived re-scoring of the separately deposited quantification matrix C (not used by the paper) | `46_gse273763_score.py`, `map_gse273763_symbols.R` | — |
| `head_to_head_bootstrap/` | Head-to-head paired bootstrap (signature versus PTGS2, B = 2000) | `head_to_head.py` | `signature_vs_PTGS2_bootstrap.csv` |
| `2x_myeloid_ref/` | NNLS reference rebuild (section 2.6 sensitivity): combined GSE131882 kidney + GSE209781 disease-derived immune reference | `step1_annotate.R`, `step2_build_ref.R` | `ref_marker_list_combined.csv`, `ref_type_counts_combined.csv` |
| `2_cross_deconv/` | Reference-constrained NNLS deconvolution re-run on the bulk cohorts (section 2.6 cross-method sensitivity; B-cell fraction proxy) | `step1_extract.R`, `step2_deconv.py`, `step3_secondary.py` | `deconv_fractions_all.csv`, `deconv_group_tests.csv`, `deconv_pdk_correlations.csv` |
| `auc_ci_bootstrap/` | Uniform bootstrap 95% CIs for the frozen two-gene AUC in every Table 2 and Table S10 (control-source) context, complete-separation contexts included (percentile bootstrap, B = 4000, seed 42; DeLong CIs alongside) | `28_auc_bootstrap_ci.R` | `auc_bootstrap_ci.csv` |

The scripts read and write under the `results/aux/...` workspace layout;
GEO inputs follow the paths listed in `pipeline/README.md`. Run these
scripts with a workspace root as the working directory — `pipeline/`
after a full pipeline run (where `data/` and `results/` are regenerated,
including `results/frozen/` at step 8), or the repository root with GEO
inputs placed under `data/`; the repository root `results/` folder
mirrors the shipped reference inputs (`hub_genes.txt`, `frozen/`) at these script-relative paths. Annotated
single-cell objects are produced by `pipeline` step 10 and by
`2x_myeloid_ref/step1_annotate.R` from the GSE209781 RAW archive. The
per-cohort `bulk_*_subset/pheno.csv` extracts consumed by
`2_cross_deconv/step2_deconv.py` and `head_to_head_bootstrap/` are
produced by `2_cross_deconv/step1_extract.R`, which writes into
`additional_analyses/2_cross_deconv/` relative to the working directory
(its own directory in the archive layout, where the frozen copies ship);
`step2_deconv.py` and `step3_secondary.py` read and write in that same
script directory, so the three scripts chain without moving files when
run from the repository root as instructed above.

These analyses read the same frozen two-gene model as the main pipeline
(intercept 1.85981, PDK2 -1.76987, PDK4 -2.43690; see
`pipeline/frozen/final_model_coefficients.csv` (shipped archive; regenerated at `results/frozen/` by step 8)).

Required inputs under the workspace layout: the GSE294519 raw DSP matrix `data/GSE294519/GSE294519_Normalization_data_allsamples.txt.gz` (GEO supplementary file, used by `24e` for the `score_vs_tub_GSE294519` row), the GSE273763 raw-count matrix `data/GSE273763/GSE273763_DKD_GRCH38_forGEO_July2026_v2.txt.gz` (read by the S17 scripts, 09, 13 and 24d; primary caliber log2(CPM+1), DESeq2 median-of-ratios sensitivity; the separately deposited `GSE273763_countsmatrix_controlandDKDkidney.txt.gz` quantification matrix C is deprecated and not read), `results/aux/GSE131882_seurat_annotated.rds` (the object written by pipeline script 10 under `results/snrna/`, copied to `results/aux/` for these analyses), and, for `gse273763_delong/` only, `results/aux/4_new_cohort/GSE273763_counts_symbol.csv.gz` (generated by that folder's `map_gse273763_symbols.R` from the GEO counts matrix).
Supplementary-table copies carry presentation-level edits relative to the frozen outputs: ESM_20 and ESM_21 note fields use the final table wording (the two ESM_21 BH-sensitivity summary rows are reported in ESM_1), and the ESM_20 GPL24120 median rows carry the `19g` fixed training-anchor values (`train_z_gpl24120_medians.csv`); ESM_35 names the comparator column AUC_PTGS2_single_gene, adds a note column and carries the `B_valid` count written by `head_to_head.py` (resamples with at least two cases and two controls; B = 2,000 nominal, 1,697 and 1,278 in the two GSE104948 platform contexts); the packaged ESM_12 is generated from the archived sources by `single_vs_signature_S9/build_tableS9_packaged.py`, which merges 18's observed medians/direction columns with 18b's as-trained AUC and DeLong columns (all AUC and DeLong values follow the as-trained Table 2 convention), to ESM_34 (the `s34b` glucocorticoid-cluster audit), and to ESM_39 (built from `macro_idc_asymmetry.csv`); the ESM_36 GSE104948 platform-subset rows are built from `train_z_subsets.csv` (`19f`) for the fixed training-z anchors, from the `GSE104948_*_pooledsplit` rows of `pipeline/results/supplement/TableS18_head_to_head.csv` (`12_supplementary.R`) for the pooled 17-sample z split by platform, and from the Table 2 basis of `09_validation.R` for the GSE142025 stage subgroups (full-cohort z, subset by stage); ESM_35 (Table S27) follows the as-trained convention without re-orientation towards 0.5, with the same GSE142025 stage and GSE104948 pooled-split scores; the ESM_13 tumor-nephrectomy rows carry the within-platform z-standardized composite AUCs and CIs (the Table S28 sensitivity convention; the pooled-split Table 2 platform values are in ESM_25; the complete-separation DN_vs_TN_GPL22945 row uses the percentile bootstrap; the DN_vs_TN_GPL24120 row's 0.063-1.000 is the DeLong interval; both backfilled, aligned with the frozen tables), and the `direction_reversed` column is renamed `PDK4_direction_reversed` (the flag refers to the PDK4 member's observed direction only). The GitHub mirror also carries pipeline/results/supplement/ (TableS5, TableS16 and the full proteome rollups TableS22/TableS24; the zip ships the panel versions only).


`control_sensitivity_S10/` also holds `19c`/`19d`/`19e` for Table S28 (four non-FFPE external cohorts and GSE273763), `19f` for the GSE104948 platform subsets and the GSE142025 stage subgroups of Table S28 (`train_z_subsets.csv`), `19g` for the Table S15a GPL24120 fixed-anchor medians (`train_z_gpl24120_medians.csv`). `19c` and `19f` report AUCs as trained (Table 2 convention), so the direction-reversed GSE30528 glomerular row of Table S28 reads 0.094 / 0.051 with the direction-invariant 0.906 / 0.949 in its note; `19c` keeps the auto-oriented values in `*_oriented` columns (`train_z_sensitivity_rna.csv`).

# DKD Lactylation-Signature Analysis Pipeline

Code for the PDK2/PDK4 lactate-axis signature study in diabetic kidney disease (six-dataset (five-series) validation pipeline).

## Requirements

- R ≥ 4.6 with Bioconductor ≥ 3.20 — install all packages with `Rscript 00_install_packages.R` (exact tested versions in `frozen/sessionInfo_full.txt`)
- Python ≥ 3.10 with `Pillow` (`pip install -r python_requirements.txt`)

## Reproduction

```bash
Rscript 00_install_packages.R     # once
Rscript master.R                  # analysis + figures (~2-4 h)
python assemble_figures.py        # TIFF assembly (600 dpi, 174 mm)
python 14_standardize_letters.py  # panel lettering on the assembled TIFFs
python 15_strip_panel_titles.py --apply  # erase in-panel titles duplicated by the figure legends
```

Random seed = 42 throughout. Each step checks for its output before running; delete `results/` to force a full re-run.

### Frozen model, RNG alignment, and version tolerance

Step 8 freezes the canonical deviance-criterion fit (`cv.glmnet`, default `type.measure = "deviance"`; the `auc_criterion` column is kept for schema compatibility). The seed is restarted (`set.seed(42)`) and the reference call sequence replayed (23-gene CV fit -> full SVM-RFE ranking -> auxiliary fold draw -> hub-gene CV fit), pinning the RNG stream so that the frozen coefficients and the 200-sample bootstrap of the same step follow the same draws as the reference run. The frozen values are then asserted against the reference coefficients with `stopifnot(all.equal(..., tolerance = 1e-8))`, which halts on software-version drift. The shipped `frozen/` outputs are value-checked, not byte-identical: CSV float formatting and row order can vary across package versions.

## Pipeline

| Step | Script | Output |
|---|---|---|
| 0 | `00_install_packages.R` | R package installation |
| 1 | `01_data_qc.R` | Cohort QC and group census |
| 2 | `02_lactylation_geneset.R` | LRG list validation (n = 171 genes) |
| 3 | `03_deg_wgcna.R` | DEGs (limma) + WGCNA disease modules |
| 4 | `04_candidates.R` | Candidate LRG pool (n = 23) |
| 5 | `05_enrichment.R` | GO / Reactome / GSEA enrichment + per-module GO (S19) |
| 6 | `06_immune_ssgsea.R` | ssGSEA immune infiltration (training cohort) |
| 7 | `07_ml_screening.R` | LASSO + SVM-RFE + XGBoost consensus → 2 hub genes (PDK2, PDK4) |
| 8 | `08_model_freeze.R` | Penalized model freeze + 200-sample bootstrap |
| 9 | `09_validation.R` | Six-dataset (five-series) AUC / sens / spec / calibration / DCA |
| 10 | `10_snrna_localization.R` | Single-nucleus RNA-seq cell-type localization |
| 11 | `11_immune_replication.R` | GSE142025 replication + partial Spearman + MCP-counter (S21) |
| 12 | `12_supplementary.R` | Fig8B BH corrections (S20) + head-to-head (S18) |
| 13 | `13_figures.R` | All 9 figure canvases (600 dpi PNG panels) |
| — | `assemble_figures.py` | TIFF assembly (174 mm width) |
| 14 | `14_standardize_letters.py` | Standard panel lettering on the TIFFs |
| 15 | `15_strip_panel_titles.py` | Erase renderer titles duplicated by the figure legends (panel-title removal step) |

## Data

`data/LRG_geneset.csv`, `data/signature_collection.rda`, and `data/mcp_genes.tsv` ship with the repository. Everything else is downloaded from GEO and placed at:

| Path | GEO source |
|---|---|
| `data/GEO/<GSE>_series_matrix.txt.gz` | fetched automatically by step 1 (GSE104948 has two per-platform files) |
| `data/GEO/GPL571_family.soft.gz`, `GPL22945_family.soft.gz`, `GPL24120_family.soft.gz` | SOFT family files of the platform records |
| `data/GEO/GSE96804_family.soft.gz` | SOFT family file of the GSE96804 series record |
| `data/GEO/GSE142025_raw/` | extract `GSE142025_RAW.tar` here |
| `data/GSE273763/GSE273763_DKD_GRCH38_forGEO_July2026_v2.txt.gz` | GSE273763 supplementary file: the bulk matrix M is a raw integer-count matrix; the pipeline scores it as log2(CPM+1) with within-cohort z (primary caliber), with a DESeq2 median-of-ratios normalization of the same matrix as sensitivity (step 9); the separately deposited `GSE273763_countsmatrix_controlandDKDkidney.txt.gz` quantification matrix C (kept for reference only, locally as the renamed copy `GSE273763_countsmatrix.txt.gz`) is deprecated and not read |
| `data/GSE294519/GSE294519_Normalization_data_allsamples.txt.gz` | GSE294519 supplementary file |
| `data/scrna/GSM3823939–GSM3823944_*.dgecounts.rds.gz` | GSE131882 supplementary files |

## Key outputs

- `frozen/` — shipped archive of the frozen model objects (final_model_coefficients.csv, verify_report.txt, selection curves, sessionInfo.txt); regenerated at `results/frozen/` by step 8
- `results/frozen/final_model_coefficients.csv` — frozen model (intercept, PDK2, PDK4)
- `results/frozen/verify_report.txt` — AUC / sensitivity / specificity reproduction summary
- `results/hub_genes.txt` — 2 hub genes (PDK2, PDK4)
- `results/supplement/` — named supplementary-table copies: `TableS5_training_cutoff_transfer.csv` (Table S5), `TableS16_gse273763_calibration_dual.csv` (Table S16), and the full proteome tables `TableS22_FFPE_proteome_full.csv` / `TableS24_glomerular_proteome_full.csv` (produced in code_repo_B/B1, not by this pipeline; Tables S22 / S24 carry the panel rows; these supplementary-table copies are in the GitHub mirror under pipeline/results/supplement/, not in this zip)
- `figures/*.tif` — 9 publication-ready figure canvases (in-panel titles erased by the step-15 panel-title removal step)

Exploratory sensitivity analyses (S9, S10, S15a/b, S17, S28, S31, DeLong comparisons, bootstrap AUC confidence intervals, head-to-head paired bootstrap) ship with their frozen outputs in `additional_analyses/` (see its README); they are not part of the one-command pipeline.

# DKD-lactylation-signature

Analysis code for the PDK2/PDK4 lactate–lactylation-axis signature study in diabetic kidney disease (validation across six kidney-tissue datasets from five donor series, with orthogonal protein, DNA-methylation, and perturbation layers).

## Repository layout

| Directory | Contents |
|---|---|
| [pipeline/](pipeline/) | End-to-end analysis pipeline (R scripts 00–13, `master.R`, Python figure assembly). Reproduces all main-text figures and tables and the pipeline-generated supplementary tables (S5, S6, S12–S16, S18–S21; S2–S4, S7–S9 are direct copies of primary outputs) from public GEO data. |
| [additional_analyses/](additional_analyses/) | Standalone sensitivity and extension analyses (Tables S9, S10, S15a/b, S17, S27, S28, S31; DeLong comparisons; bootstrap AUC confidence intervals; head-to-head paired bootstrap; NNLS reference-rebuild sensitivity), shipped with their scripts and frozen outputs. |
| [results/](results/) | Workspace-relative reference inputs for the `additional_analyses/` scripts, mirrored from `pipeline/`: `hub_genes.txt`, `frozen/` (the frozen model archive, including `youden_within_cohort.csv`). A full pipeline run regenerates these under `pipeline/results/`. |
| [orthogonal_layers/](orthogonal_layers/) | Orthogonal protein (two public DKD kidney proteomes), DNA-methylation (proximal-tubule methylome, primary plus replication), and perturbation-layer (iLINCS/L1000) analyses (Sections 2.8 and 3.6; Tables S22–S26), shipped with scripts and frozen outputs; `orthogonal_layers/assemble_esm_tables.py` rebuilds those tables (ESM_30 and ESM_32–ESM_34 byte-identical to the shipped frozen copies; ESM_29 and ESM_31 as panel editions of the full module rollups). |

## Quick start

See **[pipeline/README.md](pipeline/README.md)** for the five-step guide:
install packages → download GEO inputs → run `master.R` → run `assemble_figures.py`
→ run `14_standardize_letters.py` (panel lettering).
All results derive from public GEO datasets under a fixed seed (42); the frozen model
coefficients reproduce all reported statistics exactly.
The `additional_analyses/` scripts run from a workspace root — `pipeline/`
after a full pipeline run, or the repository root with GEO inputs placed
under `data/` (the root `results/` folder mirrors the shipped reference
inputs at the script-relative paths).

## License

MIT — see [LICENSE](LICENSE) (also [pipeline/LICENSE](pipeline/LICENSE)).

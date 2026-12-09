# Multi-omics integration of the gut–bone–kidney axis during the transition to lay

Analysis code accompanying the manuscript **“Multi-omics integration reveals distinct strain-associated and developmental signatures of the gut–bone–kidney axis during the transition to lay in chickens”** (Iqbal et al.; manuscript in preparation for submission).

## Study overview

The study integrates six molecular and physiological views from 140 Lohmann Brown-Classic (LB) and Lohmann Selected Leghorn-Classic (LSL) hens. Animals were sampled in a 2 × 7 cross-sectional design at 16, 17, 18, 20, 21, 22 and 23 weeks of age (10 hens per strain–age combination). The analysis uses MOFA2 to identify strain-associated and developmental molecular variation, characterize factor–phenotype associations, and construct cross-omics correlation networks.

## 1. Scope and input data

This workflow **starts with the preprocessed, feature-wise standardized molecular matrices used for MOFA training**, not raw RNA-seq reads, ASV counts or Ct values. Missing observations are retained. The source script does not contain upstream preprocessing code. Do not apply a second transformation or standardization to these input matrices.

See [data/README.md](data/README.md) for the complete file schema and the preprocessing reported in the manuscript. The actual study datasets, trained models and final assembled publication figures are not included in this code package. Add the approved data files or their repository accession before public release.

## 2. Software environment

Use a clean R session with a compatible installation of MOFA2 and its basilisk-managed Python backend. The manuscript reports MOFA2 v1.10.0 and R v4.2.2 for model training, and stats v4.3.0 for statistical analysis. Confirm the original environments from the actual session records; a single exact dependency lockfile cannot be reconstructed from the supplied source code alone.

Required R packages:

- Bioconductor: `MOFA2` (including its basilisk dependencies).
- CRAN: `ggplot2`, `dplyr`, `tidyr`, `ggrepel`, `patchwork`, `stringr`, `lpSolve`, `broom`, `pheatmap`, `openxlsx`, `ggtext`, `tidyverse`, `scales`, `tibble`.
- R base/recommended packages: `stats`, `utils`, `tools`, `grid`, `grDevices`.

A Cairo-capable R graphics build is required for the PDF figures. Install package versions matching the original analysis where possible; the following is an illustrative installation procedure for a compatible R/Bioconductor environment, not a version lock:

```r
install.packages(c("BiocManager", "ggplot2", "dplyr", "tidyr", "ggrepel",
                   "patchwork", "stringr", "lpSolve", "broom", "pheatmap",
                   "openxlsx", "ggtext", "tidyverse", "scales", "tibble"))
BiocManager::install("MOFA2")
```

The workflow captures package versions at the start and end of execution. Initial basilisk setup may require installation of its managed Python environment. Model fitting and exhaustive pairwise network testing can require substantial CPU time, memory and disk space.

## 3. Run the workflow

1. Extract the repository, place the eight required CSV files in `data/`, and open a terminal at the repository root.
2. Install compatible dependencies as described above.
3. Run:

```sh
Rscript run_analysis.R
```

In RStudio, open the repository directory, restart R, and run `source("run_analysis.R", encoding = "UTF-8")`.

Optional configuration in R before sourcing:

```r
Sys.setenv(MOFA_INPUT_DIR = "/path/to/approved/input")
Sys.setenv(MOFA_OUTPUT_DIR = "/path/to/new/output_directory")
source("run_analysis.R", encoding = "UTF-8")
```

The default input and output directories are `data/` and `results/`. The output directory must not already exist. Modules share a single R environment and should be executed in the order specified by `run_analysis.R`; they are not independent stand-alone scripts.

Optional environment variables:

| Variable | Purpose |
|---|---|
| `MOFA_F1_ANNOTATIONS` | Optional CSV with `View`, `Feature`, `Function`, `Annotation_source`. Default: `annotations/Figure3_annotations.csv`. Annotations are descriptive and do not determine selection. |
| `MOFA_FULL_FEMUR_FILE` | Optional independently preprocessed full-femur matrix for a one-seed sensitivity model. Set to its absolute path. Omit to skip this sensitivity analysis. |

## 4. Manuscript-to-code mapping

| Analysis / manuscript output | Script |
|---|---|
| Configuration and input files | `00_setup.R`, `01_input_data.R` |
| MOFA2 training, reference-model selection, Hungarian matching | `02_mofa_training.R`, `03_factor_stability.R` |
| Factor and feature statistical models | `04_statistical_associations.R` |
| MOFA feature weights | `05_mofa_weights.R` |
| Figure 1d–f; supplementary convergence diagnostic | `06_figure1_model_diagnostics.R` |
| Figure 2; variance explained and factor associations | `07_figure2_factor_associations.R` |
| Figure 3; F1 signatures and Table S2 | `08_figure3_strain_signatures.R` |
| Figure 4; F3/F4/F6 signatures and Table S3 | `09_figure4_developmental_signatures.R` |
| Figure 5; pooled correlations and within-strain quartile means | `10_figure5_phenotype_correlations.R` |
| Figure 6; pooled F3/F6 associations and adjusted regressions | `11_figure6_adjusted_phenotypes.R` |
| Figure 7; cross-omics networks and representative molecular pairs | `12_figure7_cross_omics_networks.R` |
| Exploratory sensitivity analyses and detailed audits | `13_supplementary_analyses.R` |
| Tables S1, S5 and S6; full statistical outputs | `14_export_manuscript_tables.R` |
| Comparison with manuscript-reported values | `15_reproduction_checks.R` |

Scripts are located in `scripts/`. Figure 1a–c are schematic panels assembled separately. The source code's computational panel layouts are retained; final graphical assembly and panel lettering may differ from the manuscript (especially Figure 6, whose four body-weight plots form one grouped panel in the manuscript).

## 5. Main analytical settings

| Component | Settings |
|---|---|
| MOFA2 | Seeds 1–5; 10 initial factors; medium convergence; maximum 1,000 iterations; factor-dropping threshold 0.01; view/group scaling disabled. |
| Reference-model selection | Most common retained factor count; relative variance of finite ELBO values in the final window below 10⁻⁴; highest final ELBO among converged candidates, with the original fallback. |
| Factor robustness | One-to-one Hungarian matching using absolute Pearson correlations. |
| Factor and feature associations | Continuous centered age and categorical slaughter week; strain-adjusted and week-adjusted F-tests; separate BH correction by effect. Continuous age × strain interactions are unadjusted. |
| Figure 3 | Up to 15 highest-absolute-weight significant F1 features per view; week-adjusted strain FDR < 0.05. |
| Figure 4 | Up to 30 highest-absolute-weight features per factor and view; weighted observed Z-score summaries; at least half the features and at least two observed values. |
| Figures 5–6 | Pooled Spearman correlations: 56 tests (8 factors × 7 phenotypes). Adjusted standardized regression: 14 tests (F3 and F6 × 7 phenotypes). |
| Figure 7 | Significant adjusted strain or categorical-week effect, finite factor weight, cross-view pairs, ≥30 pairwise complete hens, ≥3 distinct values per feature, jointly BH-adjusted P-values; displayed edges have absolute Spearman rho ≥0.75 and FDR <0.05. |

The networks are correlation networks, not experimentally validated regulatory networks. A finite MOFA weight includes zero; there is no minimum weight-magnitude cutoff in Figure 7. Manual functional annotations are not enrichment analyses. Residual-based network correlations and the F3-versus-F6 joint Wald contrast are exploratory supporting analyses, not primary manuscript results.

**Important:** Figure 6 pooled-correlation annotations have been reconciled with the 56-test family stated in the manuscript and used by Table S5. The previous 14-test pooled FDR is retained for audit. The 14-test adjusted-regression family is unchanged. See [REPRODUCIBILITY_NOTES.md](REPRODUCIBILITY_NOTES.md).

## 6. Output structure

```text
results/
├── 01_Main_Figures/          # Figure 1d–f computational panels; Figures 2–7
├── 04_Supplementary_Tables/  # Exactly six numbered XLSX workbooks
├── 05_Main_Model/           # Trained models and selected-model copy
└── 06_Analysis_Audit/       # All other tables, plots, diagnostics and session records
```

| Table | Contents |
|---|---|
| S1 | Factor associations |
| S2 | Strain-associated molecular features |
| S3 | Developmental molecular features |
| S4 | Developmental signature associations: 18 factor-by-view tests (Figure 4a–c) |
| S5 | 56 pooled Spearman associations and 14 adjusted standardized regressions |
| S6 | Union of displayed cross-omics edges |

S4 exports existing developmental signature statistics from Figure 4a–c; the reviewed draft did not explicitly identify S4, so add a citation to Table S4 in that Results subsection. No external assay workbook is required. All additional tables and exploratory figures are retained only in the audit directory, not as numbered manuscript supplements. Complete tested-pair statistics are under `06_Analysis_Audit/Supporting_Tables/Complete_Cross_Omics_Tests.csv`.

## 7. Reproduction checks and deposition

At the end, consult `results/06_Analysis_Audit/Statistics/Manuscript_Reproduction_Checks.csv` and `SessionInfo.txt`. The checks compare key calculated values with the draft manuscript's rounded results; they do not modify any analytical result. Verify the final figures, tables, original environment and input checksums before deposition. These scripts were reorganized by static inspection; an end-to-end rerun with the original matrices has not yet been performed.

Before releasing publicly, agree on a code license with the authors/institution, supply the data accession and approved transformed matrices, preserve the original environment records, and add upstream preprocessing scripts if available. Update the citation and repository metadata when publication details are assigned. No license, DOI, accession or data-access permission has been inferred.

## Citation

Please cite the associated manuscript when using this workflow. See [CITATION.md](CITATION.md). For method attribution, see the manuscript's references to Argelaguet et al. (2018, 2020) for MOFA/MOFA+, Benjamini–Hochberg correction and the Hungarian assignment algorithm.

# Run from the repository root: Rscript run_analysis.R
# The modules share a single analysis environment and must be run in order.
# Use a clean R session so no objects from previous analyses are inherited.
options(warn = 1)
repo_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
modules <- c(
  "00_setup.R",
  "01_input_data.R",
  "02_mofa_training.R",
  "03_factor_stability.R",
  "04_statistical_associations.R",
  "05_mofa_weights.R",
  "06_figure1_model_diagnostics.R",
  "07_figure2_factor_associations.R",
  "08_figure3_strain_signatures.R",
  "09_figure4_developmental_signatures.R",
  "10_figure5_phenotype_correlations.R",
  "11_figure6_adjusted_phenotypes.R",
  "12_figure7_cross_omics_networks.R",
  "13_supplementary_analyses.R",
  "14_export_manuscript_tables.R",
  "15_reproduction_checks.R"
)
analysis_env <- new.env(parent = globalenv())
for (script in modules) {
  path <- file.path(repo_root, "scripts", script)
  if (!file.exists(path)) stop("Run from the repository root; missing module: ", path)
  message("\n=== ", script, " ===")
  source(path, local = analysis_env, encoding = "UTF-8", chdir = FALSE)
}

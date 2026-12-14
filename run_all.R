steps <- c(
  "main_analysis/01_prepare_cohorts.R",
  "main_analysis/02_correlations.R",
  "main_analysis/03_patterns.R",
  "main_analysis/04_overlap.R",
  "main_analysis/05_apoe_network.R",
  "main_analysis/06_enrichment.R",
  "main_analysis/06b_enrichment_figures.R",
  "main_analysis/07_lncrna.R",
  "main_analysis/09_gene_index.R",
  "main_analysis/12_fisher_test.R",
  "main_analysis/16_gene_counts.R",
  "main_analysis/18_table1_msbb.R",
  "controls/10_direction_test.R",
  "controls/11_label_permutation.R",
  "controls/11b_label_permutation_summary.R",
  "controls/14_downsample.R",
  "controls/14b_downsample_summary.R",
  "controls/15_spearman_check.R"
)
for (step in steps) {
  message("==== ", step)
  source(step, local = new.env())
}

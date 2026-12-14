source("load_modules.R")

args <- commandArgs(trailingOnly = TRUE)
cohort_names <- if (length(args) > 0) args else names(cohort_files)

expected <- list(
  rosmap = list(n = c(11, 93, 70), genes = 25874),
  msbb = msbb_expected
)
override_n <- Sys.getenv("APOE_MSBB_EXPECTED_N", unset = "")
if (nzchar(override_n)) {
  expected$msbb$n <- as.numeric(strsplit(override_n, ",")[[1]])
  expected$msbb$genes <- as.integer(Sys.getenv("APOE_MSBB_EXPECTED_GENES"))
}

biotype_lists <- load_biotype_lists(
  file.path(reference_dir, "gene_with_protein_product.txt"),
  file.path(reference_dir, "RNA_long_non-coding.txt")
)

for (cohort_name in cohort_names) {
  message("Preparing ", cohort_name)
  cohort <- load_cohort(cohort_files[[cohort_name]], cohort_name)
  check_cohort(cohort, expected[[cohort_name]]$n, expected[[cohort_name]]$genes)
  expr <- vst_expression(cohort$counts, cohort$meta)
  saveRDS(list(expr = expr, meta = cohort$meta), file.path(output_dir, paste0(cohort_name, "_vst.rds")))

  fwrite(genotype_table(cohort$meta), file.path(output_dir, paste0(cohort_name, "_genotype_counts.csv")))
  biotypes <- biotype_counts(colnames(expr), biotype_lists)
  fwrite(biotypes, file.path(output_dir, paste0(cohort_name, "_biotype_counts.csv")))

  title <- toupper(cohort_name)
  save_plot(plot_genotype_counts(cohort$meta, title), paste0(cohort_name, "_genotype_counts"), 4, 4)
  save_plot(plot_biotype_bar(biotypes, title), paste0(cohort_name, "_biotype_counts"), 5, 4)

  components <- stats::prcomp(expr, center = TRUE, scale. = FALSE)
  scores <- data.frame(
    PC1 = components$x[, 1],
    PC2 = components$x[, 2],
    genotype = cohort$meta$apoe_genotype
  )
  variance <- round(100 * components$sdev^2 / sum(components$sdev^2), 1)
  pca_plot <- ggplot2::ggplot(scores, ggplot2::aes(PC1, PC2, colour = genotype)) +
    ggplot2::geom_point(size = 2, alpha = 0.8) +
    ggplot2::scale_colour_manual(values = genotype_colors) +
    ggplot2::labs(x = paste0("PC1 (", variance[1], "%)"), y = paste0("PC2 (", variance[2], "%)"), title = title) +
    ggplot2::theme_bw()
  save_plot(pca_plot, paste0(cohort_name, "_pca"), 5, 4)
}

source("load_modules.R")

read_pairs <- function(cohort_name, set_name, direction) {
  read_gz_table(file.path(output_dir, paste0("pairs_", cohort_name, "_", set_name, "_", direction, ".csv.gz")))
}

measured_genes <- function(cohort_name) {
  colnames(readRDS(file.path(output_dir, paste0(cohort_name, "_vst.rds")))$expr)
}

background <- intersect(measured_genes("rosmap"), measured_genes("msbb"))
message("Shared measured genes: ", length(background))

selected_rows <- list()
for (set_name in c("main", "supplement")) {
  for (direction in set_directions("msbb", set_name)) {
    rosmap_pairs <- read_pairs("rosmap", "main", direction)
    msbb_pairs <- read_pairs("msbb", set_name, direction)
    gene_result <- gene_overlap(merged_genes(rosmap_pairs), merged_genes(msbb_pairs), background)
    pair_result <- pair_overlap(rosmap_pairs, msbb_pairs, background)
    label <- paste(set_name, direction, sep = "_")
    selected_rows[[label]] <- cbind(data.frame(msbb_set = set_name, direction = direction), gene_result, pair_result[, c("shared_pairs", "expected_shared_pairs")])
    shared <- shared_genes(merged_genes(rosmap_pairs), merged_genes(msbb_pairs), background)
    fwrite(data.table(ensembl = shared), file.path(output_dir, paste0("shared_genes_", label, ".csv")))
    fwrite(data.table(ensembl = merged_genes(msbb_pairs)), file.path(output_dir, paste0("merged_genes_msbb_", label, ".csv")))
  }
}
fwrite(do.call(rbind, selected_rows), file.path(output_dir, "overlap_selected.csv"))
for (direction in c("decreasing", "increasing")) {
  fwrite(data.table(ensembl = merged_genes(read_pairs("rosmap", "main", direction))), file.path(output_dir, paste0("merged_genes_rosmap_", direction, ".csv")))
}

corr_values <- list(decreasing = c(0.95, 0.90, 0.85, 0.80, 0.70), increasing = c(0.80, 0.75, 0.70))
step_values <- c(0.25, 0.20, 0.15, 0.10)

for (direction in c("decreasing", "increasing")) {
  rosmap_pairs <- read_pairs("rosmap", "main", direction)
  rosmap_genes <- merged_genes(rosmap_pairs)
  candidates <- read_gz_table(file.path(output_dir, paste0("msbb_candidates_", direction, ".csv.gz")))
  measured_msbb <- measured_genes("msbb")
  rows <- list()
  for (corr in corr_values[[direction]]) {
    for (step in step_values) {
      kept <- apply_thresholds(candidates, corr, step)
      gene_result <- gene_overlap(rosmap_genes, merged_genes(kept), background)
      pair_result <- pair_overlap(rosmap_pairs, kept, background)
      summary <- summarize_pairs(kept)
      coverage <- 100 * length(intersect(merged_genes(kept), measured_msbb)) / length(measured_msbb)
      rows[[length(rows) + 1]] <- cbind(
        data.frame(corr = corr, step = step),
        summary,
        data.frame(percent_of_measured = round(coverage, 1)),
        gene_result[, c("shared", "expected", "ratio", "odds_ratio", "fisher_p", "hypergeometric_p")],
        pair_result[, c("shared_pairs", "expected_shared_pairs")]
      )
    }
  }
  grid <- do.call(rbind, rows)
  fwrite(grid, file.path(output_dir, paste0("overlap_grid_", direction, ".csv")))
  print(grid[, c("corr", "step", "pairs", "merged_genes", "percent_of_measured", "shared", "expected", "ratio", "shared_pairs")])
}

apoe_pairs <- list()
for (set_name in c("main", "supplement")) {
  pairs <- read_pairs("msbb", set_name, "decreasing")
  involved <- pairs[gene1 == apoe_id | gene2 == apoe_id]
  involved[, msbb_set := rep(set_name, .N)]
  apoe_pairs[[set_name]] <- involved
}
fwrite(rbindlist(apoe_pairs, fill = TRUE), file.path(output_dir, "msbb_apoe_pairs_decreasing.csv"))

venn_labels <- c("ROSMAP decreasing", "MSBB decreasing")
for (set_name in c("main", "supplement")) {
  rosmap_genes <- intersect(merged_genes(read_pairs("rosmap", "main", "decreasing")), background)
  msbb_genes <- intersect(merged_genes(read_pairs("msbb", set_name, "decreasing")), background)
  venn_plot <- plot_venn_two(rosmap_genes, msbb_genes, venn_labels)
  save_plot(venn_plot, paste0("venn_decreasing_", set_name), 6, 5)
}

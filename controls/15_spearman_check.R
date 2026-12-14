source("load_modules.R")

prepared <- readRDS(file.path(output_dir, "rosmap_vst.rds"))
expr <- prepared$expr
genotype <- as.character(prepared$meta$apoe_genotype)

summary_rows <- list()
change_rows <- list()
for (direction in c("decreasing", "increasing")) {
  pairs <- read_gz_table(file.path(output_dir, paste0("pairs_rosmap_main_", direction, ".csv.gz")))
  used_genes <- unique(c(pairs$gene1, pairs$gene2))
  small <- expr[, used_genes, drop = FALSE]
  index1 <- match(pairs$gene1, used_genes)
  index2 <- match(pairs$gene2, used_genes)
  sign_value <- ifelse(pairs$sign == "positive", 1, -1)
  pearson <- as.matrix(pairs[, .(E2E3 = r_E2E3, E3E3 = r_E3E3, E3E4 = r_E3E4)]) * sign_value
  spearman <- pair_r_by_genotype(small, genotype, index1, index2, method = "spearman") * sign_value
  for (method in c("pearson", "spearman")) {
    aligned <- if (method == "pearson") pearson else spearman
    reference <- if (direction == "decreasing") "E2E3" else "E3E4"
    target <- if (direction == "decreasing") "E3E4" else "E2E3"
    step_1 <- aligned[, reference] - aligned[, "E3E3"]
    step_2 <- aligned[, "E3E3"] - aligned[, target]
    summary_rows[[paste(direction, method)]] <- data.frame(
      direction = direction,
      method = method,
      pairs = nrow(aligned),
      same_sign_in_all_groups = mean(aligned[, 1] > 0 & aligned[, 2] > 0 & aligned[, 3] > 0),
      ordered_decline = mean(step_1 > 0 & step_2 > 0),
      both_steps_at_least_0.25 = mean(step_1 >= 0.25 & step_2 >= 0.25),
      median_anchor_r = stats::median(aligned[, reference]),
      median_total_change = stats::median(aligned[, reference] - aligned[, target])
    )
    change_rows[[paste(direction, method)]] <- data.frame(
      direction = direction,
      method = method,
      change = aligned[, reference] - aligned[, target]
    )
  }
}
spearman_summary <- do.call(rbind, summary_rows)
fwrite(spearman_summary, file.path(output_dir, "spearman_check_summary.csv"))
print(spearman_summary, row.names = FALSE)
save_plot(plot_spearman_change(do.call(rbind, change_rows)), "spearman_check", 8, 4)

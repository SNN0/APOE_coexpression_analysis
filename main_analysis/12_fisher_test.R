source("load_modules.R")

group_sizes_of <- function(cohort_name) {
  prepared <- readRDS(file.path(output_dir, paste0(cohort_name, "_vst.rds")))
  sizes <- table(as.character(prepared$meta$apoe_genotype))
  as.list(sizes[genotypes])
}

network_edges <- fread(file.path(output_dir, "apoe_network_edges.csv"))
network_keys <- pair_key(network_edges$gene1, network_edges$gene2)

threshold_sets <- list(
  rosmap = c("main"),
  msbb = c("main", "supplement")
)

summary_rows <- list()
for (cohort_name in names(threshold_sets)) {
  group_sizes <- group_sizes_of(cohort_name)
  message(cohort_name, " group sizes: ", paste(names(group_sizes), unlist(group_sizes), collapse = ", "))
  for (set_name in threshold_sets[[cohort_name]]) {
    for (direction in set_directions(cohort_name, set_name)) {
      label <- paste(cohort_name, set_name, direction, sep = "_")
      pairs <- read_gz_table(file.path(output_dir, paste0("pairs_", label, ".csv.gz")))
      tested <- test_pair_differences(pairs, direction, group_sizes)
      fwrite(tested, file.path(output_dir, paste0("fisher_test_", label, ".csv.gz")))
      subsets <- list(all = rep(TRUE, nrow(tested)))
      if (cohort_name == "rosmap" && direction == "decreasing") {
        subsets$apoe_network <- pair_key(tested$gene1, tested$gene2) %in% network_keys
        subsets$apoe_direct <- tested$gene1 == apoe_id | tested$gene2 == apoe_id
      }
      for (subset_name in names(subsets)) {
        selected <- tested[subsets[[subset_name]], ]
        summary_rows[[paste(label, subset_name)]] <- cbind(
          data.frame(cohort = cohort_name, set = set_name, direction = direction, subset = subset_name),
          summarize_differences(selected)
        )
        message(label, " / ", subset_name, ": ", nrow(selected), " pairs")
      }
    }
  }
}
fisher_summary <- do.call(rbind, summary_rows)
fwrite(fisher_summary, file.path(output_dir, "fisher_test_summary.csv"))
print(fisher_summary)

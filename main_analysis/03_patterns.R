source("load_modules.R")

read_candidates <- function(cohort_name, direction) {
  read_gz_table(file.path(output_dir, paste0(cohort_name, "_candidates_", direction, ".csv.gz")))
}

threshold_sets <- list(
  rosmap = list(main = pattern_thresholds$rosmap_main),
  msbb = list(main = pattern_thresholds$msbb_main, supplement = pattern_thresholds$msbb_supplement)
)

summary_rows <- list()
pair_store <- list()
for (cohort_name in names(threshold_sets)) {
  for (set_name in names(threshold_sets[[cohort_name]])) {
    for (direction in names(threshold_sets[[cohort_name]][[set_name]])) {
      limits <- threshold_sets[[cohort_name]][[set_name]][[direction]]
      candidates <- read_candidates(cohort_name, direction)
      pairs <- apply_thresholds(candidates, limits[["corr"]], limits[["step"]])
      label <- paste(cohort_name, set_name, direction, sep = "_")
      pair_store[[label]] <- pairs
      fwrite(pairs, file.path(output_dir, paste0("pairs_", label, ".csv.gz")))
      row <- cbind(
        data.frame(cohort = cohort_name, set = set_name, direction = direction, corr = limits[["corr"]], step = limits[["step"]]),
        summarize_pairs(pairs)
      )
      summary_rows[[label]] <- row
      message(label, ": ", nrow(pairs), " pairs, ", row$merged_genes, " genes")
    }
  }
}
pattern_summary <- do.call(rbind, summary_rows)
fwrite(pattern_summary, file.path(output_dir, "pattern_summary.csv"))

table_rows <- list()
for (label in names(pair_store)) {
  parts <- strsplit(label, "_")[[1]]
  pairs <- pair_store[[label]]
  merged_total <- length(merged_genes(pairs))
  for (sign_name in c("positive", "negative")) {
    selected <- pairs[pairs$sign == sign_name, ]
    table_rows[[paste(label, sign_name)]] <- data.frame(
      cohort = parts[1],
      set = parts[2],
      pattern = paste(tools::toTitleCase(sign_name), tools::toTitleCase(parts[3])),
      gene_pairs = nrow(selected),
      total_genes = length(merged_genes(selected)),
      merged_genes = merged_total
    )
  }
}
fwrite(do.call(rbind, table_rows), file.path(output_dir, "pattern_table.csv"))

old_checks <- list()
old_files <- list(
  decreasing = file.path(reference_dir, "Rosmap_0.95cor_decreasing.rds"),
  increasing = file.path(reference_dir, "Rosmap_0.80cor_increasing.rds")
)
for (direction in names(old_files)) {
  new_pairs <- read_gz_table(file.path(output_dir, paste0("pairs_rosmap_main_", direction, ".csv.gz")))
  old_pairs <- old_pattern_pairs(old_files[[direction]], direction)
  old_checks[[direction]] <- compare_pair_sets(new_pairs, old_pairs, paste("ROSMAP", direction, "vs saved pattern file"))
}

expected_msbb <- data.frame(
  direction = c("decreasing", "increasing"),
  expected_pairs = c(2489, 2193),
  expected_positive = c(1791, 1609)
)
for (i in seq_len(nrow(expected_msbb))) {
  direction <- expected_msbb$direction[i]
  pairs <- read_gz_table(file.path(output_dir, paste0("pairs_msbb_main_", direction, ".csv.gz")))
  old_checks[[paste0("msbb_", direction)]] <- data.frame(
    comparison = paste("MSBB Braak>=4 and CERAD>=2", direction, "vs the first run of this set"),
    new_pairs = nrow(pairs),
    old_pairs = expected_msbb$expected_pairs[i],
    in_both = NA,
    only_new = NA,
    only_old = NA,
    identical_sets = nrow(pairs) == expected_msbb$expected_pairs[i],
    new_positive = sum(pairs$sign == "positive"),
    old_positive = expected_msbb$expected_positive[i],
    new_genes = length(merged_genes(pairs)),
    old_genes = NA
  )
}
validation <- do.call(rbind, old_checks)
fwrite(validation, file.path(output_dir, "comparison_with_first_submission.csv"))
print(validation)

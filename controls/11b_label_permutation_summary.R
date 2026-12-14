source("load_modules.R")

count_files <- list.files(output_dir, pattern = "^label_permutation_counts.*[.]csv$", full.names = TRUE)
message("Count files: ", paste(basename(count_files), collapse = ", "))
all_counts <- data.table::rbindlist(lapply(count_files, fread), fill = TRUE)
with_apoe <- all_counts[!is.na(apoe_pairs)]
counts <- all_counts[!duplicated(all_counts[, .(run, direction, corr, step)])]
observed <- counts[run == 0]
null <- counts[run > 0]
message("Permutations available: ", length(unique(null$run)))

keys <- unique(observed[, .(direction, corr, step)])
rows <- list()
for (i in seq_len(nrow(keys))) {
  key <- keys[i]
  real <- observed[direction == key$direction & corr == key$corr & step == key$step]
  shuffled <- null[direction == key$direction & corr == key$corr & step == key$step]
  rows[[i]] <- data.frame(
    direction = key$direction,
    corr = key$corr,
    step = key$step,
    observed_pairs = real$pairs,
    permutations = nrow(shuffled),
    null_mean = mean(shuffled$pairs),
    null_median = stats::median(shuffled$pairs),
    null_max = max(shuffled$pairs),
    null_low = unname(stats::quantile(shuffled$pairs, 0.025)),
    null_high = unname(stats::quantile(shuffled$pairs, 0.975)),
    ratio_observed_to_null_mean = real$pairs / mean(shuffled$pairs),
    p_value = (1 + sum(shuffled$pairs >= real$pairs)) / (nrow(shuffled) + 1)
  )
}
summary_table <- do.call(rbind, rows)
fwrite(summary_table, file.path(output_dir, "label_permutation_summary.csv"))
print(summary_table, row.names = FALSE)

main_rows <- null[(direction == "decreasing" & corr == 0.95 & step == 0.25) | (direction == "increasing" & corr == 0.80 & step == 0.25)]
main_observed <- observed[(direction == "decreasing" & corr == 0.95 & step == 0.25) | (direction == "increasing" & corr == 0.80 & step == 0.25)]
save_plot(plot_permutation_counts(main_rows, main_observed), "label_permutation_main", 7, 3.5)

apoe_rows <- list()
apoe_real <- with_apoe[run == 0]
apoe_null <- with_apoe[run > 0]
apoe_keys <- unique(apoe_real[, .(direction, corr, step)])
for (i in seq_len(nrow(apoe_keys))) {
  key <- apoe_keys[i]
  real <- apoe_real[direction == key$direction & corr == key$corr & step == key$step]
  shuffled <- apoe_null[direction == key$direction & corr == key$corr & step == key$step]
  apoe_rows[[i]] <- data.frame(
    direction = key$direction,
    corr = key$corr,
    step = key$step,
    permutations = nrow(shuffled),
    observed_apoe_pairs = real$apoe_pairs,
    null_apoe_mean = mean(shuffled$apoe_pairs),
    null_apoe_max = max(shuffled$apoe_pairs),
    p_apoe_pairs = (1 + sum(shuffled$apoe_pairs >= real$apoe_pairs)) / (nrow(shuffled) + 1),
    observed_max_degree = real$max_degree,
    null_max_degree_median = stats::median(shuffled$max_degree),
    null_max_degree_max = max(shuffled$max_degree)
  )
}
if (length(apoe_rows) > 0) {
  apoe_table <- do.call(rbind, apoe_rows)
  fwrite(apoe_table, file.path(output_dir, "label_permutation_apoe.csv"))
  print(apoe_table, row.names = FALSE)
}

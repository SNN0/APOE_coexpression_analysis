source("load_modules.R")

count_files <- list.files(output_dir, pattern = "^downsample_counts.*[.]csv$", full.names = TRUE)
message("Count files: ", paste(basename(count_files), collapse = ", "))
counts <- data.table::rbindlist(lapply(count_files, fread), fill = TRUE)
real <- counts[run == 0]
draws <- counts[run > 0]
message("Draws: ", length(unique(draws$run)))

wide <- data.table::dcast(draws, run + corr + step ~ direction, value.var = "pairs")
rows <- list()
for (corr_value in sort(unique(wide$corr), decreasing = TRUE)) {
  for (step_value in sort(unique(wide$step), decreasing = TRUE)) {
    one <- wide[corr == corr_value & step == step_value]
    full <- real[corr == corr_value & step == step_value]
    ratio <- one$decreasing / one$increasing
    rows[[length(rows) + 1]] <- data.frame(
      corr = corr_value,
      step = step_value,
      draws = nrow(one),
      decreasing_median = stats::median(one$decreasing),
      decreasing_low = unname(stats::quantile(one$decreasing, 0.025)),
      decreasing_high = unname(stats::quantile(one$decreasing, 0.975)),
      increasing_median = stats::median(one$increasing),
      increasing_low = unname(stats::quantile(one$increasing, 0.025)),
      increasing_high = unname(stats::quantile(one$increasing, 0.975)),
      draws_decreasing_above_increasing = sum(one$decreasing > one$increasing),
      draws_equal = sum(one$decreasing == one$increasing),
      median_ratio = stats::median(ratio[is.finite(ratio)]),
      full_data_decreasing = full$pairs[full$direction == "decreasing"],
      full_data_increasing = full$pairs[full$direction == "increasing"]
    )
  }
}
summary_table <- do.call(rbind, rows)
fwrite(summary_table, file.path(output_dir, "downsample_summary.csv"))
print(summary_table, row.names = FALSE)

plot_rows <- draws[corr %in% c(0.95, 0.90) & step == 0.25]
plot_rows$threshold <- paste0("|r| ", plot_rows$corr, ", step ", plot_rows$step)
save_plot(plot_downsample_counts(plot_rows), "downsample_main", 8, 4)

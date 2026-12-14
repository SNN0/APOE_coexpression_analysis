source("load_modules.R")

args <- commandArgs(trailingOnly = TRUE)
cohort_names <- if (length(args) > 0) args else names(cohort_files)
save_full <- tolower(Sys.getenv("APOE_SAVE_CORRELATIONS", unset = "true")) == "true"

for (cohort_name in cohort_names) {
  message("Correlations for ", cohort_name)
  prepared <- readRDS(file.path(output_dir, paste0(cohort_name, "_vst.rds")))
  started <- Sys.time()
  cors <- compute_correlations(prepared$expr, prepared$meta)
  message("Correlation and BH done in ", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1), " minutes")

  if (save_full) {
    saveRDS(cors, file.path(output_dir, paste0(cohort_name, "_correlations.rds")), compress = FALSE)
  }

  for (direction in c("decreasing", "increasing")) {
    candidates <- find_candidates(cors, direction, candidate_floor[["corr"]], candidate_floor[["step"]])
    message(direction, " candidates: ", nrow(candidates))
    fwrite(candidates, file.path(output_dir, paste0(cohort_name, "_candidates_", direction, ".csv.gz")))
  }

  apoe <- gene_row(cors, apoe_id)
  fwrite(apoe, file.path(output_dir, paste0(cohort_name, "_apoe_correlations.csv")))
  rm(cors)
  gc()
}

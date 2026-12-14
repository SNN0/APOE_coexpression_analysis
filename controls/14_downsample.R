source("load_modules.R")

draws <- as.integer(Sys.getenv("APOE_DS_DRAWS", unset = "50"))
first_run <- as.integer(Sys.getenv("APOE_DS_START", unset = "1"))
last_run <- as.integer(Sys.getenv("APOE_DS_END", unset = as.character(draws)))
include_real <- tolower(Sys.getenv("APOE_DS_REAL", unset = if (first_run == 1) "true" else "false")) == "true"
seed <- as.integer(Sys.getenv("APOE_DS_SEED", unset = "4040"))
tag <- Sys.getenv("APOE_DS_TAG", unset = "")
size <- as.integer(Sys.getenv("APOE_DS_SIZE", unset = "11"))
runs <- worker_runs(first_run, last_run, include_real)
corr_values <- c(0.95, 0.90, 0.85, 0.80)
step_values <- c(0.25, 0.20)

prepared <- readRDS(file.path(output_dir, "rosmap_vst.rds"))
expr <- prepared$expr
meta <- prepared$meta
counts_name <- paste0("downsample_counts", if (nzchar(tag)) paste0("_", tag) else "", ".csv")
counts_path <- file.path(output_dir, counts_name)
if (file.exists(counts_path)) {
  file.remove(counts_path)
}

set.seed(seed)
for (run in runs) {
  started <- Sys.time()
  kept <- if (run == 0) seq_len(nrow(expr)) else downsample_samples(meta$apoe_genotype, size)
  cors <- compute_correlations(expr[kept, , drop = FALSE], meta[kept, , drop = FALSE], adjust_genotypes = c("E2E3", "E3E4"))
  counts <- count_patterns(cors, run, corr_values, step_values)
  counts$samples <- length(kept)
  rm(cors)
  gc()
  fwrite(counts, counts_path, append = file.exists(counts_path))
  minutes <- round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)
  dec <- counts$pairs[counts$direction == "decreasing" & counts$corr == 0.95 & counts$step == 0.25]
  inc <- counts$pairs[counts$direction == "increasing" & counts$corr == 0.95 & counts$step == 0.25]
  message("run ", run, " (", minutes, " min, ", length(kept), " samples): decreasing 0.95/0.25 = ", dec, ", increasing 0.95/0.25 = ", inc)
}

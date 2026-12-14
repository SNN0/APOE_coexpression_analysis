source("load_modules.R")

permutations <- as.integer(Sys.getenv("APOE_LABEL_PERMUTATIONS", unset = "20"))
first_run <- as.integer(Sys.getenv("APOE_PERM_START", unset = "1"))
last_run <- as.integer(Sys.getenv("APOE_PERM_END", unset = as.character(permutations)))
include_real <- tolower(Sys.getenv("APOE_PERM_REAL", unset = if (first_run == 1) "true" else "false")) == "true"
seed <- as.integer(Sys.getenv("APOE_PERM_SEED", unset = "2026"))
tag <- Sys.getenv("APOE_PERM_TAG", unset = "")
runs <- worker_runs(first_run, last_run, include_real)
corr_values <- c(0.95, 0.90, 0.85, 0.80)
step_values <- c(0.25, 0.20)

prepared <- readRDS(file.path(output_dir, "rosmap_vst.rds"))
expr <- prepared$expr
meta <- prepared$meta
counts_name <- paste0("label_permutation_counts", if (nzchar(tag)) paste0("_", tag) else "", ".csv")
counts_path <- file.path(output_dir, counts_name)
if (file.exists(counts_path)) {
  file.remove(counts_path)
}

set.seed(seed)
for (run in runs) {
  started <- Sys.time()
  labelled <- meta
  if (run > 0) {
    labelled$apoe_genotype <- sample(meta$apoe_genotype)
  }
  cors <- compute_correlations(expr, labelled, adjust_genotypes = c("E2E3", "E3E4"))
  counts <- count_patterns(cors, run, corr_values, step_values)
  rm(cors)
  gc()
  fwrite(counts, counts_path, append = file.exists(counts_path))
  minutes <- round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1)
  main_dec <- counts$pairs[counts$direction == "decreasing" & counts$corr == 0.95 & counts$step == 0.25]
  main_inc <- counts$pairs[counts$direction == "increasing" & counts$corr == 0.80 & counts$step == 0.25]
  message("run ", run, " (", minutes, " min): decreasing 0.95/0.25 = ", main_dec, ", increasing 0.80/0.25 = ", main_inc)
}

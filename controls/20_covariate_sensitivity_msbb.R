source("load_modules.R")

sens_dir <- Sys.getenv("APOE_SENS_OUT", unset = output_dir)
dir.create(sens_dir, showWarnings = FALSE, recursive = TRUE)
individual_file <- Sys.getenv("APOE_INDIVIDUAL_FILE", unset = file.path(data_dir, "MSBB_individual_metadata_v10.csv"))

prepared <- readRDS(file.path(output_dir, "msbb_vst.rds"))
expr <- prepared$expr
meta <- prepared$meta
individual <- utils::read.csv(individual_file)
meta$plaqueMean <- individual$plaqueMean[match(meta$individualID, individual$individualID)]
meta$sex <- factor(as.character(meta$sex))
genotype_all <- as.character(meta$apoe_genotype)

models <- list(
  model_a = c("sex", "ageDeath", "pmi", "Braak", "CDR"),
  model_b = c("sex", "ageDeath", "pmi", "Braak", "CDR", "plaqueMean")
)

apoe_id <- "ENSG00000130203"
apoe_partners <- c(
  COX8A = "ENSG00000176340",
  GNAO1 = "ENSG00000087258",
  VPS29 = "ENSG00000111237",
  TMEM41B = "ENSG00000166471",
  N4BP2L1 = "ENSG00000139597",
  TMEM256 = "ENSG00000205544"
)

read_pairs <- function(direction) {
  read_gz_table(file.path(output_dir, paste0("pairs_msbb_main_", direction, ".csv.gz")))
}

residualize <- function(expr_subset, covariate_data) {
  design <- model.matrix(~ ., data = covariate_data)
  fit <- lm.fit(x = design, y = expr_subset)
  sweep(fit$residuals, 2, colMeans(expr_subset), "+")
}

aligned_flags <- function(aligned, direction) {
  anchor <- if (direction == "decreasing") "E2E3" else "E3E4"
  far <- if (direction == "decreasing") "E3E4" else "E2E3"
  step_1 <- aligned[, anchor] - aligned[, "E3E3"]
  step_2 <- aligned[, "E3E3"] - aligned[, far]
  data.frame(
    same_sign = aligned[, 1] > 0 & aligned[, 2] > 0 & aligned[, 3] > 0,
    ordered = step_1 > 0 & step_2 > 0,
    both_steps_025 = step_1 >= 0.25 & step_2 >= 0.25
  )
}

summary_rows <- list()
pair_rows <- list()
info_rows <- list()
apoe_rows <- list()

for (model_name in names(models)) {
  covariates <- models[[model_name]]
  covariate_data <- meta[, covariates, drop = FALSE]
  keep <- complete.cases(covariate_data)
  covariate_data <- covariate_data[keep, , drop = FALSE]
  genotype <- genotype_all[keep]
  expr_model <- expr[keep, , drop = FALSE]
  counts <- table(factor(genotype, levels = genotypes))
  info_rows[[model_name]] <- data.frame(
    model = model_name,
    covariates = paste(covariates, collapse = " + "),
    samples = sum(keep),
    E2E3 = as.integer(counts["E2E3"]),
    E3E3 = as.integer(counts["E3E3"]),
    E3E4 = as.integer(counts["E3E4"])
  )
  message(model_name, ": ", sum(keep), " samples (", paste(counts, collapse = "/"), ")")

  for (direction in c("decreasing", "increasing")) {
    pairs <- read_pairs(direction)
    used_genes <- unique(c(pairs$gene1, pairs$gene2))
    small <- expr_model[, used_genes, drop = FALSE]
    adjusted <- residualize(small, covariate_data)
    index1 <- match(pairs$gene1, used_genes)
    index2 <- match(pairs$gene2, used_genes)
    sign_value <- ifelse(pairs$sign == "positive", 1, -1)
    raw_r <- pair_r_by_genotype(small, genotype, index1, index2)
    adjusted_r <- pair_r_by_genotype(adjusted, genotype, index1, index2)
    raw_aligned <- raw_r * sign_value
    adjusted_aligned <- adjusted_r * sign_value
    max_change <- apply(abs(raw_r - adjusted_r), 1, max)
    raw_flags <- aligned_flags(raw_aligned, direction)
    adjusted_flags <- aligned_flags(adjusted_aligned, direction)
    summary_rows[[paste(model_name, direction)]] <- data.frame(
      model = model_name,
      direction = direction,
      pairs = nrow(pairs),
      median_max_abs_change = stats::median(max_change),
      mean_max_abs_change = mean(max_change),
      pct_max_change_below_0.10 = 100 * mean(max_change < 0.10),
      pct_raw_ordered = 100 * mean(raw_flags$ordered),
      pct_adjusted_ordered = 100 * mean(adjusted_flags$ordered),
      pct_adjusted_same_sign = 100 * mean(adjusted_flags$same_sign),
      pct_adjusted_same_sign_and_ordered = 100 * mean(adjusted_flags$same_sign & adjusted_flags$ordered),
      pct_raw_both_steps_025 = 100 * mean(raw_flags$both_steps_025),
      pct_adjusted_both_steps_025 = 100 * mean(adjusted_flags$both_steps_025)
    )
    pair_rows[[paste(model_name, direction)]] <- data.frame(
      model = model_name,
      direction = direction,
      gene1 = pairs$gene1,
      gene2 = pairs$gene2,
      sign = pairs$sign,
      raw_E2E3 = raw_r[, "E2E3"],
      raw_E3E3 = raw_r[, "E3E3"],
      raw_E3E4 = raw_r[, "E3E4"],
      adjusted_E2E3 = adjusted_r[, "E2E3"],
      adjusted_E3E3 = adjusted_r[, "E3E3"],
      adjusted_E3E4 = adjusted_r[, "E3E4"],
      max_abs_change = max_change,
      adjusted_ordered = adjusted_flags$ordered,
      adjusted_same_sign = adjusted_flags$same_sign
    )
  }

  apoe_genes <- c(apoe_id, unname(apoe_partners))
  apoe_small <- expr_model[, apoe_genes, drop = FALSE]
  apoe_adjusted <- residualize(apoe_small, covariate_data)
  index_partner <- match(unname(apoe_partners), apoe_genes)
  index_apoe <- rep(match(apoe_id, apoe_genes), length(apoe_partners))
  raw_apoe <- pair_r_by_genotype(apoe_small, genotype, index_apoe, index_partner)
  adjusted_apoe <- pair_r_by_genotype(apoe_adjusted, genotype, index_apoe, index_partner)
  apoe_rows[[model_name]] <- data.frame(
    model = model_name,
    partner = names(apoe_partners),
    raw_E2E3 = raw_apoe[, "E2E3"],
    raw_E3E3 = raw_apoe[, "E3E3"],
    raw_E3E4 = raw_apoe[, "E3E4"],
    adjusted_E2E3 = adjusted_apoe[, "E2E3"],
    adjusted_E3E3 = adjusted_apoe[, "E3E3"],
    adjusted_E3E4 = adjusted_apoe[, "E3E4"]
  )
}

fwrite(do.call(rbind, info_rows), file.path(sens_dir, "msbb_covariate_model_info.csv"))
summary_table <- do.call(rbind, summary_rows)
fwrite(summary_table, file.path(sens_dir, "msbb_covariate_summary.csv"))
fwrite(do.call(rbind, pair_rows), file.path(sens_dir, "msbb_covariate_pairs.csv"))
fwrite(do.call(rbind, apoe_rows), file.path(sens_dir, "msbb_covariate_apoe_pairs.csv"))
print(do.call(rbind, info_rows), row.names = FALSE)
print(summary_table, row.names = FALSE)

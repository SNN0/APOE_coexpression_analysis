# covariate_tables_table1.R
# -----------------------------------------------------------------------------
# Step 1
# Genotype-stratified demographic / neuropathological covariate tables
# for ROSMAP and MSBB.
#
# Outputs are written to: controls_output/
# Prefix: covariate_tables_*
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(stringr)
})

OUT_DIR <- "controls_output"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

find_file <- function(candidates) {
  for (x in candidates) if (file.exists(x)) return(x)
  stop("Could not find any of: ", paste(candidates, collapse = ", "))
}

clean_numeric <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA
  
  # ROSMAP/MSBB age variables sometimes encode old ages as "90+"
  x <- gsub("\\+$", "", x)
  
  suppressWarnings(as.numeric(x))
}

standardize_apoe <- function(x) {
  x <- as.character(x)
  x <- str_replace_all(x, "[/ ]", "")
  x <- dplyr::recode(
    x,
    "23" = "E2E3", "32" = "E2E3", "E2E3" = "E2E3", "e2e3" = "E2E3",
    "33" = "E3E3", "E3E3" = "E3E3", "e3e3" = "E3E3",
    "34" = "E3E4", "43" = "E3E4", "E3E4" = "E3E4", "e3e4" = "E3E4",
    "22" = "E2E2", "E2E2" = "E2E2",
    "24" = "E2E4", "42" = "E2E4", "E2E4" = "E2E4",
    "44" = "E4E4", "E4E4" = "E4E4",
    .default = x
  )
  factor(x, levels = c("E2E3", "E3E3", "E3E4"))
}

coalesce_duplicate_columns <- function(df, suffix = ".external") {
  dup_cols <- names(df)[stringr::str_detect(names(df), paste0("\\", suffix, "$"))]
  for (dup in dup_cols) {
    base <- stringr::str_remove(dup, paste0("\\", suffix, "$"))
    if (base %in% names(df)) {
      df[[base]] <- dplyr::coalesce(as.character(df[[base]]), as.character(df[[dup]]))
      df[[dup]] <- NULL
    }
  }
  df
}

prepare_rosmap_meta <- function() {
  rds_path <- find_file(c("data/ROSMAP_data_cerad1.rds", "ROSMAP_data_cerad1.rds"))
  clinical_path <- find_file(c("ROSMAP_clinical.csv", "data/ROSMAP_clinical.csv"))

  obj <- readRDS(rds_path)
  meta <- as.data.frame(obj$meta_data)
  clinical <- read.csv(clinical_path, stringsAsFactors = FALSE, check.names = FALSE)

  if ("individualID" %in% names(meta) && "individualID" %in% names(clinical)) {
    meta <- meta %>%
      left_join(clinical, by = "individualID", suffix = c("", ".external")) %>%
      coalesce_duplicate_columns(".external")
  }

  if (!"apoe_genotype" %in% names(meta)) stop("ROSMAP metadata lacks apoe_genotype")
  if (!"ceradsc" %in% names(meta)) stop("ROSMAP metadata lacks ceradsc")

  meta <- meta %>%
    mutate(
      apoe_genotype = standardize_apoe(apoe_genotype),
      ceradsc = clean_numeric(ceradsc)
    ) %>%
    filter(ceradsc == 1, !is.na(apoe_genotype))

  meta$apoe_genotype <- factor(as.character(meta$apoe_genotype), levels = c("E2E3", "E3E3", "E3E4"))
  meta <- droplevels(meta)
  meta
}

prepare_msbb_meta <- function() {
  rds_path <- find_file(c("data/MSBB_data.rds", "MSBB_data.rds"))
  fp_path <- find_file(c("FP_metadata.csv", "data/FP_metadata.csv"))

  obj <- readRDS(rds_path)
  meta <- as.data.frame(obj$meta_data)
  fp <- read.csv(fp_path, stringsAsFactors = FALSE, check.names = FALSE)

  if ("specimenID" %in% names(meta) && "specimenID" %in% names(fp)) {
    meta <- meta %>%
      left_join(fp, by = "specimenID", suffix = c("", ".external")) %>%
      coalesce_duplicate_columns(".external")
  }

  # standardize APOE column name
  if (!"apoe_genotype" %in% names(meta)) {
    if ("apoeGenotype" %in% names(meta)) meta$apoe_genotype <- meta$apoeGenotype
    else if ("apoe_genotype" %in% names(meta)) meta$apoe_genotype <- meta$apoe_genotype
    else stop("MSBB metadata lacks apoeGenotype/apoe_genotype")
  }
  if (!"CERAD" %in% names(meta)) stop("MSBB metadata lacks CERAD")

  meta <- meta %>%
    mutate(
      apoe_genotype = standardize_apoe(apoe_genotype),
      CERAD = clean_numeric(CERAD)
    ) %>%
    filter(CERAD == 1, !is.na(apoe_genotype))

  meta$apoe_genotype <- factor(as.character(meta$apoe_genotype), levels = c("E2E3", "E3E3", "E3E4"))
  meta <- droplevels(meta)
  meta
}

summarize_continuous <- function(meta, vars) {
  purrr::map_dfr(vars, function(v) {
    if (!v %in% names(meta)) return(NULL)
    x <- clean_numeric(meta[[v]])
    tmp <- tibble(apoe_genotype = meta$apoe_genotype, value = x) %>%
      group_by(apoe_genotype) %>%
      summarize(
        n_nonmissing = sum(!is.na(value)),
        mean = mean(value, na.rm = TRUE),
        sd = sd(value, na.rm = TRUE),
        median = median(value, na.rm = TRUE),
        q1 = quantile(value, 0.25, na.rm = TRUE),
        q3 = quantile(value, 0.75, na.rm = TRUE),
        missing = sum(is.na(value)),
        .groups = "drop"
      ) %>%
      mutate(variable = v) %>%
      select(variable, everything())
    tmp
  })
}

summarize_categorical <- function(meta, vars) {
  purrr::map_dfr(vars, function(v) {
    if (!v %in% names(meta)) return(NULL)
    meta %>%
      select(apoe_genotype, value = all_of(v)) %>%
      filter(!is.na(apoe_genotype), !is.na(value)) %>%
      mutate(
        apoe_genotype = factor(as.character(apoe_genotype), levels = c("E2E3", "E3E3", "E3E4")),
        value = as.character(value)
      ) %>%
      count(apoe_genotype, value, name = "n") %>%
      group_by(apoe_genotype) %>%
      mutate(total = sum(n), percent = ifelse(total > 0, 100 * n / total, NA_real_)) %>%
      ungroup() %>%
      mutate(variable = v) %>%
      select(variable, apoe_genotype, category = value, n, total, percent)
  })
}

pvalue_continuous <- function(meta, v) {
  if (!v %in% names(meta)) return(tibble(variable = v, test = NA_character_, p_value = NA_real_, note = "missing"))
  df <- tibble(group = meta$apoe_genotype, value = clean_numeric(meta[[v]])) %>% drop_na(group, value)
  if (n_distinct(df$group) < 2 || n_distinct(df$value) < 2) {
    return(tibble(variable = v, test = "Kruskal-Wallis", p_value = NA_real_, note = "constant_or_insufficient"))
  }
  p <- tryCatch(kruskal.test(value ~ group, data = df)$p.value, error = function(e) NA_real_)
  tibble(variable = v, test = "Kruskal-Wallis", p_value = p, note = NA_character_)
}

pvalue_categorical <- function(meta, v) {
  if (!v %in% names(meta)) return(tibble(variable = v, test = NA_character_, p_value = NA_real_, note = "missing"))
  df <- tibble(group = meta$apoe_genotype, value = as.character(meta[[v]])) %>% drop_na(group, value)
  tab <- table(df$value, df$group)
  if (nrow(tab) < 2 || ncol(tab) < 2) {
    return(tibble(variable = v, test = "Fisher exact", p_value = NA_real_, note = "constant_or_insufficient"))
  }
  p <- tryCatch(fisher.test(tab, simulate.p.value = TRUE, B = 10000)$p.value, error = function(e) NA_real_)
  tibble(variable = v, test = "Fisher exact (simulated if needed)", p_value = p, note = NA_character_)
}

run_one <- function(meta, cohort, continuous_vars, categorical_vars) {
  meta$apoe_genotype <- factor(as.character(meta$apoe_genotype), levels = c("E2E3", "E3E3", "E3E4"))
  meta <- droplevels(meta)

  cat("\n=== ", cohort, " ===\n", sep = "")
  print(table(meta$apoe_genotype))

  write.csv(meta, file.path(OUT_DIR, paste0("covariate_tables_", cohort, "_metadata_used.csv")), row.names = FALSE)

  cont <- summarize_continuous(meta, continuous_vars)
  catg <- summarize_categorical(meta, categorical_vars)
  pvals <- bind_rows(
    map_dfr(continuous_vars, ~pvalue_continuous(meta, .x)) %>% mutate(variable_type = "continuous"),
    map_dfr(categorical_vars, ~pvalue_categorical(meta, .x)) %>% mutate(variable_type = "categorical")
  ) %>% select(variable, variable_type, test, p_value, note)

  write.csv(cont, file.path(OUT_DIR, paste0("covariate_tables_", cohort, "_continuous_summary.csv")), row.names = FALSE)
  write.csv(catg, file.path(OUT_DIR, paste0("covariate_tables_", cohort, "_categorical_summary.csv")), row.names = FALSE)
  write.csv(pvals, file.path(OUT_DIR, paste0("covariate_tables_", cohort, "_covariate_pvalues.csv")), row.names = FALSE)

  invisible(list(meta = meta, continuous = cont, categorical = catg, pvalues = pvals))
}

rosmap_continuous <- c("age_death", "age_at_visit_max", "age_first_ad_dx", "cts_mmse30_first_ad_dx", "cts_mmse30_lv", "pmi", "braaksc", "ceradsc", "educ")
rosmap_categorical <- c("msex", "race", "spanish", "cogdx", "dcfdx_lv")

msbb_continuous <- c("ageDeath", "pmi", "CERAD", "Braak", "CDR", "plaqueMean")
msbb_categorical <- c("sex", "race", "ethnicity", "tissue", "assay")

ros <- run_one(prepare_rosmap_meta(), "ROSMAP", rosmap_continuous, rosmap_categorical)
msb <- run_one(prepare_msbb_meta(), "MSBB", msbb_continuous, msbb_categorical)

combined_p <- bind_rows(
  ros$pvalues %>% mutate(cohort = "ROSMAP"),
  msb$pvalues %>% mutate(cohort = "MSBB")
) %>% select(cohort, everything())
write.csv(combined_p, file.path(OUT_DIR, "covariate_tables_combined_covariate_pvalues.csv"), row.names = FALSE)

cat("\nDone. Outputs written to ", OUT_DIR, " with prefix covariate_tables_*\n", sep = "")


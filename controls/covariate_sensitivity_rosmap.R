# covariate_sensitivity_rosmap.R
# ------------------------------------------------------------------------------
# Covariate-adjusted co-expression sensitivity analysis (ROSMAP; Supplementary File 1)
# RDS-based version for consistency with manuscript Table 1 / Table 2.
#
# Purpose:
#   Test whether the gene-pair patterns reported in the manuscript are preserved
#   after adjusting expression values for selected covariates.
#
# Pattern inputs:
#   ROSMAP decreasing:
#     pattern/Rosmap_0.95cor_decreasing.rds or Rosmap_0.95cor_decreasing.rds
#     positive_cor_decreasing + negative_cor_decreasing are combined.
#
#   ROSMAP increasing:
#     pattern/Rosmap_0.80cor_increasing.rds or Rosmap_0.80cor_increasing.rds
#     positive_cor_increasing + negative_cor_increasing are combined.
#
#   MSBB decreasing:
#     pattern/msbb_0.95cor_decreasing.rds or msbb_0.95cor_decreasing.rds
#     positive_cor_decreasing + negative_cor_decreasing are combined.
#
#   MSBB increasing:
#     not used by default, because no MSBB increasing pattern was reported.
#
# Expected pattern counts, if the RDS objects match the manuscript:
#   ROSMAP decreasing: 4660 + 4139 = 8799
#   ROSMAP increasing: 341 + 215 = 556
#   MSBB decreasing: 2428 + 1527 = 3955
#
# Covariate models:
#   ROSMAP:
#     expression ~ msex + age_death + pmi + educ + braaksc + cts_mmse30_lv + cogdx_binary_binary
#
#   MSBB:
#     expression ~ sex + ageDeath + pmi + Braak + CDR + plaqueMean
#
# Notes:
#   - APOE genotype is NOT included as a covariate because it is the main grouping
#     variable.
#   - cogdx is included as a binary clinical-severity covariate
#     grouping cogdx 1-3 versus cogdx 4-6. cts_mmse30_lv is retained
#     as the continuous clinical-severity covariate.
#
# Outputs:
#   controls_output/covariate_adjusted_*.csv
# ------------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tibble)
  library(DESeq2)
  library(tidyr)
})

OUT_DIR <- "controls_output_cogdx_binary_1_3_vs_4_6"
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

GENOTYPE_LEVELS <- c("E2E3", "E3E3", "E3E4")

# ------------------------------------------------------------------------------
# Helpers
# ------------------------------------------------------------------------------

find_file <- function(candidates, required = TRUE) {
  hit <- candidates[file.exists(candidates)]
  if (length(hit) == 0) {
    if (required) {
      stop("None of these files were found:\n", paste(candidates, collapse = "\n"))
    } else {
      return(NA_character_)
    }
  }
  hit[[1]]
}

strip_version <- function(x) {
  sub("\\..*$", "", as.character(x))
}

clean_numeric <- function(x) {
  x <- as.character(x)
  x <- trimws(x)
  x[x %in% c("", "NA", "NaN", "NULL")] <- NA
  x <- gsub("\\+$", "", x) # converts "90+" to "90"
  suppressWarnings(as.numeric(x))
}

standardize_apoe <- function(x) {
  x <- as.character(x)
  x <- dplyr::recode(
    x,
    "23" = "E2E3",
    "33" = "E3E3",
    "34" = "E3E4",
    "22" = "E2E2",
    "24" = "E2E4",
    "44" = "E4E4",
    .default = x
  )
  factor(x, levels = GENOTYPE_LEVELS)
}

standardize_count_gene_ids <- function(counts) {
  rownames(counts) <- strip_version(rownames(counts))
  counts <- counts[!duplicated(rownames(counts)), , drop = FALSE]
  counts
}

standardize_expr_gene_ids <- function(expr) {
  colnames(expr) <- strip_version(colnames(expr))
  expr <- expr[, !duplicated(colnames(expr)), drop = FALSE]
  expr
}

safe_cor_test <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  x <- x[ok]
  y <- y[ok]

  if (length(x) < 3 || length(unique(x)) < 2 || length(unique(y)) < 2) {
    return(list(r = NA_real_, p = NA_real_, n = length(x)))
  }

  ct <- suppressWarnings(cor.test(x, y, method = "pearson"))
  list(r = unname(ct$estimate), p = ct$p.value, n = length(x))
}

coalesce_duplicate_columns <- function(df, suffix_pattern) {
  dup_cols <- names(df)[stringr::str_detect(names(df), suffix_pattern)]
  for (dup in dup_cols) {
    base <- stringr::str_remove(dup, suffix_pattern)
    if (base %in% names(df)) {
      df[[base]] <- dplyr::coalesce(as.character(df[[base]]), as.character(df[[dup]]))
      df[[dup]] <- NULL
    }
  }
  df
}

edge_df_from_pattern_part <- function(x) {
  x <- as.data.frame(x)

  # Pattern objects may have gene1/gene2 columns or rownames with "gene1_gene2".
  if (all(c("gene1", "gene2") %in% names(x))) {
    out <- x %>%
      transmute(gene1 = strip_version(.data$gene1),
                gene2 = strip_version(.data$gene2))
  } else if (all(c("Gene1", "Gene2") %in% names(x))) {
    out <- x %>%
      transmute(gene1 = strip_version(.data$Gene1),
                gene2 = strip_version(.data$Gene2))
  } else {
    rn <- rownames(x)
    if (length(rn) == 0 || all(is.na(rn))) {
      stop("Pattern object has no gene1/gene2 columns and no usable rownames.")
    }
    split <- strsplit(rn, "_", fixed = TRUE)
    ok <- lengths(split) >= 2
    out <- tibble(
      gene1 = sapply(split[ok], `[`, 1),
      gene2 = sapply(split[ok], `[`, 2)
    ) %>%
      mutate(gene1 = strip_version(gene1),
             gene2 = strip_version(gene2))
  }

  out %>%
    filter(!is.na(gene1), !is.na(gene2),
           gene1 != "", gene2 != "",
           gene1 != gene2) %>%
    mutate(geneA = pmin(gene1, gene2),
           geneB = pmax(gene1, gene2)) %>%
    distinct(geneA, geneB) %>%
    transmute(gene1 = geneA, gene2 = geneB)
}

combine_pattern_parts <- function(obj, part_names) {
  parts <- list()

  for (nm in part_names) {
    if (nm %in% names(obj)) {
      part <- obj[[nm]]
      if (!is.null(part) && nrow(as.data.frame(part)) > 0) {
        parts[[nm]] <- edge_df_from_pattern_part(part)
      }
    }
  }

  if (length(parts) == 0) {
    return(tibble(gene1 = character(), gene2 = character()))
  }

  bind_rows(parts) %>% distinct(gene1, gene2)
}

# ------------------------------------------------------------------------------
# Load metadata + expression
# ------------------------------------------------------------------------------

load_rosmap <- function() {
  rds_path <- find_file(c("data/ROSMAP_data_cerad1.rds", "ROSMAP_data_cerad1.rds"))
  clinical_path <- find_file(c("ROSMAP_clinical.csv", "data/ROSMAP_clinical.csv"))

  dat <- readRDS(rds_path)
  counts <- standardize_count_gene_ids(dat$counts)
  meta <- dat$meta_data

  meta$specimenID <- as.character(meta$specimenID)
  meta$apoe_genotype <- standardize_apoe(meta$apoe_genotype)

  clinical <- read.csv(clinical_path, stringsAsFactors = FALSE, check.names = FALSE)

  if ("individualID" %in% names(meta) && "individualID" %in% names(clinical)) {
    meta <- meta %>%
      left_join(clinical, by = "individualID", suffix = c("", ".clinical"))
    meta <- coalesce_duplicate_columns(meta, "\\.clinical$")
  }

  meta <- meta %>%
    filter(.data$apoe_genotype %in% GENOTYPE_LEVELS) %>%
    mutate(apoe_genotype = factor(as.character(.data$apoe_genotype), levels = GENOTYPE_LEVELS)) %>%
    droplevels()

  stopifnot(all(meta$specimenID %in% colnames(counts)))
  counts <- counts[, meta$specimenID, drop = FALSE]

  numeric_covs <- c("age_death", "pmi", "educ", "braaksc", "cts_mmse30_lv")
  for (v in intersect(numeric_covs, names(meta))) {
    meta[[v]] <- clean_numeric(meta[[v]])
  }
  if ("msex" %in% names(meta)) {
    meta$msex <- factor(as.character(meta$msex))
  }
  if ("cogdx" %in% names(meta)) {
    cogdx_num <- clean_numeric(meta$cogdx)
    meta$cogdx_binary <- dplyr::case_when(
      cogdx_num %in% c(1, 2, 3) ~ "cogdx_1_3",
      cogdx_num %in% c(4, 5, 6) ~ "cogdx_4_6",
      TRUE ~ NA_character_
    )
    meta$cogdx_binary <- factor(meta$cogdx_binary, levels = c("cogdx_1_3", "cogdx_4_6"))
  }

  list(counts = counts, meta = meta)
}

load_msbb <- function() {
  rds_path <- find_file(c("data/MSBB_data.rds", "MSBB_data.rds"))
  fp_path <- find_file(c("FP_metadata.csv", "data/FP_metadata.csv"))

  dat <- readRDS(rds_path)
  counts <- standardize_count_gene_ids(dat$counts)
  meta <- dat$meta_data
  meta$specimenID <- as.character(meta$specimenID)

  fp <- read.csv(fp_path, stringsAsFactors = FALSE, check.names = FALSE)
  fp$specimenID <- as.character(fp$specimenID)

  meta <- meta %>%
    left_join(fp, by = "specimenID", suffix = c("", ".fp"))
  meta <- coalesce_duplicate_columns(meta, "\\.fp$")

  if (!"apoe_genotype" %in% names(meta)) {
    if ("apoeGenotype" %in% names(meta)) {
      meta$apoe_genotype <- meta$apoeGenotype
    } else {
      stop("No APOE genotype column found in MSBB metadata.")
    }
  }

  meta$apoe_genotype <- standardize_apoe(meta$apoe_genotype)

  meta <- meta %>%
    filter(.data$apoe_genotype %in% GENOTYPE_LEVELS) %>%
    mutate(apoe_genotype = factor(as.character(.data$apoe_genotype), levels = GENOTYPE_LEVELS)) %>%
    droplevels()

  stopifnot(all(meta$specimenID %in% colnames(counts)))
  counts <- counts[, meta$specimenID, drop = FALSE]

  numeric_covs <- c("ageDeath", "pmi", "Braak", "CDR", "plaqueMean")
  for (v in intersect(numeric_covs, names(meta))) {
    meta[[v]] <- clean_numeric(meta[[v]])
  }
  if ("sex" %in% names(meta)) {
    meta$sex <- factor(as.character(meta$sex))
  }

  list(counts = counts, meta = meta)
}

vst_expression <- function(counts, meta) {
  counts <- round(as.matrix(counts))
  storage.mode(counts) <- "integer"

  dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = meta,
    design = ~ 1
  )

  dds <- estimateSizeFactors(dds)
  vst_mat <- assay(vst(dds, blind = TRUE))
  expr <- t(vst_mat) # samples x genes
  expr <- as.data.frame(expr)
  expr <- standardize_expr_gene_ids(expr)
  expr
}

# ------------------------------------------------------------------------------
# Residualization
# ------------------------------------------------------------------------------

usable_covariates <- function(meta, covariates) {
  covariates <- covariates[covariates %in% names(meta)]

  keep <- c()
  dropped <- c()

  for (v in covariates) {
    x <- meta[[v]]
    if (all(is.na(x))) {
      dropped <- c(dropped, paste0(v, " (all NA)"))
      next
    }

    x_nonmiss <- x[!is.na(x)]
    if (length(unique(as.character(x_nonmiss))) < 2) {
      dropped <- c(dropped, paste0(v, " (constant)"))
      next
    }

    keep <- c(keep, v)
  }

  list(keep = keep, dropped = dropped)
}

residualize_expression <- function(expr, meta, covariates) {
  cov_info <- usable_covariates(meta, covariates)
  covs <- cov_info$keep

  if (length(covs) == 0) {
    stop("No usable covariates for residualization.")
  }

  model_df <- meta[, covs, drop = FALSE]
  complete_idx <- complete.cases(model_df)

  expr_cc <- expr[complete_idx, , drop = FALSE]
  meta_cc <- meta[complete_idx, , drop = FALSE]
  model_df <- meta_cc[, covs, drop = FALSE]

  message("Covariates used: ", paste(covs, collapse = ", "))
  if (length(cov_info$dropped) > 0) {
    message("Covariates dropped: ", paste(cov_info$dropped, collapse = "; "))
  }
  message("Samples retained: ", nrow(meta_cc), " / ", nrow(meta))

  form <- as.formula(paste("~", paste(covs, collapse = " + ")))
  X <- model.matrix(form, data = model_df)

  expr_mat <- as.matrix(expr_cc)
  residual_mat <- matrix(NA_real_, nrow = nrow(expr_mat), ncol = ncol(expr_mat))
  colnames(residual_mat) <- colnames(expr_mat)
  rownames(residual_mat) <- rownames(expr_mat)

  for (j in seq_len(ncol(expr_mat))) {
    y <- expr_mat[, j]
    fit <- lm.fit(x = X, y = y)
    residual_mat[, j] <- fit$residuals + mean(y, na.rm = TRUE)
  }

  list(
    expr_raw = as.data.frame(expr_cc),
    expr_adjusted = as.data.frame(residual_mat),
    meta = meta_cc,
    covariates_used = covs,
    covariates_dropped = cov_info$dropped
  )
}

# ------------------------------------------------------------------------------
# RDS-based pattern loading
# ------------------------------------------------------------------------------

load_patterns <- function() {
  ros_dec_path <- find_file(c(
    "pattern/Rosmap_0.95cor_decreasing.rds",
    "Rosmap_0.95cor_decreasing.rds",
    "data/Rosmap_0.95cor_decreasing.rds"
  ))

  ros_inc_path <- find_file(c(
    "pattern/Rosmap_0.80cor_increasing.rds",
    "Rosmap_0.80cor_increasing.rds",
    "data/Rosmap_0.80cor_increasing.rds"
  ))

  msbb_dec_path <- find_file(c(
    "pattern/msbb_0.95cor_decreasing.rds",
    "msbb_0.95cor_decreasing.rds",
    "data/msbb_0.95cor_decreasing.rds"
  ))

  ros_dec_obj <- readRDS(ros_dec_path)
  ros_inc_obj <- readRDS(ros_inc_path)
  msbb_dec_obj <- readRDS(msbb_dec_path)

  ros_dec <- combine_pattern_parts(
    ros_dec_obj,
    c("positive_cor_decreasing", "negative_cor_decreasing")
  ) %>%
    mutate(cohort = "ROSMAP", pattern = "decreasing", source_file = basename(ros_dec_path))

  ros_inc <- combine_pattern_parts(
    ros_inc_obj,
    c("positive_cor_increasing", "negative_cor_increasing")
  ) %>%
    mutate(cohort = "ROSMAP", pattern = "increasing", source_file = basename(ros_inc_path))

  msbb_dec <- combine_pattern_parts(
    msbb_dec_obj,
    c("positive_cor_decreasing", "negative_cor_decreasing")
  ) %>%
    mutate(cohort = "MSBB", pattern = "decreasing", source_file = basename(msbb_dec_path))

  patterns <- bind_rows(ros_dec, ros_inc, msbb_dec) %>%
    select(cohort, pattern, source_file, gene1, gene2) %>%
    distinct()

  write_csv(patterns, file.path(OUT_DIR, "covariate_adjusted_combined_pattern_edges_used.csv"))

  pattern_summary <- patterns %>%
    dplyr::group_by(cohort, pattern, source_file) %>%
    dplyr::summarise(n_edges = dplyr::n(), .groups = "drop")

  write_csv(pattern_summary, file.path(OUT_DIR, "covariate_adjusted_pattern_edge_counts_used.csv"))

  gene_summary <- patterns %>%
    tidyr::pivot_longer(
      cols = c("gene1", "gene2"),
      values_to = "gene",
      names_to = "gene_position"
    ) %>%
    dplyr::distinct(cohort, pattern, gene) %>%
    dplyr::group_by(cohort, pattern) %>%
    dplyr::summarise(n_genes = dplyr::n(), .groups = "drop")

  write_csv(gene_summary, file.path(OUT_DIR, "covariate_adjusted_combined_pattern_gene_summary.csv"))

  message("Pattern edge counts:")
  print(pattern_summary)

  patterns
}

# ------------------------------------------------------------------------------
# Correlation comparison
# ------------------------------------------------------------------------------

pair_cor_by_genotype <- function(expr, meta, gene1, gene2) {
  g1 <- strip_version(gene1)
  g2 <- strip_version(gene2)

  g1_found <- g1 %in% colnames(expr)
  g2_found <- g2 %in% colnames(expr)

  out <- lapply(GENOTYPE_LEVELS, function(gt) {
    idx <- as.character(meta$apoe_genotype) == gt

    if (!g1_found || !g2_found || sum(idx) < 3) {
      return(tibble(
        apoe_genotype = gt,
        n = sum(idx),
        r = NA_real_,
        p = NA_real_,
        gene1_found = g1_found,
        gene2_found = g2_found
      ))
    }

    ct <- safe_cor_test(expr[idx, g1], expr[idx, g2])

    tibble(
      apoe_genotype = gt,
      n = ct$n,
      r = ct$r,
      p = ct$p,
      gene1_found = g1_found,
      gene2_found = g2_found
    )
  })

  bind_rows(out)
}

compare_pairs <- function(expr_raw, expr_adjusted, meta, pairs) {
  if (nrow(pairs) == 0) return(tibble::tibble())
  
  res <- lapply(seq_len(nrow(pairs)), function(i) {
    row <- pairs[i, , drop = FALSE]
    g1 <- row$gene1[[1]]
    g2 <- row$gene2[[1]]
    
    raw <- pair_cor_by_genotype(expr_raw, meta, g1, g2) %>%
      dplyr::rename(
        r_raw = r,
        p_raw = p,
        gene1_found_raw = gene1_found,
        gene2_found_raw = gene2_found
      )
    
    adj <- pair_cor_by_genotype(expr_adjusted, meta, g1, g2) %>%
      dplyr::rename(
        r_adjusted = r,
        p_adjusted = p,
        gene1_found_adjusted = gene1_found,
        gene2_found_adjusted = gene2_found
      )
    
    out <- dplyr::left_join(raw, adj, by = c("apoe_genotype", "n")) %>%
      dplyr::mutate(
        gene1 = g1,
        gene2 = g2,
        abs_delta_raw_adjusted = abs(.data$r_raw - .data$r_adjusted)
      )
    
    meta_cols <- setdiff(names(row), c("gene1", "gene2"))
    for (mc in meta_cols) out[[mc]] <- row[[mc]][[1]]
    
    out
  })
  
  dplyr::bind_rows(res) %>%
    dplyr::select(
      dplyr::any_of(c(
        "cohort", "pattern", "source_file", "gene1", "gene2",
        "apoe_genotype", "n",
        "r_raw", "p_raw", "r_adjusted", "p_adjusted",
        "abs_delta_raw_adjusted",
        "gene1_found_raw", "gene2_found_raw",
        "gene1_found_adjusted", "gene2_found_adjusted"
      ))
    )
}

pattern_flags <- function(pair_long) {
  if (nrow(pair_long) == 0) return(tibble::tibble())
  
  wide <- pair_long %>%
    dplyr::select(cohort, pattern, source_file, gene1, gene2,
                  apoe_genotype, r_raw, r_adjusted, abs_delta_raw_adjusted) %>%
    tidyr::pivot_wider(
      names_from = apoe_genotype,
      values_from = c(r_raw, r_adjusted, abs_delta_raw_adjusted),
      names_sep = "_"
    )
  
  wide %>%
    dplyr::mutate(
      max_abs_delta = pmax(
        abs_delta_raw_adjusted_E2E3,
        abs_delta_raw_adjusted_E3E3,
        abs_delta_raw_adjusted_E3E4,
        na.rm = TRUE
      ),
      
      raw_monotonic_decreasing_numeric =
        r_raw_E2E3 > r_raw_E3E3 & r_raw_E3E3 > r_raw_E3E4,
      raw_monotonic_increasing_numeric =
        r_raw_E2E3 < r_raw_E3E3 & r_raw_E3E3 < r_raw_E3E4,
      raw_monotonic_any =
        raw_monotonic_decreasing_numeric | raw_monotonic_increasing_numeric,
      
      adjusted_monotonic_decreasing_numeric =
        r_adjusted_E2E3 > r_adjusted_E3E3 & r_adjusted_E3E3 > r_adjusted_E3E4,
      adjusted_monotonic_increasing_numeric =
        r_adjusted_E2E3 < r_adjusted_E3E3 & r_adjusted_E3E3 < r_adjusted_E3E4,
      adjusted_monotonic_any =
        adjusted_monotonic_decreasing_numeric | adjusted_monotonic_increasing_numeric,
      
      same_numeric_monotonic_direction =
        (raw_monotonic_decreasing_numeric & adjusted_monotonic_decreasing_numeric) |
        (raw_monotonic_increasing_numeric & adjusted_monotonic_increasing_numeric),
      
      same_sign_all_genotypes =
        sign(r_raw_E2E3) == sign(r_adjusted_E2E3) &
        sign(r_raw_E3E3) == sign(r_adjusted_E3E3) &
        sign(r_raw_E3E4) == sign(r_adjusted_E3E4),
      
      same_sign_and_same_direction =
        same_sign_all_genotypes & same_numeric_monotonic_direction
    )
}

summarize_flags <- function(flags) {
  if (nrow(flags) == 0) return(tibble())

  flags %>%
    group_by(cohort, pattern) %>%
    summarise(
      n_edges = n(),
      median_max_abs_delta = median(max_abs_delta, na.rm = TRUE),
      mean_max_abs_delta = mean(max_abs_delta, na.rm = TRUE),
      pct_max_abs_delta_lt_0.05 = mean(max_abs_delta < 0.05, na.rm = TRUE) * 100,
      pct_max_abs_delta_lt_0.10 = mean(max_abs_delta < 0.10, na.rm = TRUE) * 100,
      pct_adjusted_monotonic_any = mean(adjusted_monotonic_any, na.rm = TRUE) * 100,
      pct_same_numeric_monotonic_direction = mean(same_numeric_monotonic_direction, na.rm = TRUE) * 100,
      pct_same_sign_and_same_direction = mean(same_sign_and_same_direction, na.rm = TRUE) * 100,
      .groups = "drop"
    )
}

debug_gene_presence <- function(cohort_name, expr, genes) {
  tibble(
    gene = genes,
    found = genes %in% colnames(expr)
  ) %>%
    write_csv(file.path(OUT_DIR, paste0("covariate_adjusted_", cohort_name, "_debug_gene_presence.csv")))
}

# ------------------------------------------------------------------------------
# Run cohort
# ------------------------------------------------------------------------------

run_cohort <- function(cohort_name, loader, covariates, patterns_all) {
  message("\n=== ", cohort_name, " ===")

  dat <- loader()
  counts <- dat$counts
  meta <- dat$meta

  message("Samples by APOE genotype:")
  print(table(meta$apoe_genotype))

  expr <- vst_expression(counts, meta)
  rownames(expr) <- meta$specimenID

  adj <- residualize_expression(expr, meta, covariates)

  # APOE-centered pairs from the manuscript
  apoe_pairs <- tibble(
    cohort = cohort_name,
    pattern = "APOE-centered",
    source_file = "manual_APOE_pairs",
    gene1 = "ENSG00000130203", # APOE
    gene2 = c(
      "ENSG00000176340", # COX8A
      "ENSG00000087258", # GNAO1
      "ENSG00000111237", # VPS29
      "ENSG00000166471", # TMEM41B
      "ENSG00000139597"  # N4BP2L1
    ),
    pair_label = c("APOE-COX8A", "APOE-GNAO1", "APOE-VPS29", "APOE-TMEM41B", "APOE-N4BP2L1")
  )

  apoe_res <- compare_pairs(adj$expr_raw, adj$expr_adjusted, adj$meta, apoe_pairs)
  write_csv(apoe_res, file.path(OUT_DIR, paste0("covariate_adjusted_", cohort_name, "_apoe_pair_raw_vs_adjusted.csv")))

  cohort_patterns <- patterns_all %>%
    filter(.data$cohort == cohort_name)

  pattern_res <- compare_pairs(adj$expr_raw, adj$expr_adjusted, adj$meta, cohort_patterns)
  write_csv(pattern_res, file.path(OUT_DIR, paste0("covariate_adjusted_", cohort_name, "_pattern_pair_raw_vs_adjusted.csv")))

  flags <- pattern_flags(pattern_res)
  write_csv(flags, file.path(OUT_DIR, paste0("covariate_adjusted_", cohort_name, "_pattern_pair_preservation_flags.csv")))

  summary <- summarize_flags(flags)
  write_csv(summary, file.path(OUT_DIR, paste0("covariate_adjusted_", cohort_name, "_pattern_preservation_summary.csv")))

  pattern_genes <- unique(c(cohort_patterns$gene1, cohort_patterns$gene2))
  debug_gene_presence(cohort_name, adj$expr_raw, pattern_genes)

  model_info <- tibble(
    cohort = cohort_name,
    n_samples_original = nrow(meta),
    n_samples_after_complete_case_filter = nrow(adj$meta),
    covariates_used = paste(adj$covariates_used, collapse = "; "),
    covariates_dropped = paste(adj$covariates_dropped, collapse = "; ")
  )
  write_csv(model_info, file.path(OUT_DIR, paste0("covariate_adjusted_", cohort_name, "_model_info.csv")))

  list(
    apoe = apoe_res,
    pattern = pattern_res,
    flags = flags,
    summary = summary,
    model_info = model_info
  )
}

# ------------------------------------------------------------------------------
# Main
# ------------------------------------------------------------------------------

patterns_all <- load_patterns()

rosmap_covariates <- c(
  "msex",
  "age_death",
  "pmi",
  "educ",
  "braaksc",
  "cts_mmse30_lv",
  "cogdx_binary"
)

msbb_covariates <- c(
  "sex",
  "ageDeath",
  "pmi",
  "Braak",
  "CDR",
  "plaqueMean"
)

ros_res <- run_cohort("ROSMAP", load_rosmap, rosmap_covariates, patterns_all)
msbb_res <- run_cohort("MSBB", load_msbb, msbb_covariates, patterns_all)

final_summary <- bind_rows(ros_res$summary, msbb_res$summary)
write_csv(final_summary, file.path(OUT_DIR, "covariate_adjusted_covariate_adjusted_pattern_final_summary.csv"))

model_info <- bind_rows(ros_res$model_info, msbb_res$model_info)
write_csv(model_info, file.path(OUT_DIR, "covariate_adjusted_model_info_combined.csv"))

message("\nDone.")
message("Outputs written to: ", OUT_DIR)
print(final_summary)

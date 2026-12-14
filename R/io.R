strip_version <- function(ids) {
  sub("\\..*$", "", ids)
}

standardize_meta <- function(meta, cohort) {
  meta <- as.data.frame(meta)
  meta$specimenID <- as.character(meta$specimenID)
  if (cohort == "msbb") {
    codes <- as.character(meta$apoeGenotype)
    meta$apoe_genotype <- unname(genotype_labels[codes])
  }
  meta$apoe_genotype <- factor(as.character(meta$apoe_genotype), levels = genotypes)
  stopifnot(!anyNA(meta$apoe_genotype))
  rownames(meta) <- meta$specimenID
  meta
}

use_unversioned_ids <- function(counts) {
  ids <- strip_version(rownames(counts))
  keep <- !duplicated(ids)
  dropped <- sum(!keep)
  if (dropped > 0) {
    message("Dropped ", dropped, " rows with duplicated gene ids after removing versions")
  }
  counts <- counts[keep, , drop = FALSE]
  rownames(counts) <- ids[keep]
  counts
}

load_cohort <- function(path, cohort) {
  raw <- readRDS(path)
  counts <- as.matrix(raw$counts)
  meta <- standardize_meta(raw$meta_data, cohort)
  stopifnot(identical(colnames(counts), meta$specimenID))
  counts <- use_unversioned_ids(counts)
  list(cohort = cohort, counts = counts, meta = meta)
}

genotype_table <- function(meta) {
  counts <- table(meta$apoe_genotype)
  data.frame(
    genotype = names(counts),
    n = as.integer(counts),
    row.names = NULL
  )
}

check_cohort <- function(cohort, expected_n, expected_genes) {
  n_samples <- ncol(cohort$counts)
  n_genes <- nrow(cohort$counts)
  stopifnot(n_samples == sum(expected_n))
  stopifnot(identical(as.integer(table(cohort$meta$apoe_genotype)), as.integer(expected_n)))
  stopifnot(n_genes == expected_genes)
  invisible(TRUE)
}

read_gz_table <- function(path) {
  if (requireNamespace("R.utils", quietly = TRUE)) {
    return(data.table::fread(path))
  }
  data.table::as.data.table(utils::read.csv(gzfile(path), stringsAsFactors = FALSE))
}

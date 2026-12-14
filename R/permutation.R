count_patterns <- function(cors, run, corr_values, step_values) {
  rows <- list()
  for (direction in c("decreasing", "increasing")) {
    candidates <- find_candidates(cors, direction, candidate_floor[["corr"]], candidate_floor[["step"]])
    for (corr in corr_values) {
      for (step in step_values) {
        kept <- apply_thresholds(candidates, corr, step)
        rows[[paste(direction, corr, step)]] <- cbind(
          data.frame(run = run, direction = direction, corr = corr, step = step),
          summarize_pairs(kept),
          apoe_degree_summary(kept)
        )
      }
    }
  }
  do.call(rbind, rows)
}

downsample_samples <- function(genotype, size) {
  groups <- split(seq_along(genotype), as.character(genotype))
  kept <- lapply(groups, function(index) {
    if (length(index) <= size) {
      return(index)
    }
    sample(index, size)
  })
  sort(unlist(kept, use.names = FALSE))
}

worker_runs <- function(first_run, last_run, include_real) {
  c(if (include_real) 0L, first_run:last_run)
}

gene_overlap_row <- function(pairs, msbb_genes, background) {
  genes <- intersect(merged_genes(pairs), background)
  overlap <- gene_overlap(genes, msbb_genes, background)
  data.frame(
    rosmap_pairs = nrow(pairs),
    rosmap_genes = length(genes),
    msbb_genes = overlap$genes_b,
    shared = overlap$shared,
    expected = overlap$expected,
    ratio = overlap$ratio,
    odds_ratio = overlap$odds_ratio,
    fisher_p = overlap$fisher_p
  )
}

gene_overlap_rows <- function(cors, run, specs, msbb_lists, background) {
  rows <- list()
  for (direction in unique(vapply(specs, function(x) x$direction, character(1)))) {
    candidates <- find_candidates(cors, direction, candidate_floor[["corr"]], candidate_floor[["step"]])
    for (spec in specs[vapply(specs, function(x) x$direction == direction, logical(1))]) {
      kept <- apply_thresholds(candidates, spec$corr, spec$step)
      row <- gene_overlap_row(kept, msbb_lists[[spec$msbb]], background)
      rows[[spec$label]] <- cbind(data.frame(run = run, set = spec$label), row)
    }
  }
  do.call(rbind, rows)
}

gene_overlap <- function(genes_a, genes_b, background) {
  a <- intersect(genes_a, background)
  b <- intersect(genes_b, background)
  shared <- intersect(a, b)
  n_background <- length(background)
  expected <- length(a) * length(b) / n_background
  table_2x2 <- matrix(
    c(
      length(shared),
      length(setdiff(a, b)),
      length(setdiff(b, a)),
      n_background - length(union(a, b))
    ),
    nrow = 2
  )
  fisher <- stats::fisher.test(table_2x2, alternative = "greater")
  hypergeometric_p <- stats::phyper(
    length(shared) - 1,
    length(a),
    n_background - length(a),
    length(b),
    lower.tail = FALSE
  )
  data.frame(
    genes_a = length(a),
    genes_b = length(b),
    background = n_background,
    shared = length(shared),
    expected = expected,
    ratio = length(shared) / expected,
    odds_ratio = unname(fisher$estimate),
    fisher_p = fisher$p.value,
    hypergeometric_p = hypergeometric_p
  )
}

shared_genes <- function(genes_a, genes_b, background) {
  intersect(intersect(genes_a, background), intersect(genes_b, background))
}

pair_overlap <- function(pairs_a, pairs_b, background) {
  key_a <- pair_key(pairs_a$gene1, pairs_a$gene2)
  key_b <- pair_key(pairs_b$gene1, pairs_b$gene2)
  shared_pairs <- intersect(key_a, key_b)
  common_genes <- shared_genes(merged_genes(pairs_a), merged_genes(pairs_b), background)
  inside_a <- sum(pairs_a$gene1 %in% common_genes & pairs_a$gene2 %in% common_genes)
  inside_b <- sum(pairs_b$gene1 %in% common_genes & pairs_b$gene2 %in% common_genes)
  possible <- length(common_genes) * (length(common_genes) - 1) / 2
  expected <- if (possible > 0) inside_a * inside_b / possible else 0
  data.frame(
    shared_pairs = length(shared_pairs),
    expected_shared_pairs = expected,
    pairs_a = nrow(pairs_a),
    pairs_b = nrow(pairs_b)
  )
}

threshold_grid <- function(candidates, corr_values, step_values) {
  rows <- list()
  for (corr in corr_values) {
    for (step in step_values) {
      kept <- apply_thresholds(candidates, corr, step)
      summary <- summarize_pairs(kept)
      rows[[length(rows) + 1]] <- cbind(data.frame(corr = corr, step = step), summary)
    }
  }
  do.call(rbind, rows)
}

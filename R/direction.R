group_pair_r <- function(expr, rows, index1, index2, method = "pearson") {
  block <- expr[rows, , drop = FALSE]
  if (method == "spearman") {
    block <- apply(block, 2, rank)
  }
  centered <- sweep(block, 2, colMeans(block))
  lengths <- sqrt(colSums(centered^2))
  scaled <- sweep(centered, 2, lengths, "/")
  colSums(scaled[, index1, drop = FALSE] * scaled[, index2, drop = FALSE])
}

pair_r_by_genotype <- function(expr, genotype, index1, index2, method = "pearson") {
  columns <- lapply(genotypes, function(g) {
    group_pair_r(expr, which(genotype == g), index1, index2, method)
  })
  out <- do.call(cbind, columns)
  colnames(out) <- genotypes
  out
}

direction_metrics <- function(aligned, direction) {
  if (direction == "decreasing") {
    ordered <- aligned[, "E2E3"] > aligned[, "E3E3"] & aligned[, "E3E3"] > aligned[, "E3E4"]
    same_sign <- aligned[, "E2E3"] > 0
    change <- aligned[, "E2E3"] - aligned[, "E3E4"]
  } else {
    ordered <- aligned[, "E3E4"] > aligned[, "E3E3"] & aligned[, "E3E3"] > aligned[, "E2E3"]
    same_sign <- aligned[, "E3E4"] > 0
    change <- aligned[, "E3E4"] - aligned[, "E2E3"]
  }
  c(
    monotone = mean(ordered),
    same_sign = mean(same_sign),
    both = mean(ordered & same_sign),
    mean_change = mean(change)
  )
}

permutation_p <- function(observed, null_values) {
  (1 + sum(null_values >= observed)) / (length(null_values) + 1)
}

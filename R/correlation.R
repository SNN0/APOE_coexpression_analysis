bh_upper_triangle <- function(p_upper) {
  stats::p.adjust(p_upper, method = "BH")
}

genotype_correlation <- function(expr, adjust = TRUE) {
  n <- nrow(expr)
  r <- stats::cor(expr)
  if (!adjust) {
    return(list(r = r, p_adj = NULL, n = n))
  }
  upper <- upper.tri(r)
  r_upper <- r[upper]
  t_stat <- r_upper * sqrt((n - 2) / (1 - r_upper^2))
  p_upper <- 2 * stats::pt(-abs(t_stat), df = n - 2)
  rm(t_stat, r_upper)
  adjusted <- bh_upper_triangle(p_upper)
  rm(p_upper)
  p_adj <- matrix(NA_real_, nrow = nrow(r), ncol = ncol(r), dimnames = dimnames(r))
  p_adj[upper] <- adjusted
  list(r = r, p_adj = p_adj, n = n)
}

compute_correlations <- function(expr, meta, adjust_genotypes = genotypes) {
  groups <- split_by_genotype(expr, meta)
  results <- lapply(genotypes, function(g) {
    genotype_correlation(groups[[g]], adjust = g %in% adjust_genotypes)
  })
  names(results) <- genotypes
  results
}

adjusted_at <- function(entry, index) {
  if (is.null(entry$p_adj)) {
    return(rep(NA_real_, nrow(index)))
  }
  entry$p_adj[index]
}

pair_index <- function(cor_list, gene1, gene2) {
  genes <- rownames(cor_list[[1]]$r)
  i <- match(gene1, genes)
  j <- match(gene2, genes)
  cbind(lo = pmin(i, j), hi = pmax(i, j))
}

lookup_r <- function(cor_list, genotype, gene1, gene2) {
  index <- pair_index(cor_list, gene1, gene2)
  cor_list[[genotype]]$r[index]
}

lookup_p_adj <- function(cor_list, genotype, gene1, gene2) {
  index <- pair_index(cor_list, gene1, gene2)
  cor_list[[genotype]]$p_adj[index]
}

gene_row <- function(cor_list, gene) {
  genes <- rownames(cor_list[[1]]$r)
  i <- match(gene, genes)
  rows <- lapply(genotypes, function(g) {
    r <- cor_list[[g]]$r[i, ]
    lo <- pmin(i, seq_along(genes))
    hi <- pmax(i, seq_along(genes))
    p <- cor_list[[g]]$p_adj[cbind(lo, hi)]
    out <- data.frame(r, p)
    names(out) <- c(paste0("r_", g), paste0("p_adj_", g))
    out
  })
  out <- do.call(cbind, rows)
  out$gene <- genes
  out <- out[out$gene != gene, , drop = FALSE]
  out[, c("gene", setdiff(names(out), "gene"))]
}

pair_profile <- function(cor_list, gene1, gene2) {
  out <- data.frame(gene1 = gene1, gene2 = gene2, stringsAsFactors = FALSE)
  for (genotype in genotypes) {
    out[[paste0("r_", genotype)]] <- lookup_r(cor_list, genotype, gene1, gene2)
  }
  for (genotype in genotypes) {
    out[[paste0("p_adj_", genotype)]] <- lookup_p_adj(cor_list, genotype, gene1, gene2)
  }
  out
}

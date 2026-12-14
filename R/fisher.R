fisher_z_test <- function(r1, n1, r2, n2) {
  se <- sqrt(1 / (n1 - 3) + 1 / (n2 - 3))
  z <- (atanh(r1) - atanh(r2)) / se
  data.frame(z = z, p = 2 * stats::pnorm(-abs(z)))
}

difference_comparisons <- function(direction) {
  g <- pattern_genotypes(direction)
  list(
    ref_vs_mid = c(g[["ref"]], g[["mid"]]),
    mid_vs_target = c(g[["mid"]], g[["target"]]),
    ref_vs_target = c(g[["ref"]], g[["target"]])
  )
}

test_pair_differences <- function(pairs, direction, group_sizes) {
  tested <- data.table::data.table(
    gene1 = pairs$gene1,
    gene2 = pairs$gene2,
    sign = pairs$sign
  )
  for (genotype in genotypes) {
    data.table::set(tested, j = paste0("r_", genotype), value = pairs[[paste0("r_", genotype)]])
  }
  comparisons <- difference_comparisons(direction)
  for (name in names(comparisons)) {
    first <- comparisons[[name]][1]
    second <- comparisons[[name]][2]
    result <- fisher_z_test(
      pairs[[paste0("r_", first)]], group_sizes[[first]],
      pairs[[paste0("r_", second)]], group_sizes[[second]]
    )
    data.table::set(tested, j = paste0("z_", name), value = result$z)
    data.table::set(tested, j = paste0("p_", name), value = result$p)
    data.table::set(tested, j = paste0("p_adj_", name), value = stats::p.adjust(result$p, method = "BH"))
  }
  tested
}

summarize_differences <- function(tested, alpha = bh_alpha) {
  sig_mid <- tested$p_adj_ref_vs_mid < alpha
  sig_target <- tested$p_adj_ref_vs_target < alpha
  sig_step <- tested$p_adj_mid_vs_target < alpha
  data.frame(
    pairs = nrow(tested),
    ref_vs_mid = sum(sig_mid),
    mid_vs_target = sum(sig_step),
    ref_vs_target = sum(sig_target),
    ref_vs_both = sum(sig_mid & sig_target),
    all_three = sum(sig_mid & sig_target & sig_step),
    fraction_ref_vs_target = mean(sig_target),
    fraction_ref_vs_both = mean(sig_mid & sig_target),
    median_p_ref_vs_mid = stats::median(tested$p_ref_vs_mid),
    median_p_ref_vs_target = stats::median(tested$p_ref_vs_target)
  )
}

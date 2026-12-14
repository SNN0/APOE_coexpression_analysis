pattern_genotypes <- function(direction) {
  if (direction == "decreasing") {
    return(c(ref = "E2E3", mid = "E3E3", target = "E3E4"))
  }
  c(ref = "E3E4", mid = "E3E3", target = "E2E3")
}

find_candidates <- function(cor_list, direction, floor_corr, floor_step, alpha = bh_alpha) {
  g <- pattern_genotypes(direction)
  r_ref <- cor_list[[g[["ref"]]]]$r
  p_ref <- cor_list[[g[["ref"]]]]$p_adj
  selected <- which(abs(r_ref) > floor_corr & p_ref < alpha)
  hit <- arrayInd(selected, dim(r_ref))
  ref_r <- r_ref[hit]
  mid_r <- cor_list[[g[["mid"]]]]$r[hit]
  target_r <- cor_list[[g[["target"]]]]$r[hit]
  direction_sign <- sign(ref_r)
  step_1 <- direction_sign * (ref_r - mid_r)
  step_2 <- direction_sign * (mid_r - target_r)
  same_sign <- sign(mid_r) == direction_sign & sign(target_r) == direction_sign
  keep <- same_sign & step_1 >= floor_step & step_2 >= floor_step
  hit <- hit[keep, , drop = FALSE]
  genes <- rownames(r_ref)
  candidates <- data.table::data.table(
    gene1 = genes[hit[, 2]],
    gene2 = genes[hit[, 1]],
    sign = ifelse(ref_r[keep] > 0, "positive", "negative"),
    r_ref = ref_r[keep],
    step_1 = step_1[keep],
    step_2 = step_2[keep]
  )
  for (genotype in genotypes) {
    data.table::set(candidates, j = paste0("r_", genotype), value = cor_list[[genotype]]$r[hit])
  }
  for (genotype in genotypes) {
    data.table::set(candidates, j = paste0("p_adj_", genotype), value = adjusted_at(cor_list[[genotype]], hit))
  }
  data.table::set(candidates, j = "min_step", value = pmin(candidates$step_1, candidates$step_2))
  data.table::set(candidates, j = "direction", value = direction)
  candidates
}

apply_thresholds <- function(candidates, corr_threshold, step_threshold) {
  keep <- abs(candidates$r_ref) > corr_threshold & candidates$min_step >= step_threshold
  candidates[keep]
}

set_directions <- function(cohort_name, set_name) {
  names(pattern_thresholds[[paste0(cohort_name, "_", set_name)]])
}

pair_key <- function(gene1, gene2) {
  paste(pmin(gene1, gene2), pmax(gene1, gene2), sep = "|")
}

merged_genes <- function(pairs) {
  unique(c(pairs$gene1, pairs$gene2))
}

summarize_pairs <- function(pairs) {
  data.frame(
    pairs = nrow(pairs),
    positive = sum(pairs$sign == "positive"),
    negative = sum(pairs$sign == "negative"),
    merged_genes = length(merged_genes(pairs))
  )
}

apoe_degree_summary <- function(pairs, gene = apoe_id) {
  degree <- table(c(pairs$gene1, pairs$gene2))
  data.frame(
    apoe_pairs = sum(pairs$gene1 == gene | pairs$gene2 == gene),
    max_degree = if (length(degree) > 0) as.integer(max(degree)) else 0L
  )
}

old_pattern_pairs <- function(path, direction) {
  patterns <- readRDS(path)
  keep <- grep(direction, names(patterns))
  rows <- lapply(patterns[keep], function(x) {
    x <- as.data.frame(x)
    if (nrow(x) == 0) {
      return(NULL)
    }
    data.frame(
      gene1 = strip_version(x$gene1),
      gene2 = strip_version(x$gene2),
      sign = ifelse(x$ref_corr > 0, "positive", "negative"),
      ref_corr = x$ref_corr,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

compare_pair_sets <- function(new_pairs, old_pairs, label) {
  new_keys <- pair_key(new_pairs$gene1, new_pairs$gene2)
  old_keys <- pair_key(old_pairs$gene1, old_pairs$gene2)
  both <- intersect(new_keys, old_keys)
  data.frame(
    comparison = label,
    new_pairs = length(new_keys),
    old_pairs = length(old_keys),
    in_both = length(both),
    only_new = length(setdiff(new_keys, old_keys)),
    only_old = length(setdiff(old_keys, new_keys)),
    identical_sets = setequal(new_keys, old_keys),
    new_positive = sum(new_pairs$sign == "positive"),
    old_positive = sum(old_pairs$sign == "positive"),
    new_genes = length(unique(c(new_pairs$gene1, new_pairs$gene2))),
    old_genes = length(unique(c(old_pairs$gene1, old_pairs$gene2)))
  )
}

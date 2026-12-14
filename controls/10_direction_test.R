source("load_modules.R")

permutations <- as.integer(Sys.getenv("APOE_PERMUTATIONS", unset = "2000"))
metric_names <- c("monotone", "same_sign", "both", "mean_change")

read_pairs <- function(direction) {
  read_gz_table(file.path(output_dir, paste0("pairs_rosmap_main_", direction, ".csv.gz")))
}

prepared <- readRDS(file.path(output_dir, "msbb_vst.rds"))
expr <- prepared$expr
genotype <- as.character(prepared$meta$apoe_genotype)
network_edges <- fread(file.path(output_dir, "apoe_network_edges.csv"))
network_keys <- pair_key(network_edges$gene1, network_edges$gene2)

set.seed(1)
summary_rows <- list()
null_rows <- list()
observed_rows <- list()
for (direction in c("decreasing", "increasing")) {
  pairs <- read_pairs(direction)
  pairs <- pairs[pairs$gene1 %in% colnames(expr) & pairs$gene2 %in% colnames(expr), ]
  used_genes <- unique(c(pairs$gene1, pairs$gene2))
  small <- expr[, used_genes, drop = FALSE]
  index1 <- match(pairs$gene1, used_genes)
  index2 <- match(pairs$gene2, used_genes)
  sign_value <- ifelse(pairs$sign == "positive", 1, -1)
  observed_r <- pair_r_by_genotype(small, genotype, index1, index2)
  usable <- is.finite(rowSums(observed_r))
  pairs <- pairs[usable, ]
  index1 <- index1[usable]
  index2 <- index2[usable]
  sign_value <- sign_value[usable]
  observed_r <- observed_r[usable, , drop = FALSE]
  observed_aligned <- observed_r * sign_value
  message(direction, ": ", nrow(pairs), " ROSMAP pairs with both genes measured in MSBB")

  subsets <- list(
    all = rep(TRUE, nrow(pairs)),
    positive = pairs$sign == "positive",
    negative = pairs$sign == "negative",
    apoe_network = pair_key(pairs$gene1, pairs$gene2) %in% network_keys,
    apoe_direct = pairs$gene1 == apoe_id | pairs$gene2 == apoe_id
  )
  subsets <- subsets[vapply(subsets, sum, numeric(1)) > 0]

  null_array <- array(NA_real_, dim = c(permutations, length(subsets), length(metric_names)), dimnames = list(NULL, names(subsets), metric_names))
  for (b in seq_len(permutations)) {
    shuffled <- sample(genotype)
    aligned <- pair_r_by_genotype(small, shuffled, index1, index2) * sign_value
    for (name in names(subsets)) {
      null_array[b, name, ] <- direction_metrics(aligned[subsets[[name]], , drop = FALSE], direction)
    }
  }

  for (name in names(subsets)) {
    observed <- direction_metrics(observed_aligned[subsets[[name]], , drop = FALSE], direction)
    for (metric in metric_names) {
      null_values <- null_array[, name, metric]
      summary_rows[[paste(direction, name, metric)]] <- data.frame(
        direction = direction,
        subset = name,
        pairs = sum(subsets[[name]]),
        metric = metric,
        observed = observed[[metric]],
        null_mean = mean(null_values),
        null_low = unname(stats::quantile(null_values, 0.025)),
        null_high = unname(stats::quantile(null_values, 0.975)),
        p_value = permutation_p(observed[[metric]], null_values)
      )
    }
  }
  null_rows[[direction]] <- data.frame(direction = direction, value = null_array[, "all", "monotone"])
  observed_rows[[direction]] <- data.frame(direction = direction, observed = summary_rows[[paste(direction, "all monotone")]]$observed)

  detail <- data.table(
    gene1 = pairs$gene1,
    gene2 = pairs$gene2,
    sign = pairs$sign,
    rosmap_r_E2E3 = pairs$r_E2E3,
    rosmap_r_E3E3 = pairs$r_E3E3,
    rosmap_r_E3E4 = pairs$r_E3E4,
    msbb_r_E2E3 = observed_r[, "E2E3"],
    msbb_r_E3E3 = observed_r[, "E3E3"],
    msbb_r_E3E4 = observed_r[, "E3E4"]
  )
  fwrite(detail, file.path(output_dir, paste0("direction_test_pairs_", direction, ".csv")))
  if ("apoe_direct" %in% names(subsets)) {
    fwrite(detail[subsets$apoe_direct], file.path(output_dir, paste0("direction_test_apoe_pairs_", direction, ".csv")))
  }
}

summary_table <- do.call(rbind, summary_rows)
fwrite(summary_table, file.path(output_dir, "direction_test_summary.csv"))
print(summary_table[summary_table$metric %in% c("monotone", "same_sign", "both"), ], row.names = FALSE)
direction_plot <- plot_direction_null(do.call(rbind, null_rows), do.call(rbind, observed_rows))
save_plot(direction_plot, "direction_test_null", 8, 3.5)

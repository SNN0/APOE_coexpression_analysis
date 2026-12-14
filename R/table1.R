summarize_continuous <- function(values, group, label) {
  by_group <- split(values, group)
  cells <- vapply(by_group, function(x) {
    x <- x[!is.na(x)]
    sprintf("%.1f (%.1f-%.1f)", stats::median(x), stats::quantile(x, 0.25), stats::quantile(x, 0.75))
  }, character(1))
  missing <- vapply(by_group, function(x) sum(is.na(x)), numeric(1))
  p_value <- stats::kruskal.test(values ~ group)$p.value
  data.frame(
    variable = label,
    level = "median (Q1-Q3)",
    t(cells),
    missing = paste(missing, collapse = "/"),
    p_value = p_value,
    test = "Kruskal-Wallis",
    row.names = NULL,
    check.names = FALSE
  )
}

summarize_categorical <- function(values, group, label) {
  counts <- table(values, group)
  totals <- colSums(counts)
  rows <- lapply(rownames(counts), function(level) {
    cells <- sprintf("%d (%.0f%%)", counts[level, ], 100 * counts[level, ] / totals)
    data.frame(variable = label, level = level, t(cells), row.names = NULL, check.names = FALSE)
  })
  table_rows <- do.call(rbind, rows)
  names(table_rows)[-(1:2)] <- colnames(counts)
  p_value <- tryCatch(
    stats::fisher.test(counts)$p.value,
    error = function(e) stats::fisher.test(counts, simulate.p.value = TRUE, B = 100000)$p.value
  )
  table_rows$missing <- ""
  table_rows$p_value <- c(p_value, rep(NA_real_, nrow(table_rows) - 1))
  table_rows$test <- c("Fisher exact", rep("", nrow(table_rows) - 1))
  table_rows
}

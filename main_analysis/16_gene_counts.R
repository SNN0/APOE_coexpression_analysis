source("load_modules.R")

read_pairs <- function(cohort_name, set_name, direction) {
  read_gz_table(file.path(output_dir, paste0("pairs_", cohort_name, "_", set_name, "_", direction, ".csv.gz")))
}
measured <- function(cohort_name) {
  colnames(readRDS(file.path(output_dir, paste0(cohort_name, "_vst.rds")))$expr)
}

background <- intersect(measured("rosmap"), measured("msbb"))
sets <- list(
  c("rosmap", "main", "decreasing"),
  c("rosmap", "main", "increasing"),
  c("msbb", "main", "decreasing"),
  c("msbb", "main", "increasing"),
  c("msbb", "supplement", "decreasing")
)

rows <- list()
for (one in sets) {
  pairs <- read_pairs(one[1], one[2], one[3])
  row <- gene_count_row(pairs, background)
  rows[[paste(one, collapse = "_")]] <- cbind(data.frame(cohort = one[1], set = one[2], direction = one[3]), row)
}
gene_counts <- do.call(rbind, rows)
fwrite(gene_counts, file.path(output_dir, "gene_counts.csv"))
print(gene_counts, row.names = FALSE)

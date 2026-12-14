source("load_modules.R")

biotype_lists <- load_biotype_lists(
  file.path(reference_dir, "gene_with_protein_product.txt"),
  file.path(reference_dir, "RNA_long_non-coding.txt")
)
read_pairs <- function(cohort_name, set_name, direction) {
  read_gz_table(file.path(output_dir, paste0("pairs_", cohort_name, "_", set_name, "_", direction, ".csv.gz")))
}
measured <- function(cohort_name) {
  colnames(readRDS(file.path(output_dir, paste0(cohort_name, "_vst.rds")))$expr)
}

rosmap_genes <- measured("rosmap")
msbb_genes <- measured("msbb")
all_genes <- union(rosmap_genes, msbb_genes)
index <- data.table(ensembl = all_genes)
index[, symbol := add_symbols(ensembl, biotype_lists$symbols)]
index[, biotype := classify_biotype(ensembl, biotype_lists)]
index[, measured_in_rosmap := ensembl %in% rosmap_genes]
index[, measured_in_msbb := ensembl %in% msbb_genes]

memberships <- list(
  rosmap_decreasing = merged_genes(read_pairs("rosmap", "main", "decreasing")),
  rosmap_increasing = merged_genes(read_pairs("rosmap", "main", "increasing")),
  msbb_main_decreasing = merged_genes(read_pairs("msbb", "main", "decreasing")),
  msbb_main_increasing = merged_genes(read_pairs("msbb", "main", "increasing")),
  msbb_supplement_decreasing = merged_genes(read_pairs("msbb", "supplement", "decreasing")),
  apoe_network = fread(file.path(output_dir, "apoe_network_nodes.csv"))$gene
)
for (name in names(memberships)) {
  set(index, j = name, value = index$ensembl %in% memberships[[name]])
}
index <- index[order(symbol, ensembl)]
fwrite(index, file.path(output_dir, "gene_index.csv.gz"))
message("Genes in the index: ", nrow(index))

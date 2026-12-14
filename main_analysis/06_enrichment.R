source("load_modules.R")

args <- commandArgs(trailingOnly = TRUE)

read_genes <- function(file) {
  fread(file.path(output_dir, file))[[1]]
}

gene_lists <- list(
  rosmap_decreasing = read_genes("merged_genes_rosmap_decreasing.csv"),
  rosmap_increasing = read_genes("merged_genes_rosmap_increasing.csv"),
  apoe_network = fread(file.path(output_dir, "apoe_network_nodes.csv"))$gene,
  msbb_main_decreasing = read_genes("merged_genes_msbb_main_decreasing.csv"),
  msbb_main_increasing = read_genes("merged_genes_msbb_main_increasing.csv"),
  msbb_supplement_decreasing = read_genes("merged_genes_msbb_supplement_decreasing.csv"),
  shared_main_decreasing = read_genes("shared_genes_main_decreasing.csv"),
  shared_main_increasing = read_genes("shared_genes_main_increasing.csv"),
  shared_supplement_decreasing = read_genes("shared_genes_supplement_decreasing.csv")
)
selected_lists <- if (length(args) > 0) args else names(gene_lists)

summary_rows <- list()
for (list_name in selected_lists) {
  genes <- gene_lists[[list_name]]
  message("Enrichment: ", list_name, ", ", length(genes), " genes")
  table <- run_enrichment(genes)
  fwrite(table, file.path(output_dir, paste0("enrichment_", list_name, ".csv")))
  counts <- term_counts(table)
  summary_rows[[list_name]] <- data.frame(
    list = list_name,
    genes = length(genes),
    significant_terms = sum(counts$Freq),
    BP = counts$Freq[counts$Var1 == "BP"],
    CC = counts$Freq[counts$Var1 == "CC"],
    MF = counts$Freq[counts$Var1 == "MF"],
    KEGG = counts$Freq[counts$Var1 == "KEGG"]
  )
}
fwrite(do.call(rbind, summary_rows), file.path(output_dir, paste0("enrichment_summary", if (length(args) > 0) paste0("_", paste(args, collapse = "_")) else "", ".csv")))

source("load_modules.R")

biotype_lists <- load_biotype_lists(
  file.path(reference_dir, "gene_with_protein_product.txt"),
  file.path(reference_dir, "RNA_long_non-coding.txt")
)
ad_genes <- unique(utils::read.csv(file.path(reference_dir, "AD_related_gene_list.yeni.csv"))$ENSEMBL)

read_pairs <- function(cohort_name, set_name, direction) {
  read_gz_table(file.path(output_dir, paste0("pairs_", cohort_name, "_", set_name, "_", direction, ".csv.gz")))
}
measured <- function(cohort_name) {
  colnames(readRDS(file.path(output_dir, paste0(cohort_name, "_vst.rds")))$expr)
}

test_rows <- list()
count_rows <- list()
gene_sets <- list()
for (cohort_name in c("rosmap", "msbb")) {
  set_name <- "main"
  universe <- measured(cohort_name)
  decreasing <- merged_genes(read_pairs(cohort_name, set_name, "decreasing"))
  increasing <- merged_genes(read_pairs(cohort_name, set_name, "increasing"))
  sets <- list(decreasing = decreasing, increasing = increasing, both = union(decreasing, increasing))
  gene_sets[[cohort_name]] <- sets
  for (set_label in names(sets)) {
    tests <- lncrna_tests(sets[[set_label]], universe, biotype_lists)
    test_rows[[paste(cohort_name, set_label)]] <- cbind(data.frame(cohort = cohort_name, genes = set_label), tests)
    counts <- biotype_counts(intersect(sets[[set_label]], universe), biotype_lists)
    count_rows[[paste(cohort_name, set_label)]] <- cbind(data.frame(cohort = cohort_name, genes = set_label), counts)
  }
}
fwrite(do.call(rbind, test_rows), file.path(output_dir, "lncrna_fisher_tests.csv"))
fwrite(do.call(rbind, count_rows), file.path(output_dir, "lncrna_biotype_counts.csv"))
print(do.call(rbind, test_rows)[, c("cohort", "genes", "test", "pattern_genes", "in_class_in_pattern", "odds_ratio", "p_value")])

rosmap_pairs <- rbind(read_pairs("rosmap", "main", "decreasing"), read_pairs("rosmap", "main", "increasing"), fill = TRUE)
lncrna_in_pattern <- intersect(gene_sets$rosmap$both, biotype_lists$lncrna)
partners <- lncrna_partners(rosmap_pairs, lncrna_in_pattern, ad_genes)
partners$lncrna_symbol <- add_symbols(partners$lncrna, biotype_lists$symbols)
partners$partner_symbol <- add_symbols(partners$partner, biotype_lists$symbols)
fwrite(partners, file.path(output_dir, "lncrna_partners_rosmap.csv"))
ad_partners <- partners[partners$partner_is_ad_gene, ]
fwrite(ad_partners, file.path(output_dir, "lncrna_ad_partners_rosmap.csv"))
message("lncRNAs in ROSMAP patterns: ", length(lncrna_in_pattern), "; with an AD-gene partner: ", length(unique(ad_partners$lncrna)))

focus <- partners[partners$lncrna_symbol %in% "SETBP1-DT" | partners$partner_symbol %in% c("PSENEN", "SETBP1-DT"), ]
fwrite(focus, file.path(output_dir, "lncrna_setbp1dt_psenen.csv"))

msbb_main_decreasing <- merged_genes(read_pairs("msbb", "main", "decreasing"))
shared_decreasing <- intersect(intersect(gene_sets$rosmap$decreasing, gene_sets$msbb$decreasing), biotype_lists$lncrna)
shared_table <- data.table(
  ensembl = shared_decreasing,
  symbol = add_symbols(shared_decreasing, biotype_lists$symbols),
  in_msbb_main_decreasing = shared_decreasing %in% msbb_main_decreasing
)
fwrite(shared_table, file.path(output_dir, "lncrna_shared_decreasing_rosmap_msbb.csv"))
shared_both <- intersect(intersect(gene_sets$rosmap$both, gene_sets$msbb$both), biotype_lists$lncrna)
fwrite(data.table(ensembl = shared_both, symbol = add_symbols(shared_both, biotype_lists$symbols)), file.path(output_dir, "lncrna_shared_both_rosmap_msbb.csv"))
message("Shared lncRNAs, decreasing sets: ", nrow(shared_table), " (", sum(shared_table$in_msbb_main_decreasing), " also in the MSBB main list)")

msbb_cors_path <- file.path(output_dir, "msbb_correlations.rds")
if (file.exists(msbb_cors_path) && nrow(ad_partners) > 0) {
  msbb_cors <- readRDS(msbb_cors_path)
  ad_pair_profile <- pair_profile(msbb_cors, ad_partners$lncrna, ad_partners$partner)
  ad_pair_profile$lncrna_symbol <- add_symbols(ad_pair_profile$gene1, biotype_lists$symbols)
  ad_pair_profile$partner_symbol <- add_symbols(ad_pair_profile$gene2, biotype_lists$symbols)
  fwrite(ad_pair_profile, file.path(output_dir, "lncrna_ad_pairs_in_msbb.csv"))
}

edges <- ad_partners[, c("lncrna", "partner", "sign")]
names(edges) <- c("gene1", "gene2", "sign")
nodes <- data.frame(gene = unique(c(edges$gene1, edges$gene2)), stringsAsFactors = FALSE)
nodes$role <- ifelse(nodes$gene %in% lncrna_in_pattern, "lncrna", "ad_gene")
nodes$symbol <- add_symbols(nodes$gene, biotype_lists$symbols)
symbols <- stats::setNames(nodes$symbol, nodes$gene)
fwrite(nodes, file.path(output_dir, "lncrna_ad_network_nodes.csv"))
if (nrow(edges) > 0) {
  network_plot <- plot_network(nodes, edges, label_genes = nodes$gene, symbols = symbols)
  save_plot(network_plot, "lncrna_ad_network_rosmap", 9, 7)
}

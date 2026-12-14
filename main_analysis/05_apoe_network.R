source("load_modules.R")

biotype_lists <- load_biotype_lists(
  file.path(reference_dir, "gene_with_protein_product.txt"),
  file.path(reference_dir, "RNA_long_non-coding.txt")
)

read_pairs <- function(cohort_name, set_name, direction) {
  read_gz_table(file.path(output_dir, paste0("pairs_", cohort_name, "_", set_name, "_", direction, ".csv.gz")))
}

rosmap_decreasing <- read_pairs("rosmap", "main", "decreasing")
rosmap_increasing <- read_pairs("rosmap", "main", "increasing")
all_pairs <- rbind(rosmap_decreasing, rosmap_increasing, fill = TRUE)
edges <- all_pairs[, .(gene1, gene2, sign, direction, r_E2E3, r_E3E3, r_E3E4, p_adj_E2E3, p_adj_E3E3, p_adj_E3E4)]

network <- neighborhood(edges, apoe_id, 2)
nodes <- assign_node_roles(network, apoe_id, lncrna_genes = union(biotype_lists$lncrna, ensembl_only_lncrna))
nodes$symbol <- add_symbols(nodes$gene, biotype_lists$symbols)
symbols <- stats::setNames(nodes$symbol, nodes$gene)
fwrite(nodes, file.path(output_dir, "apoe_network_nodes.csv"))
fwrite(network$edges, file.path(output_dir, "apoe_network_edges.csv"))

old_multi_linked <- c(
  "ENSG00000100399", "ENSG00000101439", "ENSG00000109610", "ENSG00000167614", "ENSG00000171262",
  "ENSG00000108443", "ENSG00000136986", "ENSG00000107816", "ENSG00000029363", "ENSG00000107560",
  "ENSG00000180900"
)
new_multi_linked <- nodes$gene[nodes$role == "multi_linked"]
partners <- nodes$gene[nodes$role == "first_degree"]
earlier_edges <- fread(file.path(reference_dir, "MSSB_APOE.sif"), header = FALSE, sep = "\t")
setnames(earlier_edges, c("gene1", "type", "gene2"))
earlier_keys <- pair_key(earlier_edges$gene1, earlier_edges$gene2)
earlier_nodes <- unique(c(earlier_edges$gene1, earlier_edges$gene2))
edge_keys <- pair_key(network$edges$gene1, network$edges$gene2)
comparison <- data.frame(
  item = c(
    "nodes", "nodes shared with the earlier network file", "edges", "edges shared with the earlier network file",
    "first-degree partners", "second-degree genes", "multi-linked nodes", "multi-linked nodes shared with the earlier hand-made list"
  ),
  earlier = c(length(earlier_nodes), length(earlier_nodes), nrow(earlier_edges), nrow(earlier_edges), 5, 80, length(old_multi_linked), length(old_multi_linked)),
  now = c(
    nrow(nodes), length(intersect(nodes$gene, earlier_nodes)), nrow(network$edges), length(intersect(edge_keys, earlier_keys)),
    length(partners), sum(nodes$degree == 2), length(new_multi_linked), length(intersect(new_multi_linked, old_multi_linked))
  )
)
fwrite(comparison, file.path(output_dir, "apoe_network_vs_earlier.csv"))
print(comparison)
print(nodes[nodes$role %in% c("first_degree", "multi_linked"), c("gene", "symbol", "role")])

prepared <- list(
  rosmap = readRDS(file.path(output_dir, "rosmap_vst.rds")),
  msbb = readRDS(file.path(output_dir, "msbb_vst.rds"))
)
sample_sizes <- lapply(prepared, function(x) table(x$meta$apoe_genotype))

profile_rows <- list()
for (cohort_name in names(prepared)) {
  apoe_table <- fread(file.path(output_dir, paste0(cohort_name, "_apoe_correlations.csv")))
  for (partner in partners) {
    for (genotype in genotypes) {
      r_value <- apoe_table[gene == partner, get(paste0("r_", genotype))]
      p_value <- apoe_table[gene == partner, get(paste0("p_adj_", genotype))]
      n <- as.integer(sample_sizes[[cohort_name]][[genotype]])
      interval <- fisher_interval(r_value, n)
      profile_rows[[length(profile_rows) + 1]] <- data.frame(
        cohort = cohort_name,
        partner = symbols[[partner]],
        genotype = genotype,
        n = n,
        r = r_value,
        lower = interval$lower,
        upper = interval$upper,
        p_adj = p_value
      )
    }
  }
}
profile <- do.call(rbind, profile_rows)
fwrite(profile, file.path(output_dir, "apoe_partner_profile.csv"))
for (cohort_name in names(prepared)) {
  one <- profile[profile$cohort == cohort_name, ]
  one$genotype <- factor(one$genotype, levels = genotypes)
  save_plot(plot_correlation_profile(one), paste0("apoe_partner_profile_", cohort_name), 11, 3.2)
}

msbb_lists <- list(
  main = merged_genes(read_pairs("msbb", "main", "decreasing")),
  supplement = merged_genes(read_pairs("msbb", "supplement", "decreasing"))
)
msbb_pair_keys <- list(
  main = pair_key(read_pairs("msbb", "main", "decreasing")$gene1, read_pairs("msbb", "main", "decreasing")$gene2),
  supplement = pair_key(read_pairs("msbb", "supplement", "decreasing")$gene1, read_pairs("msbb", "supplement", "decreasing")$gene2)
)
edge_keys <- pair_key(network$edges$gene1, network$edges$gene2)
membership <- data.frame(
  gene = nodes$gene,
  symbol = nodes$symbol,
  role = nodes$role,
  in_msbb_main = nodes$gene %in% msbb_lists$main,
  in_msbb_supplement = nodes$gene %in% msbb_lists$supplement
)
fwrite(membership, file.path(output_dir, "apoe_network_msbb_membership.csv"))
edge_membership <- data.frame(
  gene1 = network$edges$gene1,
  gene2 = network$edges$gene2,
  edge_in_msbb_main = edge_keys %in% msbb_pair_keys$main,
  edge_in_msbb_supplement = edge_keys %in% msbb_pair_keys$supplement
)
fwrite(edge_membership, file.path(output_dir, "apoe_network_msbb_edge_membership.csv"))

shared_background <- intersect(colnames(prepared$rosmap$expr), colnames(prepared$msbb$expr))
rosmap_list <- intersect(merged_genes(rosmap_decreasing), shared_background)
network_genes <- intersect(nodes$gene, shared_background)
overlap_rows <- list()
for (set_name in names(msbb_lists)) {
  network_overlap <- gene_overlap(network_genes, msbb_lists[[set_name]], shared_background)
  partner_overlap <- gene_overlap(intersect(partners, shared_background), msbb_lists[[set_name]], shared_background)
  overlap_rows[[set_name]] <- rbind(
    cbind(data.frame(msbb_set = set_name, genes = "network"), network_overlap),
    cbind(data.frame(msbb_set = set_name, genes = "first_degree_partners"), partner_overlap)
  )
}
fwrite(do.call(rbind, overlap_rows), file.path(output_dir, "apoe_network_msbb_overlap.csv"))
print(do.call(rbind, overlap_rows)[, c("msbb_set", "genes", "genes_a", "shared", "expected", "odds_ratio", "fisher_p")])

membership_tests <- list()
for (set_name in names(msbb_lists)) {
  in_list <- function(genes) {
    sum(genes %in% msbb_lists[[set_name]])
  }
  baseline <- in_list(rosmap_list) / length(rosmap_list)
  network_test <- stats::binom.test(in_list(network_genes), length(network_genes), baseline, alternative = "greater")
  partner_test <- stats::binom.test(in_list(partners), length(partners), baseline, alternative = "greater")
  membership_tests[[set_name]] <- data.frame(
    msbb_set = set_name,
    network_genes = length(network_genes),
    network_in_msbb = in_list(network_genes),
    partners = length(partners),
    partners_in_msbb = in_list(partners),
    baseline_share = baseline,
    network_p = network_test$p.value,
    partners_p = partner_test$p.value
  )
}
fwrite(do.call(rbind, membership_tests), file.path(output_dir, "apoe_network_msbb_membership_test.csv"))
print(do.call(rbind, membership_tests))

msbb_cors_path <- file.path(output_dir, "msbb_correlations.rds")
if (file.exists(msbb_cors_path)) {
  msbb_cors <- readRDS(msbb_cors_path)
  edge_profile <- pair_profile(msbb_cors, network$edges$gene1, network$edges$gene2)
  fwrite(edge_profile, file.path(output_dir, "apoe_network_edges_in_msbb.csv"))
}

label_genes <- c(apoe_id, partners, new_multi_linked)
network_plot <- plot_network(nodes, network$edges, label_genes, symbols)
save_plot(network_plot, "apoe_network_rosmap", 8, 7)
overlay_plot <- plot_network_overlay(nodes, network$edges, msbb_lists$main, label_genes, symbols)
save_plot(overlay_plot, "apoe_network_msbb_overlay", 8, 7)

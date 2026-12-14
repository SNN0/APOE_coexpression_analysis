Sys.setenv(APOE_OUTPUT_DIR = file.path(tempdir(), "apoe_test_output"))
suppressPackageStartupMessages({
  library(data.table)
})
for (file in list.files("R", pattern = "[.]R$", full.names = TRUE)) {
  source(file)
}

report <- function(name, ok) {
  status <- if (isTRUE(ok)) "OK" else "FAIL"
  cat(sprintf("%-6s %s\n", status, name))
  if (!isTRUE(ok)) {
    failures <<- c(failures, name)
  }
}
failures <- character(0)

exact_pair <- function(n, rho) {
  a <- stats::rnorm(n)
  a <- a - mean(a)
  a <- a / sqrt(sum(a^2))
  u <- stats::rnorm(n)
  u <- u - mean(u)
  u <- u - sum(u * a) * a
  u <- u / sqrt(sum(u^2))
  b <- rho * a + sqrt(1 - rho^2) * u
  cbind(a, b) * sqrt(n - 1)
}

group_sizes <- c(E2E3 = 12, E3E3 = 40, E3E4 = 30)
planted <- list(
  dec_pos = c(0.98, 0.70, 0.30),
  dec_neg = c(-0.98, -0.70, -0.30),
  one_step = c(0.98, 0.60, 0.55),
  sign_cross = c(0.98, 0.30, -0.40),
  inc_pos = c(0.10, 0.45, 0.88),
  inc_neg = c(-0.10, -0.45, -0.88)
)

set.seed(42)
n_noise <- 150
meta <- data.frame(
  specimenID = paste0("s", seq_len(sum(group_sizes))),
  apoe_genotype = factor(rep(genotypes, group_sizes), levels = genotypes)
)
blocks <- list()
for (name in names(planted)) {
  pieces <- lapply(seq_along(genotypes), function(k) {
    exact_pair(group_sizes[[k]], planted[[name]][k])
  })
  pair <- do.call(rbind, pieces)
  colnames(pair) <- paste0(name, c("_a", "_b"))
  blocks[[name]] <- pair
}
noise <- matrix(stats::rnorm(sum(group_sizes) * n_noise), ncol = n_noise)
colnames(noise) <- sprintf("noise%03d", seq_len(n_noise))
expr <- cbind(do.call(cbind, blocks), noise)
rownames(expr) <- meta$specimenID

cors <- compute_correlations(expr, meta)

direct_r <- stats::cor(expr[meta$apoe_genotype == "E2E3", ])
report("correlation matrix equals stats::cor", isTRUE(all.equal(cors$E2E3$r, direct_r)))

planted_r <- lookup_r(cors, "E3E3", "dec_pos_a", "dec_pos_b")
report("planted correlation recovered exactly", abs(planted_r - 0.70) < 1e-10)

test_p <- stats::cor.test(expr[meta$apoe_genotype == "E3E4", "inc_pos_a"], expr[meta$apoe_genotype == "E3E4", "inc_pos_b"])$p.value
raw_upper <- local({
  r <- cors$E3E4$r
  n <- cors$E3E4$n
  t_stat <- r * sqrt((n - 2) / (1 - r^2))
  2 * stats::pt(-abs(t_stat), df = n - 2)
})
raw_p <- raw_upper[match("inc_pos_a", rownames(cors$E3E4$r)), match("inc_pos_b", colnames(cors$E3E4$r))]
report("p value equals cor.test", abs(raw_p - test_p) < 1e-12 * max(1, test_p) + 1e-15)

full_off_diagonal <- raw_upper[row(raw_upper) != col(raw_upper)]
old_style <- stats::p.adjust(full_off_diagonal, method = "BH")
upper_new <- cors$E3E4$p_adj[upper.tri(cors$E3E4$p_adj)]
old_matrix <- matrix(NA_real_, nrow(raw_upper), ncol(raw_upper))
old_matrix[row(raw_upper) != col(raw_upper)] <- old_style
old_upper <- old_matrix[upper.tri(old_matrix)]
report("BH on unique pairs equals BH on the full symmetric matrix", max(abs(old_upper - upper_new)) < 1e-12)

candidates_dec <- find_candidates(cors, "decreasing", 0.70, 0.10)
candidates_inc <- find_candidates(cors, "increasing", 0.70, 0.10)
dec_main <- apply_thresholds(candidates_dec, 0.95, 0.25)
inc_main <- apply_thresholds(candidates_inc, 0.80, 0.25)
names_dec <- sort(unique(sub("_[ab]$", "", c(dec_main$gene1, dec_main$gene2))))
names_inc <- sort(unique(sub("_[ab]$", "", c(inc_main$gene1, inc_main$gene2))))
report("decreasing finds exactly the planted positive and negative pairs", identical(names_dec, c("dec_neg", "dec_pos")))
report("increasing finds exactly the planted positive and negative pairs", identical(names_inc, c("inc_neg", "inc_pos")))
report("decreasing main thresholds: 2 pairs, 1 positive, 1 negative", nrow(dec_main) == 2 && sum(dec_main$sign == "positive") == 1)
report("a single large step is not enough", !("one_step_a" %in% dec_main$gene1) && !("one_step_a" %in% dec_main$gene2))
report("a pair crossing zero is excluded", !any(grepl("sign_cross", c(candidates_dec$gene1, candidates_dec$gene2))))
wide_candidates <- find_candidates(cors, "decreasing", 0.70, 0.04)
loose <- apply_thresholds(wide_candidates, 0.95, 0.04)
report("the one-step pair appears when the step threshold is lowered", any(grepl("one_step", loose$gene1)))
report("the one-step pair stays out at a step of 0.25", !any(grepl("one_step", apply_thresholds(wide_candidates, 0.95, 0.25)$gene1)))
strict <- apply_thresholds(candidates_dec, 0.99, 0.25)
report("stricter thresholds give a subset", nrow(strict) == 0 && nrow(dec_main) <= nrow(candidates_dec))
report("candidate table carries all three genotype correlations", all(c("r_E2E3", "r_E3E3", "r_E3E4", "p_adj_E2E3") %in% names(dec_main)))
report("steps are positive in the pattern direction", all(dec_main$step_1 >= 0.25) && all(dec_main$step_2 >= 0.25))
dec_row <- dec_main[dec_main$sign == "positive"]
report("reported genotype correlations match the planted values", all(abs(c(dec_row$r_E2E3, dec_row$r_E3E3, dec_row$r_E3E4) - c(0.98, 0.70, 0.30)) < 1e-9))

grid <- threshold_grid(candidates_dec, c(0.95, 0.90), c(0.25, 0.20))
report("threshold grid has one row per combination", nrow(grid) == 4)

edges <- data.table(
  gene1 = c("A", "A", "B", "C", "C", "E", "D"),
  gene2 = c("B", "C", "D", "D", "E", "F", "G"),
  sign = "positive"
)
network <- neighborhood(edges, "A", 2)
report("neighborhood reaches degree 2 and no further", setequal(network$nodes$gene, c("A", "B", "C", "D", "E")))
report("neighborhood keeps the edges among reached genes", nrow(network$edges) == 5)
roles <- assign_node_roles(network, "A", lncrna_genes = "E")
report("a gene linked to two first-degree genes is multi-linked", roles$role[roles$gene == "D"] == "multi_linked")
report("a gene linked to one first-degree gene stays second-degree", roles$role[roles$gene == "E"] == "second_degree")
report("degree one genes are first-degree", all(roles$role[roles$gene %in% c("B", "C")] == "first_degree"))
graph <- edges_to_graph(network$edges, roles)
report("igraph conversion keeps nodes and edges", igraph::vcount(graph) == 5 && igraph::ecount(graph) == 5)

background <- sprintf("g%04d", 1:1000)
set_a <- background[1:100]
set_b <- background[91:140]
overlap <- gene_overlap(set_a, set_b, background)
report("overlap counts and expectation", overlap$shared == 10 && abs(overlap$expected - 5) < 1e-12)
report("Fisher greater equals the hypergeometric tail", abs(overlap$fisher_p - overlap$hypergeometric_p) < 1e-10)
report("shared genes restricted to the background", length(shared_genes(c(set_a, "outside"), c(set_b, "outside"), background)) == 10)

pairs_a <- data.table(gene1 = c("a", "b", "c"), gene2 = c("b", "c", "d"), sign = "positive")
pairs_b <- data.table(gene1 = c("b", "x"), gene2 = c("a", "y"), sign = "positive")
pair_result <- pair_overlap(pairs_a, pairs_b, c("a", "b", "c", "d", "x", "y"))
report("pair overlap ignores gene order", pair_result$shared_pairs == 1)

lists <- list(coding = sprintf("g%04d", 1:700), lncrna = sprintf("g%04d", 701:850))
universe <- sprintf("g%04d", 1:1000)
pattern_genes <- c(sprintf("g%04d", 1:100), sprintf("g%04d", 701:760))
tests <- lncrna_tests(pattern_genes, universe, lists)
report("lncRNA test uses the whole universe", all(tests$universe == 1000))
report("lncRNA counts add up", tests$in_class_in_pattern[1] == 60 && tests$in_class_not_in_pattern[1] == 90)
report("biotype classification", identical(classify_biotype(c("g0001", "g0701", "g0900"), lists), c("protein_coding", "lncRNA", "other")))

interval <- fisher_interval(0.5, 30)
report("Fisher interval contains the estimate", interval$lower < 0.5 && interval$upper > 0.5)

build_ok <- function(plot) {
  result <- tryCatch({
    invisible(ggplot2::ggplotGrob(plot))
    TRUE
  }, error = function(e) FALSE)
  result
}
symbol_lookup <- stats::setNames(c("AA", "BB", "CC", "DD", "EE"), c("A", "B", "C", "D", "E"))
report("network plot builds", build_ok(plot_network(roles, network$edges, c("A", "B"), symbol_lookup)))
report("overlay network plot builds", build_ok(plot_network_overlay(roles, network$edges, c("A", "D"), c("A"), symbol_lookup)))
profile <- data.frame(
  partner = rep(c("P1", "P2"), each = 3),
  genotype = factor(rep(genotypes, 2), levels = genotypes),
  r = c(0.9, 0.5, 0.1, -0.9, -0.5, -0.1),
  lower = c(0.8, 0.3, -0.1, -0.95, -0.7, -0.3),
  upper = c(0.95, 0.7, 0.3, -0.8, -0.3, 0.1)
)
report("correlation profile plot builds", build_ok(plot_correlation_profile(profile)))
enrichment_demo <- data.frame(
  Description = c("term one", "term two", "term one", "term two"),
  Pattern = rep(c("Decreasing Pattern", "Increasing Pattern"), each = 2),
  p.adjust = c(1e-5, 1e-3, 1e-4, 1e-2),
  GeneRatioNum = c(0.1, 0.05, 0.2, 0.1),
  Count = c(10, 5, 20, 10)
)
report("enrichment dot plot builds", build_ok(plot_enrichment_dots(enrichment_demo, c("term one", "term two"))))
report("enrichment ratio plot builds", build_ok(plot_enrichment_ratio(enrichment_demo[1:2, ], c("term one", "term two"))))
report("genotype count plot builds", build_ok(plot_genotype_counts(meta, "test")))
report("biotype plot builds", build_ok(plot_biotype_bar(biotype_counts(universe, lists), "test")))
report("venn plot builds", build_ok(plot_venn_two(background[1:100], background[91:140], c("A", "B"))))

toy_counts <- matrix(1:12, nrow = 4, dimnames = list(c("ENSG1.1", "ENSG1.1_PAR_Y", "ENSG2.5", "ENSG3.2"), paste0("s", 1:3)))
cleaned <- use_unversioned_ids(toy_counts)
report("version suffix removal drops duplicated ids", identical(rownames(cleaned), c("ENSG1", "ENSG2", "ENSG3")))
msbb_meta <- data.frame(specimenID = paste0("s", 1:3), apoeGenotype = c(23, 33, 34))
standard <- standardize_meta(msbb_meta, "msbb")
report("MSBB genotype codes map to labels", identical(as.character(standard$apoe_genotype), c("E2E3", "E3E3", "E3E4")))

set.seed(7)
direction_expr <- matrix(stats::rnorm(60 * 6), nrow = 60, dimnames = list(NULL, paste0("g", 1:6)))
direction_genotype <- rep(genotypes, c(10, 30, 20))
manual_r <- vapply(genotypes, function(g) {
  rows <- direction_genotype == g
  stats::cor(direction_expr[rows, 1], direction_expr[rows, 2])
}, numeric(1))
fast_r <- pair_r_by_genotype(direction_expr, direction_genotype, 1, 2)
report("pair correlations by genotype match cor()", isTRUE(all.equal(unname(fast_r[1, ]), unname(manual_r))))
aligned_demo <- rbind(c(E2E3 = 0.9, E3E3 = 0.5, E3E4 = 0.1), c(E2E3 = 0.9, E3E3 = 0.1, E3E4 = 0.5))
report("direction metrics count ordered pairs", identical(unname(direction_metrics(aligned_demo, "decreasing")["monotone"]), 0.5))
report("direction metrics for increasing use the E3E4 anchor", identical(unname(direction_metrics(aligned_demo[2:1, ], "increasing")["same_sign"]), 1))
report("permutation p is never zero", permutation_p(5, c(1, 2, 3)) == 0.25)

set.seed(11)
small_expr <- matrix(stats::rnorm(60 * 8), nrow = 60, dimnames = list(NULL, paste0("g", 1:8)))
small_meta <- data.frame(apoe_genotype = factor(rep(genotypes, c(10, 30, 20)), levels = genotypes))
full_cors <- compute_correlations(small_expr, small_meta)
partial_cors <- compute_correlations(small_expr, small_meta, adjust_genotypes = c("E2E3", "E3E4"))
report("skipping BH for E3E3 leaves the other results unchanged", identical(full_cors$E2E3$p_adj, partial_cors$E2E3$p_adj) && identical(full_cors$E3E3$r, partial_cors$E3E3$r) && is.null(partial_cors$E3E3$p_adj))
full_candidates <- find_candidates(full_cors, "decreasing", 0.1, 0.01, alpha = 1)
partial_candidates <- find_candidates(partial_cors, "decreasing", 0.1, 0.01, alpha = 1)
report("candidates are the same without the E3E3 adjustment", identical(full_candidates[, .(gene1, gene2, r_ref)], partial_candidates[, .(gene1, gene2, r_ref)]))

degree_demo <- data.table::data.table(gene1 = c("a", "a", "b"), gene2 = c("b", "c", "c"))
degree_result <- apoe_degree_summary(degree_demo, gene = "a")
report("apoe degree counts pairs that contain the gene", degree_result$apoe_pairs == 2 && degree_result$max_degree == 2)
report("apoe degree handles an empty pair table", apoe_degree_summary(degree_demo[0], gene = "a")$max_degree == 0)
report("MSBB main set has both directions", identical(set_directions("msbb", "main"), c("decreasing", "increasing")))
report("MSBB supplement set is decreasing only", identical(set_directions("msbb", "supplement"), "decreasing"))
report("MSBB main thresholds match ROSMAP", identical(pattern_thresholds$msbb_main, pattern_thresholds$rosmap_main))
downsample_genotype <- factor(rep(genotypes, c(11, 93, 70)), levels = genotypes)
set.seed(5)
downsample_index <- downsample_samples(downsample_genotype, 11)
report("downsampling gives 11 samples per genotype", identical(as.integer(table(downsample_genotype[downsample_index])), c(11L, 11L, 11L)))
report("downsampling keeps the whole smallest group", all(which(downsample_genotype == "E2E3") %in% downsample_index))
report("downsampling returns unique sorted indices", !anyDuplicated(downsample_index) && !is.unsorted(downsample_index))
report("downsampling to a larger size keeps all samples", length(downsample_samples(downsample_genotype, 1000)) == 174)
report("worker runs start with the real data when asked", identical(worker_runs(21L, 23L, TRUE), c(0L, 21L, 22L, 23L)))
report("worker runs skip the real data otherwise", identical(worker_runs(21L, 23L, FALSE), 21L:23L))
count_demo <- count_patterns(full_cors, 7, 0.95, 0.25)
report("count_patterns returns one row per direction and threshold", nrow(count_demo) == 2 && all(count_demo$run == 7))
spearman_demo <- matrix(c(1, 2, 3, 4, 5, 6, 10, 20, 30, 40, 50, 60), ncol = 2)
report("spearman correlation of a monotone pair is one", abs(group_pair_r(spearman_demo, 1:6, 1, 2, method = "spearman") - 1) < 1e-12)
component_pairs <- data.table::data.table(
  gene1 = c("a", "b", "x"),
  gene2 = c("b", "c", "y"),
  sign = c("positive", "negative", "positive")
)
component_row <- gene_count_row(component_pairs, c("a", "b", "c", "x"))
report("gene count row counts genes and components", component_row$genes == 5 && component_row$components == 2 && component_row$largest_component_genes == 3)
report("gene count row restricts to the shared background", component_row$genes_in_shared_background == 4)
table_values <- c(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12)
table_group <- factor(rep(genotypes, each = 4), levels = genotypes)
continuous_row <- summarize_continuous(table_values, table_group, "demo")
report("table one continuous row has one cell per genotype", all(c("E2E3", "E3E3", "E3E4") %in% names(continuous_row)) && continuous_row$E3E3 == "6.5 (5.8-7.2)")
categorical_rows <- summarize_categorical(rep(c("a", "b"), 6), table_group, "demo")
report("table one categorical rows list every level", nrow(categorical_rows) == 2 && categorical_rows$E2E3[1] == "2 (50%)")
report("table one categorical test is reported once", sum(!is.na(categorical_rows$p_value)) == 1)
overlap_pairs <- data.table::data.table(gene1 = c("g1", "g3"), gene2 = c("g2", "g4"), sign = "positive")
overlap_row <- gene_overlap_row(overlap_pairs, c("g1", "g2", "g9"), paste0("g", 1:20))
report("gene overlap row counts shared genes", overlap_row$shared == 2 && overlap_row$rosmap_genes == 4 && overlap_row$msbb_genes == 3)
report("gene overlap row computes the expected overlap", abs(overlap_row$expected - 4 * 3 / 20) < 1e-12)
empty_row <- gene_overlap_row(overlap_pairs[0], c("g1", "g2"), paste0("g", 1:20))
report("gene overlap row handles an empty pair table", empty_row$rosmap_genes == 0 && empty_row$shared == 0)
fisher_demo <- fisher_z_test(0.8, 50, 0.4, 50)
report("fisher z matches the hand calculation", abs(fisher_demo$z - 3.272) < 0.01 && abs(fisher_demo$p - 0.00107) < 1e-4)
report("fisher z is zero for equal correlations", fisher_z_test(0.5, 30, 0.5, 30)$z == 0)
report("fisher z changes sign when the groups are swapped", fisher_z_test(0.4, 50, 0.8, 50)$z < 0)
report("fisher z has less power with fewer samples", fisher_z_test(0.9, 11, 0.5, 70)$p > fisher_z_test(0.9, 70, 0.5, 70)$p)
demo_pairs <- data.table::data.table(
  gene1 = c("a", "b"),
  gene2 = c("c", "d"),
  sign = "positive",
  r_E2E3 = c(0.97, 0.96),
  r_E3E3 = c(0.60, 0.70),
  r_E3E4 = c(0.30, 0.40)
)
demo_tested <- test_pair_differences(demo_pairs, "decreasing", list(E2E3 = 11, E3E3 = 93, E3E4 = 70))
report("decreasing comparisons are anchored at E2E3", all(demo_tested$z_ref_vs_target > 0) && all(demo_tested$z_ref_vs_mid > 0))
increasing_pairs <- data.table::copy(demo_pairs)
increasing_pairs$r_E2E3 <- demo_pairs$r_E3E4
increasing_pairs$r_E3E4 <- demo_pairs$r_E2E3
increasing_tested <- test_pair_differences(increasing_pairs, "increasing", list(E2E3 = 11, E3E3 = 93, E3E4 = 70))
report("increasing comparisons are anchored at E3E4", all(increasing_tested$z_ref_vs_target > 0))

if (requireNamespace("DESeq2", quietly = TRUE)) {
  set.seed(7)
  counts <- matrix(stats::rpois(60 * 12, lambda = 50), nrow = 60)
  rownames(counts) <- paste0("g", 1:60)
  colnames(counts) <- paste0("s", 1:12)
  vst_meta <- data.frame(specimenID = colnames(counts), row.names = colnames(counts))
  transformed <- vst_expression(counts, vst_meta)
  report("VST returns samples by genes", identical(dim(transformed), c(12L, 60L)))
} else {
  cat("SKIP   VST test (DESeq2 not installed here)\n")
}

if (length(failures) > 0) {
  stop("Failed tests: ", paste(failures, collapse = "; "))
}
cat("\nAll tests passed\n")

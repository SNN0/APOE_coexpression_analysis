role_colors <- c(
  seed = "#d62728",
  first_degree = "#f4a6c8",
  multi_linked = "#ffd92f",
  second_degree = "#bdbdbd",
  gene = "#bdbdbd",
  lncrna = "#4daf4a",
  ad_gene = "#ff7f0e"
)

genotype_colors <- c(E2E3 = "#1f77b4", E3E3 = "#ff7f0e", E3E4 = "#2ca02c")

fisher_interval <- function(r, n, level = 0.95) {
  z <- atanh(r)
  margin <- stats::qnorm(1 - (1 - level) / 2) / sqrt(n - 3)
  data.frame(lower = tanh(z - margin), upper = tanh(z + margin))
}

plot_genotype_counts <- function(meta, title) {
  counts <- genotype_table(meta)
  ggplot2::ggplot(counts, ggplot2::aes(x = genotype, y = n, fill = genotype)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = n), vjust = -0.4) +
    ggplot2::scale_fill_manual(values = genotype_colors, guide = "none") +
    ggplot2::labs(x = NULL, y = "Samples", title = title) +
    ggplot2::theme_bw()
}

plot_biotype_bar <- function(counts, title) {
  ggplot2::ggplot(counts, ggplot2::aes(x = biotype, y = n, fill = biotype)) +
    ggplot2::geom_col(width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = paste0(n, " (", percent, "%)")), vjust = -0.4, size = 3) +
    ggplot2::scale_fill_brewer(palette = "Set2", guide = "none") +
    ggplot2::labs(x = NULL, y = "Genes", title = title) +
    ggplot2::theme_bw()
}

plot_venn_two <- function(set_a, set_b, labels) {
  only_a <- length(setdiff(set_a, set_b))
  only_b <- length(setdiff(set_b, set_a))
  both <- length(intersect(set_a, set_b))
  circle_points <- function(center_x) {
    angle <- seq(0, 2 * pi, length.out = 300)
    data.frame(x = center_x + cos(angle), y = sin(angle))
  }
  count_text <- function(value) format(value, big.mark = ",")
  header_a <- paste0(labels[1], "\n(n = ", count_text(length(set_a)), ")")
  header_b <- paste0(labels[2], "\n(n = ", count_text(length(set_b)), ")")
  ggplot2::ggplot() +
    ggplot2::geom_polygon(data = circle_points(-0.6), ggplot2::aes(x, y), fill = "#6baed6", alpha = 0.55, colour = "black") +
    ggplot2::geom_polygon(data = circle_points(0.6), ggplot2::aes(x, y), fill = "#fd8d3c", alpha = 0.45, colour = "black") +
    ggplot2::annotate("text", x = -1.05, y = 0, label = count_text(only_a), size = 5) +
    ggplot2::annotate("text", x = 0, y = 0, label = count_text(both), size = 5, fontface = "bold") +
    ggplot2::annotate("text", x = 1.05, y = 0, label = count_text(only_b), size = 5) +
    ggplot2::annotate("text", x = -0.6, y = 1.3, label = header_a, size = 4) +
    ggplot2::annotate("text", x = 0.6, y = 1.3, label = header_b, size = 4) +
    ggplot2::coord_fixed(xlim = c(-1.9, 1.9), ylim = c(-1.1, 1.8)) +
    ggplot2::theme_void()
}

plot_enrichment_dots <- function(results, term_order, patterns = c("Decreasing Pattern", "Increasing Pattern")) {
  data <- results[results$Description %in% term_order, ]
  data$neg_log10_adj_p <- -log10(data$p.adjust)
  data$significant <- factor(data$p.adjust < 0.05, levels = c(TRUE, FALSE), labels = c("yes", "no"))
  data$Description <- factor(data$Description, levels = rev(term_order))
  data$Pattern <- factor(data$Pattern, levels = patterns)
  ggplot2::ggplot(data, ggplot2::aes(x = Pattern, y = Description)) +
    ggplot2::geom_point(ggplot2::aes(size = neg_log10_adj_p, fill = significant), shape = 21, colour = "firebrick", stroke = 1) +
    ggplot2::facet_grid(. ~ Pattern, scales = "free_x", space = "free_x", labeller = ggplot2::label_wrap_gen(width = 10)) +
    ggplot2::scale_size_continuous(name = "-log10 (adj.pvalue)", range = c(3, 8)) +
    ggplot2::scale_fill_manual(values = c(yes = "firebrick", no = "white"), name = "adj.pvalue < 0.05") +
    ggplot2::guides(fill = ggplot2::guide_legend(override.aes = list(size = 4, colour = "firebrick", stroke = 1))) +
    ggplot2::labs(x = NULL, y = NULL) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "lightgrey", colour = "black"),
      strip.text = ggplot2::element_text(face = "bold", size = 9),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.spacing = ggplot2::unit(1, "lines")
    )
}

plot_enrichment_ratio <- function(results, term_order) {
  data <- results[results$Description %in% term_order, ]
  data$Description <- factor(data$Description, levels = rev(term_order))
  ggplot2::ggplot(data, ggplot2::aes(x = GeneRatioNum, y = Description, color = p.adjust, size = Count)) +
    ggplot2::geom_point() +
    ggplot2::scale_color_gradient(low = "red", high = "blue") +
    ggplot2::labs(x = "Gene ratio", y = NULL, color = "p.adjust", size = "Count") +
    ggplot2::theme_bw()
}

plot_network <- function(nodes, edges, label_genes = NULL, symbols = NULL) {
  if (!("is_lncrna" %in% names(nodes))) {
    nodes$is_lncrna <- FALSE
  }
  nodes$color_group <- ifelse(nodes$is_lncrna & nodes$role != "seed", "lncrna", nodes$role)
  graph <- edges_to_graph(edges, nodes)
  set.seed(1)
  layout <- ggraph::create_layout(graph, layout = "fr")
  layout$label <- ifelse(layout$name %in% label_genes, symbols[match(layout$name, names(symbols))], NA)
  ggraph::ggraph(layout) +
    ggraph::geom_edge_link(ggplot2::aes(colour = sign), alpha = 0.6) +
    ggraph::geom_node_point(ggplot2::aes(fill = color_group), shape = 21, size = 4) +
    ggraph::geom_node_text(ggplot2::aes(label = label), repel = TRUE, size = 3, na.rm = TRUE, box.padding = 0.6, point.padding = 0.6, max.overlaps = Inf) +
    ggplot2::scale_fill_manual(values = role_colors, name = "Node") +
    ggraph::scale_edge_colour_manual(values = c(positive = "#08519c", negative = "#a50f15"), name = "Correlation") +
    ggplot2::theme_void()
}

plot_correlation_profile <- function(profile) {
  ggplot2::ggplot(profile, ggplot2::aes(x = genotype, y = r, colour = genotype, group = partner)) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey60", linetype = "dashed") +
    ggplot2::geom_line(colour = "grey50") +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = lower, ymax = upper)) +
    ggplot2::facet_wrap(~ partner, nrow = 1) +
    ggplot2::scale_colour_manual(values = genotype_colors, guide = "none") +
    ggplot2::labs(x = NULL, y = "Pearson r with APOE (95% CI)") +
    ggplot2::theme_bw()
}

save_plot <- function(plot, name, width, height) {
  ggplot2::ggsave(file.path(output_dir, paste0(name, ".png")), plot, width = width, height = height, dpi = 300)
  ggplot2::ggsave(file.path(output_dir, paste0(name, ".svg")), plot, width = width, height = height)
}

plot_network_overlay <- function(nodes, edges, member_genes, label_genes = NULL, symbols = NULL) {
  nodes$membership <- ifelse(nodes$gene %in% member_genes, "in MSBB list", "ROSMAP only")
  graph <- edges_to_graph(edges, nodes)
  set.seed(1)
  layout <- ggraph::create_layout(graph, layout = "fr")
  layout$label <- ifelse(layout$name %in% label_genes, symbols[match(layout$name, names(symbols))], NA)
  ggraph::ggraph(layout) +
    ggraph::geom_edge_link(colour = "grey70", alpha = 0.7) +
    ggraph::geom_node_point(ggplot2::aes(fill = membership), shape = 21, size = 4) +
    ggraph::geom_node_text(ggplot2::aes(label = label), repel = TRUE, size = 3, na.rm = TRUE, box.padding = 0.6, point.padding = 0.6, max.overlaps = Inf) +
    ggplot2::scale_fill_manual(values = c("in MSBB list" = "#ff7f0e", "ROSMAP only" = "#d9d9d9"), name = NULL) +
    ggplot2::theme_void()
}

plot_direction_null <- function(null_table, observed_table) {
  ggplot2::ggplot(null_table, ggplot2::aes(x = value)) +
    ggplot2::geom_histogram(bins = 40, fill = "grey70", colour = "white") +
    ggplot2::geom_vline(data = observed_table, ggplot2::aes(xintercept = observed), colour = "firebrick", linewidth = 1) +
    ggplot2::facet_wrap(~ direction, scales = "free") +
    ggplot2::labs(x = "Fraction of ROSMAP pairs with the expected ordered change in MSBB", y = "Permutations") +
    ggplot2::theme_bw()
}

plot_permutation_counts <- function(null_table, observed_table) {
  ggplot2::ggplot(null_table, ggplot2::aes(x = direction, y = pairs)) +
    ggplot2::geom_jitter(width = 0.15, height = 0, colour = "grey40", alpha = 0.8) +
    ggplot2::geom_point(data = observed_table, colour = "firebrick", size = 4, shape = 18) +
    ggplot2::scale_y_log10() +
    ggplot2::labs(x = NULL, y = "Pairs passing the pattern rule (log10)") +
    ggplot2::theme_bw()
}

plot_downsample_counts <- function(rows) {
  ggplot2::ggplot(rows, ggplot2::aes(x = direction, y = pairs + 1)) +
    ggplot2::geom_jitter(width = 0.15, height = 0, colour = "grey40", alpha = 0.8) +
    ggplot2::stat_summary(fun = stats::median, geom = "point", colour = "firebrick", size = 4, shape = 18) +
    ggplot2::scale_y_log10() +
    ggplot2::facet_wrap(~ threshold) +
    ggplot2::labs(x = NULL, y = "Pairs passing the pattern rule, plus 1 (log10)") +
    ggplot2::theme_bw()
}

plot_spearman_change <- function(rows) {
  ggplot2::ggplot(rows, ggplot2::aes(x = change, fill = method)) +
    ggplot2::geom_histogram(position = "identity", alpha = 0.55, bins = 50) +
    ggplot2::facet_wrap(~ direction, scales = "free_y") +
    ggplot2::scale_fill_manual(values = c(pearson = "grey40", spearman = "firebrick")) +
    ggplot2::labs(x = "Correlation in the anchor group minus correlation in the opposite group", y = "Gene pairs", fill = NULL) +
    ggplot2::theme_bw()
}

plot_gene_permutation <- function(null_rows, observed_rows) {
  ggplot2::ggplot(null_rows, ggplot2::aes(x = set, y = ratio)) +
    ggplot2::geom_jitter(width = 0.15, height = 0, colour = "grey40", alpha = 0.8) +
    ggplot2::geom_point(data = observed_rows, colour = "firebrick", size = 4, shape = 18) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", colour = "grey60") +
    ggplot2::labs(x = NULL, y = "Genes shared with MSBB / expected by chance") +
    ggplot2::theme_bw()
}

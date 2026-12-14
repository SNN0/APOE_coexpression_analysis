gene_count_row <- function(pairs, background) {
  genes <- merged_genes(pairs)
  graph <- igraph::graph_from_data_frame(data.frame(from = pairs$gene1, to = pairs$gene2), directed = FALSE)
  components <- igraph::components(graph)
  data.frame(
    pairs = nrow(pairs),
    positive_pairs = sum(pairs$sign == "positive"),
    negative_pairs = sum(pairs$sign == "negative"),
    genes = length(genes),
    genes_in_shared_background = length(intersect(genes, background)),
    components = components$no,
    largest_component_genes = max(components$csize)
  )
}

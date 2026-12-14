neighborhood <- function(edges, seed, degree) {
  seen <- seed
  frontier <- seed
  node_degree <- stats::setNames(0L, seed)
  for (d in seq_len(degree)) {
    touched <- edges[edges$gene1 %in% frontier | edges$gene2 %in% frontier, ]
    reached <- unique(c(touched$gene1, touched$gene2))
    frontier <- setdiff(reached, seen)
    if (length(frontier) == 0) {
      break
    }
    node_degree <- c(node_degree, stats::setNames(rep(as.integer(d), length(frontier)), frontier))
    seen <- union(seen, frontier)
  }
  induced <- edges[edges$gene1 %in% seen & edges$gene2 %in% seen, ]
  nodes <- data.frame(
    gene = names(node_degree),
    degree = as.integer(node_degree),
    row.names = NULL
  )
  list(nodes = nodes, edges = induced)
}

count_first_degree_links <- function(edges, genes, first_degree) {
  counts <- vapply(genes, function(gene) {
    linked <- edges$gene2[edges$gene1 == gene]
    linked <- c(linked, edges$gene1[edges$gene2 == gene])
    length(intersect(unique(linked), first_degree))
  }, integer(1))
  stats::setNames(counts, genes)
}

assign_node_roles <- function(network, seed, lncrna_genes = character(0)) {
  nodes <- network$nodes
  first_degree <- nodes$gene[nodes$degree == 1]
  second_degree <- nodes$gene[nodes$degree == 2]
  links <- count_first_degree_links(network$edges, second_degree, first_degree)
  nodes$first_degree_links <- 0L
  nodes$first_degree_links[match(names(links), nodes$gene)] <- as.integer(links)
  nodes$role <- "second_degree"
  nodes$role[nodes$degree == 0] <- "seed"
  nodes$role[nodes$degree == 1] <- "first_degree"
  nodes$role[nodes$degree == 2 & nodes$first_degree_links >= 2] <- "multi_linked"
  nodes$is_lncrna <- nodes$gene %in% lncrna_genes
  nodes
}

edges_to_graph <- function(edges, nodes = NULL) {
  graph <- igraph::graph_from_data_frame(
    d = as.data.frame(edges),
    directed = FALSE,
    vertices = nodes
  )
  graph
}

neighbors_of_set <- function(edges, seeds) {
  touched <- edges[edges$gene1 %in% seeds | edges$gene2 %in% seeds, ]
  genes <- union(seeds, unique(c(touched$gene1, touched$gene2)))
  induced <- edges[edges$gene1 %in% genes & edges$gene2 %in% genes, ]
  list(genes = genes, edges = induced)
}

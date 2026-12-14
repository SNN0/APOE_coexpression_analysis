ensembl_to_entrez <- function(genes) {
  mapped <- suppressMessages(AnnotationDbi::select(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = genes,
    keytype = "ENSEMBL",
    columns = "ENTREZID"
  ))
  unique(stats::na.omit(mapped$ENTREZID))
}

go_enrichment <- function(genes, ontology, universe = NULL) {
  arguments <- list(
    gene = genes,
    OrgDb = org.Hs.eg.db::org.Hs.eg.db,
    keyType = "ENSEMBL",
    ont = ontology,
    pvalueCutoff = 0.05,
    pAdjustMethod = "BH",
    qvalueCutoff = 0.2,
    minGSSize = 10,
    maxGSSize = 500,
    readable = TRUE,
    pool = FALSE
  )
  if (!is.null(universe)) {
    arguments$universe <- universe
  }
  do.call(clusterProfiler::enrichGO, arguments)
}

kegg_enrichment <- function(genes, universe = NULL) {
  arguments <- list(gene = ensembl_to_entrez(genes), pvalueCutoff = 0.05)
  if (!is.null(universe)) {
    arguments$universe <- ensembl_to_entrez(universe)
  }
  result <- do.call(clusterProfiler::enrichKEGG, arguments)
  if (is.null(result)) {
    return(NULL)
  }
  DOSE::setReadable(result, org.Hs.eg.db::org.Hs.eg.db, keyType = "ENTREZID")
}

result_table <- function(result, category) {
  if (is.null(result)) {
    return(NULL)
  }
  table <- as.data.frame(result@result)
  table$Category <- category
  table
}

run_enrichment <- function(genes, universe = NULL) {
  genes <- unique(stats::na.omit(genes))
  tables <- list(
    result_table(go_enrichment(genes, "BP", universe), "BP"),
    result_table(go_enrichment(genes, "CC", universe), "CC"),
    result_table(go_enrichment(genes, "MF", universe), "MF"),
    result_table(kegg_enrichment(genes, universe), "KEGG")
  )
  tables <- Filter(Negate(is.null), tables)
  if (length(tables) == 0) {
    return(data.frame(Category = character(), Description = character(), p.adjust = numeric(), stringsAsFactors = FALSE))
  }
  columns <- names(tables[[1]])
  tables <- lapply(tables, function(x) x[, columns])
  combined <- do.call(rbind, tables)
  ratio_parts <- strsplit(combined$GeneRatio, "/")
  combined$GeneRatioNum <- vapply(ratio_parts, function(z) as.numeric(z[1]) / as.numeric(z[2]), numeric(1))
  combined <- combined[order(combined$Category, combined$p.adjust), ]
  rownames(combined) <- NULL
  combined
}

significant_terms <- function(table, alpha = 0.05, column = "p.adjust") {
  table[table[[column]] < alpha, ]
}

term_counts <- function(table, alpha = 0.05) {
  kept <- significant_terms(table, alpha)
  counts <- table(factor(kept$Category, levels = c("BP", "CC", "MF", "KEGG")))
  as.data.frame(counts, stringsAsFactors = FALSE)
}

top_terms <- function(table, per_category = 5, alpha = 0.05, column = "p.adjust") {
  kept <- significant_terms(table, alpha, column)
  pieces <- split(kept, kept$Category)
  pieces <- lapply(pieces, function(x) head(x[order(x[[column]]), ], per_category))
  do.call(rbind, pieces)
}

term_gene_table <- function(table, terms = NULL, symbols = NULL) {
  if (!is.null(terms)) {
    table <- table[table$Description %in% terms, ]
  }
  if (nrow(table) == 0) {
    return(data.frame(term = character(), category = character(), p_adjust = numeric(), gene = character()))
  }
  rows <- lapply(seq_len(nrow(table)), function(i) {
    genes <- strsplit(table$geneID[i], "/")[[1]]
    data.frame(
      term = table$Description[i],
      category = table$Category[i],
      p_adjust = table$p.adjust[i],
      gene = genes,
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

sankey_input <- function(table, terms) {
  selected <- table[table$Description %in% terms, ]
  data.frame(
    Term = selected$Description,
    Category = selected$Category,
    Count = selected$Count,
    pvalue = selected$pvalue,
    p.adjust = selected$p.adjust,
    Genes = gsub("/", ",", selected$geneID),
    stringsAsFactors = FALSE
  )
}

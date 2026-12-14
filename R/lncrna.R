load_biotype_lists <- function(coding_path, lncrna_path) {
  coding <- utils::read.delim(coding_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  lncrna <- utils::read.delim(lncrna_path, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  hgnc <- rbind(coding[, c("ensembl_gene_id", "symbol")], lncrna[, c("ensembl_gene_id", "symbol")])
  hgnc <- hgnc[!is.na(hgnc$ensembl_gene_id) & hgnc$ensembl_gene_id != "", ]
  hgnc <- hgnc[!duplicated(hgnc$ensembl_gene_id), ]
  list(
    coding = unique(coding$ensembl_gene_id),
    lncrna = unique(lncrna$ensembl_gene_id),
    symbols = stats::setNames(hgnc$symbol, hgnc$ensembl_gene_id)
  )
}

classify_biotype <- function(genes, lists) {
  biotype <- rep("other", length(genes))
  biotype[genes %in% lists$coding] <- "protein_coding"
  biotype[genes %in% lists$lncrna] <- "lncRNA"
  biotype
}

biotype_counts <- function(genes, lists) {
  biotype <- classify_biotype(genes, lists)
  counts <- table(factor(biotype, levels = c("protein_coding", "lncRNA", "other")))
  data.frame(
    biotype = names(counts),
    n = as.integer(counts),
    percent = round(100 * as.integer(counts) / length(genes), 1)
  )
}

fisher_in_pattern <- function(pattern_genes, universe, in_class) {
  pattern_genes <- intersect(pattern_genes, universe)
  other_genes <- setdiff(universe, pattern_genes)
  table_2x2 <- matrix(
    c(
      sum(pattern_genes %in% in_class),
      sum(other_genes %in% in_class),
      sum(!(pattern_genes %in% in_class)),
      sum(!(other_genes %in% in_class))
    ),
    nrow = 2,
    dimnames = list(c("in_pattern", "not_in_pattern"), c("in_class", "other"))
  )
  test <- stats::fisher.test(table_2x2)
  data.frame(
    pattern_genes = length(pattern_genes),
    universe = length(universe),
    in_class_in_pattern = table_2x2[1, 1],
    in_class_not_in_pattern = table_2x2[2, 1],
    odds_ratio = unname(test$estimate),
    p_value = test$p.value
  )
}

lncrna_tests <- function(pattern_genes, universe, lists) {
  lnc <- fisher_in_pattern(pattern_genes, universe, lists$lncrna)
  lnc$test <- "lncRNA versus all other genes"
  non_coding <- setdiff(universe, lists$coding)
  noncoding <- fisher_in_pattern(pattern_genes, universe, non_coding)
  noncoding$test <- "non-coding versus protein-coding"
  rbind(lnc, noncoding)
}

lncrna_partners <- function(edges, lncrna_genes, ad_genes) {
  involved <- edges[edges$gene1 %in% lncrna_genes | edges$gene2 %in% lncrna_genes, ]
  lnc <- ifelse(involved$gene1 %in% lncrna_genes, involved$gene1, involved$gene2)
  partner <- ifelse(involved$gene1 %in% lncrna_genes, involved$gene2, involved$gene1)
  out <- data.frame(
    lncrna = lnc,
    partner = partner,
    partner_is_ad_gene = partner %in% ad_genes,
    stringsAsFactors = FALSE
  )
  keep_columns <- intersect(c("sign", "direction", "r_E2E3", "r_E3E3", "r_E3E4"), names(involved))
  cbind(out, as.data.frame(involved)[, keep_columns, drop = FALSE])
}

add_symbols <- function(genes, fallback = NULL) {
  symbols <- AnnotationDbi::mapIds(
    org.Hs.eg.db::org.Hs.eg.db,
    keys = genes,
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  symbols <- unname(symbols)
  if (!is.null(fallback)) {
    missing <- is.na(symbols)
    symbols[missing] <- unname(fallback[genes[missing]])
  }
  symbols
}

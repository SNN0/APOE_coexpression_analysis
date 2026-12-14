vst_expression <- function(counts, meta) {
  storage.mode(counts) <- "integer"
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = counts,
    colData = meta,
    design = ~ 1
  )
  dds <- DESeq2::DESeq(dds)
  if (nrow(dds) < 1000) {
    vst_object <- DESeq2::varianceStabilizingTransformation(dds)
  } else {
    vst_object <- DESeq2::vst(dds)
  }
  t(SummarizedExperiment::assay(vst_object))
}

split_by_genotype <- function(expr, meta) {
  groups <- lapply(genotypes, function(g) {
    expr[meta$apoe_genotype == g, , drop = FALSE]
  })
  names(groups) <- genotypes
  groups
}

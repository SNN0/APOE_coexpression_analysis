source("load_modules.R")

load_table <- function(list_name) {
  fread(file.path(output_dir, paste0("enrichment_", list_name, ".csv")))
}

decreasing_terms <- c(
  "Alzheimer disease", "Endocytosis", "sphingomyelin biosynthetic process", "vesicle organization",
  "neuron to neuron synapse", "asymmetric synapse", "postsynaptic density", "Ubiquitin mediated proteolysis",
  "protein polyubiquitination", "dendrite development", "transport along microtubule", "macroautophagy",
  "GTPase activity"
)
increasing_terms <- c(
  "Alzheimer disease", "Oxidative phosphorylation", "respiratory chain complex",
  "purine nucleoside triphosphate biosynthetic process", "ATP biosynthetic process",
  "NADH dehydrogenase (ubiquinone) activity", "proton motive force-driven mitochondrial ATP synthesis",
  "mitochondrial protein-containing complex", "mitochondrial ATP synthesis coupled electron transport"
)
shared_terms <- c(
  "Alzheimer disease", "Amyotrophic lateral sclerosis", "macroautophagy", "vesicle organization",
  "microtubule organizing center organization", "sphingomyelin biosynthetic process",
  "protein polyubiquitination", "regulation of postsynapse organization",
  "phospholipid biosynthetic process", "calcium ion transport"
)
term_order <- unique(c(
  "Alzheimer disease", "sphingomyelin biosynthetic process", "vesicle organization", "neuron to neuron synapse",
  "asymmetric synapse", "postsynaptic density", "Endocytosis", "Ubiquitin mediated proteolysis",
  "protein polyubiquitination", "dendrite development", "transport along microtubule", "macroautophagy",
  "GTPase activity", "Oxidative phosphorylation", "respiratory chain complex",
  "purine nucleoside triphosphate biosynthetic process", "ATP biosynthetic process",
  "NADH dehydrogenase (ubiquinone) activity", "proton motive force-driven mitochondrial ATP synthesis",
  "mitochondrial protein-containing complex", "mitochondrial ATP synthesis coupled electron transport"
))

decreasing <- load_table("rosmap_decreasing")
increasing <- load_table("rosmap_increasing")
decreasing <- decreasing[Description %in% decreasing_terms]
increasing <- increasing[Description %in% increasing_terms]
decreasing[, Pattern := "Decreasing Pattern"]
increasing[, Pattern := "Increasing Pattern"]
combined <- rbind(decreasing, increasing)
fwrite(combined[, .(Pattern, Category, Description, Count, GeneRatio, pvalue, p.adjust)], file.path(output_dir, "fig2b_terms.csv"))
save_plot(plot_enrichment_dots(combined, term_order), "fig2b_rosmap_enrichment", 9, 6.5)

for (set_name in c("main", "supplement")) {
  shared <- load_table(paste0("shared_", set_name, "_decreasing"))
  shared_selected <- shared[Description %in% shared_terms]
  shared_selected[, Pattern := "Decreasing Pattern"]
  fwrite(shared_selected[, .(Category, Description, Count, GeneRatio, pvalue, p.adjust)], file.path(output_dir, paste0("fig5c_terms_", set_name, ".csv")))
  if (nrow(shared_selected) > 0) {
    save_plot(plot_enrichment_dots(shared_selected, shared_terms, "Decreasing Pattern"), paste0("fig5c_shared_enrichment_", set_name), 6, 4.5)
  }
  top <- top_terms(shared, per_category = 4)
  top$Pattern <- "Decreasing Pattern"
  fwrite(top[, c("Category", "Description", "Count", "GeneRatio", "p.adjust")], file.path(output_dir, paste0("fig5c_top_terms_", set_name, ".csv")))
  if (nrow(top) > 0) {
    save_plot(plot_enrichment_ratio(top, rev(top$Description)), paste0("fig5c_shared_top_terms_", set_name), 7, 5)
  }
}

manuscript_terms <- "neurodegeneration|sphingolipid|neuron projection|mitochondrial membrane|ubiquitin-like protein transferase|asymmetric synapse|polyubiquitination"
network_table <- as.data.frame(load_table("apoe_network"))
message("APOE network: ", sum(network_table$p.adjust < 0.05), " terms with p.adjust < 0.05, ", sum(network_table$pvalue < 0.05), " with nominal p < 0.05")
nominal <- top_terms(network_table, per_category = 5, alpha = 0.05, column = "pvalue")
fwrite(sankey_input(network_table, nominal$Description), file.path(output_dir, "sankey_srplot_input_nominal_top_terms.csv"))
figure_rows <- network_table[grepl(manuscript_terms, network_table$Description, ignore.case = TRUE), ]
figure_rows <- figure_rows[order(figure_rows$pvalue), ]
fwrite(sankey_input(figure_rows, figure_rows$Description), file.path(output_dir, "sankey_srplot_input_figure3c_terms.csv"))
long <- term_gene_table(network_table[network_table$pvalue < 0.05, ])
fwrite(long, file.path(output_dir, "apoe_network_term_gene_long_nominal.csv"))

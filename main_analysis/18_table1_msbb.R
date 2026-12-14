source("load_modules.R")

cohort <- load_cohort(cohort_files[["msbb"]], "msbb")
meta <- cohort$meta
individual <- utils::read.csv(file.path(data_dir, "MSBB_individual_metadata_v10.csv"))
meta$plaqueMean <- individual$plaqueMean[match(meta$individualID, individual$individualID)]
group <- factor(as.character(meta$apoe_genotype), levels = genotypes)

sizes <- data.frame(variable = "Samples", level = "n", t(as.integer(table(group))), missing = "", p_value = NA_real_, test = "", check.names = FALSE)
names(sizes)[3:5] <- genotypes
rows <- list(
  sizes,
  summarize_continuous(meta$ageDeath, group, "Age at death"),
  summarize_categorical(meta$sex, group, "Sex"),
  summarize_categorical(meta$race, group, "Race"),
  summarize_continuous(meta$pmi, group, "Post-mortem interval (min)"),
  summarize_continuous(meta$Braak, group, "Braak stage"),
  summarize_categorical(meta$CERAD, group, "CERAD score (MSBB coding)"),
  summarize_continuous(meta$CDR, group, "Clinical Dementia Rating"),
  summarize_continuous(meta$plaqueMean, group, "Mean plaque density")
)
table_one <- do.call(rbind, rows)
fwrite(table_one, file.path(output_dir, "table1_msbb.csv"))
print(table_one, row.names = FALSE)

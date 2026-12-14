# Builds data/ROSMAP_data_cerad1.rds.
# Inputs (not distributed, controlled access):
#   - count_data.csv: gene-level read counts of the ROSMAP DLPFC RNA-seq samples, generated from the
#     Synapse raw reads as described in Luleci et al. 2024 and Duz et al. 2024
#     (columns: Ensembl ID, gene symbol, two annotation columns, then one column per specimenID)
#   - ROSMAP_biospecimen_metadata.csv (syn21323366)
#   - ROSMAP_clinical.csv (syn3191087)
# Output: list(counts, meta_data); counts are raw counts after edgeR filterByExpr.

suppressPackageStartupMessages({
  library(dplyr)
  library(edgeR)
})

count_file <- Sys.getenv("ROSMAP_COUNTS", unset = "raw/rosmap/count_data.csv")
biospecimen_file <- Sys.getenv("ROSMAP_BIOSPECIMEN", unset = "raw/rosmap/ROSMAP_biospecimen_metadata.csv")
clinical_file <- Sys.getenv("ROSMAP_CLINICAL", unset = "raw/rosmap/ROSMAP_clinical.csv")
output_file <- Sys.getenv("ROSMAP_OUTPUT", unset = "data/ROSMAP_data_cerad1.rds")

count_data_raw <- read.csv(count_file, stringsAsFactors = FALSE, check.names = FALSE)
count_data_raw <- count_data_raw[, -1]
specimen_ids <- colnames(count_data_raw)[5:ncol(count_data_raw)]

biospecimen <- read.csv(biospecimen_file, stringsAsFactors = FALSE)
biospecimen <- biospecimen[, 1:2]
biospecimen <- biospecimen %>% distinct(specimenID, .keep_all = TRUE)
biospecimen <- biospecimen[biospecimen$specimenID %in% specimen_ids, , drop = FALSE]

clinical <- read.csv(clinical_file, stringsAsFactors = FALSE)
clinical_columns <- c("projid", "msex", "apoe_genotype", "age_death", "pmi", "ceradsc", "individualID")
clinical <- clinical[, clinical_columns]

meta_data <- clinical[clinical$individualID %in% biospecimen$individualID, , drop = FALSE]
meta_data <- merge(meta_data, biospecimen, by = "individualID", all.x = TRUE)

# ROSMAP ceradsc coding: 1 definite, 2 probable, 3 possible, 4 no AD
meta_data <- meta_data %>%
  mutate(status = case_when(
    ceradsc %in% c(1, 2) ~ "AD",
    ceradsc %in% c(3, 4) ~ "Control",
    TRUE ~ NA_character_
  ))

apoe_labels <- c("23" = "E2E3", "33" = "E3E3", "34" = "E3E4", "22" = "E2E2", "24" = "E2E4", "44" = "E4E4")
sex_labels <- c("0" = "Female", "1" = "Male")
meta_data$apoe_genotype <- unname(apoe_labels[as.character(meta_data$apoe_genotype)])
meta_data$msex <- unname(sex_labels[as.character(meta_data$msex)])

meta_data <- meta_data[order(meta_data$specimenID), ]
meta_data <- na.omit(meta_data)

# Specimen excluded before filtering
count_data_raw <- count_data_raw[, colnames(count_data_raw) != "764_130520"]

counts <- as.matrix(count_data_raw[, meta_data$specimenID])
storage.mode(counts) <- "integer"
rownames(counts) <- count_data_raw[, 1]

# Low-expression filter over all AD and control samples, grouped by status
keep <- filterByExpr(DGEList(counts = counts, group = meta_data$status), group = meta_data$status)
counts_filtered <- count_data_raw[keep, ]
rownames(counts_filtered) <- counts_filtered[, 1]
counts_filtered <- counts_filtered[, meta_data$specimenID]

# Specimen excluded from the final set
meta_data <- meta_data[meta_data$specimenID != "380_120503", ]

meta_data <- meta_data %>%
  filter(ceradsc == 1, apoe_genotype %in% c("E2E3", "E3E3", "E3E4")) %>%
  mutate(apoe_genotype = factor(apoe_genotype, levels = c("E2E3", "E3E3", "E3E4")))
rownames(meta_data) <- NULL
counts_filtered <- counts_filtered[, meta_data$specimenID, drop = FALSE]

cat("Selected samples:", nrow(meta_data), "\n")
print(table(APOE = meta_data$apoe_genotype))
cat("Genes after filterByExpr:", nrow(counts_filtered), "\n")

dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
saveRDS(list(counts = counts_filtered, meta_data = meta_data), output_file)
cat("Saved:", output_file, "\n")

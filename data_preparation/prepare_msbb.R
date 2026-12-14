# Builds data/MSBB_data_braak4_cerad_ge2_v10.rds from files downloaded from Synapse.
# Inputs (not distributed, controlled access):
#   - featureCounts files of the BM10 (frontal pole) samples, one *_featurecounts.txt per sample
#   - MSBB_biospecimen_metadata.csv (syn21893059)
#   - MSBB_individual_metadata.csv, version 10 (syn6101474)
# Output: list(counts, meta_data); counts are raw counts after edgeR filterByExpr.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(edgeR)
})

counts_dir <- Sys.getenv("MSBB_COUNTS_DIR", unset = "raw/msbb/raw_counts")
biospecimen_file <- Sys.getenv("MSBB_BIOSPECIMEN", unset = "raw/msbb/MSBB_biospecimen_metadata.csv")
individual_file <- Sys.getenv("MSBB_INDIVIDUAL", unset = "raw/msbb/MSBB_individual_metadata.csv")
output_file <- Sys.getenv("MSBB_OUTPUT", unset = "data/MSBB_data_braak4_cerad_ge2_v10.rds")

biospecimen <- read.csv(biospecimen_file)
individual <- read.csv(individual_file)

fp_bio <- biospecimen %>%
  filter(tissue == "frontal pole") %>%
  distinct(specimenID, .keep_all = TRUE) %>%
  select(individualID, specimenID, tissue, assay)

clinical_columns <- c("individualID", "individualIdSource", "sex", "race", "ethnicity", "ageDeath",
                      "apoeGenotype", "pmi", "CERAD", "Braak", "CDR", "plaqueMean")
fp_metadata <- left_join(fp_bio, individual[, clinical_columns], by = "individualID")

meta_columns <- c("individualID", "specimenID", "tissue", "individualIdSource", "sex", "race",
                  "ethnicity", "ageDeath", "apoeGenotype", "pmi", "CERAD", "Braak", "CDR", "assay")
fp_metadata <- fp_metadata[, meta_columns]
fp_metadata$ageDeath <- sub("\\.0$", "", as.character(fp_metadata$ageDeath))

files <- list.files(path = counts_dir, pattern = "\\.txt$", full.names = TRUE)
names(files) <- sub("_featurecounts\\.txt$", "", basename(files))
fp_metadata <- fp_metadata %>% filter(specimenID %in% names(files))

# AD cases by neuropathology: CERAD >= 2 (MSBB coding: 2 definite, 3 probable, 4 possible) and Braak >= 4
meta_data <- fp_metadata %>% filter(CERAD >= 2 & Braak >= 4 & apoeGenotype %in% c(23, 33, 34))
meta_data <- na.omit(meta_data)
# Two donors have an original and a "_resequenced" library; the original is kept
repeated <- meta_data$individualID %in% meta_data$individualID[duplicated(meta_data$individualID)]
meta_data <- meta_data[!(repeated & grepl("_resequenced$", meta_data$specimenID)), ]
if (anyDuplicated(meta_data$individualID) > 0) {
  stop("More than one sample of the same donor was selected")
}
rownames(meta_data) <- NULL
cat("Selected samples:", nrow(meta_data), "\n")
print(table(APOE = meta_data$apoeGenotype))

read_counts <- function(path) {
  d <- read_tsv(path, comment = "#", col_select = c(1, 7), show_col_types = FALSE, progress = FALSE)
  names(d) <- c("Geneid", "count")
  d
}

selected <- meta_data$specimenID
first <- read_counts(files[[selected[1]]])
gene_ids <- first$Geneid
counts_matrix <- matrix(NA_real_, nrow = length(gene_ids), ncol = length(selected),
                        dimnames = list(gene_ids, selected))
for (s in selected) {
  d <- read_counts(files[[s]])
  stopifnot(identical(d$Geneid, gene_ids))
  counts_matrix[, s] <- as.numeric(d$count)
}

keep <- filterByExpr(DGEList(counts = counts_matrix))
counts_filtered <- counts_matrix[keep, ]
cat("filterByExpr:", nrow(counts_matrix), "genes ->", nrow(counts_filtered), "genes\n")
stopifnot(identical(colnames(counts_filtered), meta_data$specimenID))

meta_data$ageDeath <- as.numeric(gsub("90\\+", "90", meta_data$ageDeath))
stopifnot(!anyNA(meta_data$ageDeath))

dir.create(dirname(output_file), showWarnings = FALSE, recursive = TRUE)
saveRDS(list(counts = counts_filtered, meta_data = meta_data), output_file)
cat("Saved:", output_file, "\n")

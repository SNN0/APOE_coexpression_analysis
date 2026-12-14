project_dir <- Sys.getenv("APOE_PROJECT_DIR", unset = ".")
data_dir <- Sys.getenv("APOE_DATA_DIR", unset = file.path(project_dir, "data"))
output_dir <- Sys.getenv("APOE_OUTPUT_DIR", unset = file.path(project_dir, "output"))
reference_dir <- Sys.getenv("APOE_REFERENCE_DIR", unset = file.path(project_dir, "reference"))

genotypes <- c("E2E3", "E3E3", "E3E4")
genotype_labels <- c("23" = "E2E3", "33" = "E3E3", "34" = "E3E4")
apoe_id <- "ENSG00000130203"
bh_alpha <- 0.05

apoe_partners <- c(
  COX8A = "ENSG00000176340",
  GNAO1 = "ENSG00000087258",
  VPS29 = "ENSG00000111237",
  N4BP2L1 = "ENSG00000139597",
  TMEM41B = "ENSG00000166471"
)

cohort_files <- c(
  rosmap = file.path(data_dir, "ROSMAP_data_cerad1.rds"),
  msbb = Sys.getenv("APOE_MSBB_FILE", unset = file.path(data_dir, "MSBB_data_braak4_cerad_ge2_v10.rds"))
)

pattern_thresholds <- list(
  rosmap_main = list(
    decreasing = c(corr = 0.95, step = 0.25),
    increasing = c(corr = 0.80, step = 0.25)
  ),
  msbb_main = list(
    decreasing = c(corr = 0.95, step = 0.25),
    increasing = c(corr = 0.80, step = 0.25)
  ),
  msbb_supplement = list(
    decreasing = c(corr = 0.95, step = 0.20)
  )
)

msbb_expected <- list(n = c(10, 62, 50), genes = 20803)

candidate_floor <- c(corr = 0.70, step = 0.10)
ensembl_only_lncrna <- c("ENSG00000275764")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

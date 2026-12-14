# Input data (not included)

This folder is empty on purpose. The ROSMAP and MSBB data are controlled-access data on Synapse and are not redistributed here.

After obtaining access and downloading the files listed in the main README, run the two scripts in `data_preparation/`. They write:

- `data/ROSMAP_data_cerad1.rds`: list(counts, meta_data), 25,874 genes x 174 samples (E2E3 11, E3E3 93, E3E4 70)
- `data/MSBB_data_braak4_cerad_ge2_v10.rds`: list(counts, meta_data), 20,803 genes x 122 samples (E2E3 10, E3E3 62, E3E4 50)

Step 20 (MSBB covariate adjustment) also reads `data/MSBB_individual_metadata_v10.csv` (syn6101474, version 10).

Do not commit or upload any file from this folder.

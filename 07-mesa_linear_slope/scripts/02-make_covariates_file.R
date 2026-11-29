library(tidyverse)
library(data.table)
source("helpers.R")

proteins_to_test <- fread("01-data_preparation/mesa/mesa_proteins_to_test_longitudinal.txt")
prot_gene_locs <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/OlinkExplore3k_protein_geneloc_key.txt") %>%
  filter(OlinkID %in% proteins_to_test$OlinkID) %>%
  select(OlinkID, OlinkID_gene_name)

covars <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_covariates.txt") %>%
  filter(baseline_age == age) %>%
  select(NWDID, age, gender1, starts_with("PC"), starts_with("site")) %>%
  arrange(NWDID)

covars_t <- covars %>%
  pivot_longer(cols = -NWDID, names_to = "covariate", values_to = "value") %>%
  pivot_wider(names_from = NWDID, values_from = value)

write_delim_topmed(covars_t, "07-mesa_linear_slope/data/mesa_olink_march_2025_covariates_for_tensorqtl.txt", delim = "\t")

# File w/ baseline protein measures
baseline_sampleids <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_covariates.txt") %>%
  filter(baseline_age == age) %>%
  select(sampleid)
  
exam1_prot <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_prot_data.txt.gz") %>%
  filter(OlinkID %in% prot_gene_locs$OlinkID & sampleid %in% baseline_sampleids$sampleid) %>%
  left_join(prot_gene_locs, by = c("OlinkID")) %>%
  mutate(OlinkID_gene_name = paste0(OlinkID_gene_name, "_visit1")) %>%
  select(NWDID, OlinkID_gene_name, NPX_INVN) %>%
  pivot_wider(names_from = "OlinkID_gene_name", values_from = "NPX_INVN") 

covars_wtih_exam1_prot <- covars %>%
  left_join(exam1_prot, by = "NWDID") %>%
  arrange(NWDID)

covars_wtih_exam1_prot_t <- covars_wtih_exam1_prot %>%
  pivot_longer(cols = -NWDID, names_to = "covariate", values_to = "value") %>%
  pivot_wider(names_from = NWDID, values_from = value)

write_delim_topmed(covars_wtih_exam1_prot_t, "07-mesa_linear_slope/data/mesa_olink_march_2025_covariates_with_exam1_prot_for_tensorqtl.txt", delim = "\t")


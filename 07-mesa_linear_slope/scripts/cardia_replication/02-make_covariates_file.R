library(tidyverse)
library(data.table)
source("helpers.R")

proteins_to_replicate <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie.SuSiE_summary.parquet") %>%
  select(phenotype_id) %>%
  distinct() %>%
  mutate(OlinkID = str_split_i(phenotype_id, "_", 1))

olink5k_map <- fread("/proj/topmed/users/mgillman/data/CARDIA/olink/OlinkExplore3072_OlinkHT_mapping.csv")
olink_gene_locs <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/OlinkExplore3k_protein_geneloc_key.txt")

proteins_to_replicate <- proteins_to_replicate %>%
  left_join(olink5k_map, by = c("OlinkID" = "OlinkID_E3072")) %>%
  left_join(olink_gene_locs, by = c("OlinkID", "UniProt", "phenotype_id" = "OlinkID_gene_name")) %>%
  mutate(OlinkID_gene_name = paste0(OlinkID_HT, "_", gene_name)) %>%
  #select(OlinkID_gene_name, chr, start, end) %>%
  filter(!is.na(start)) %>%
  distinct()

covars <- fread_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_covariates.txt") %>%
  filter(baseline_age == age) %>%
  #filter(NWDID %in% colnames(output_dat2)) %>%
  select(NWDID, age, sex, starts_with("PC")) %>%
  distinct() %>%
  arrange(NWDID)

colSums(is.na(covars))

covars_t <- covars %>%
  pivot_longer(cols = -NWDID, names_to = "covariate", values_to = "value") %>%
  pivot_wider(names_from = NWDID, values_from = value)

write_delim_topmed(covars_t, "07-mesa_linear_slope/data/cardia_covariates_for_tensorqtl.txt", delim = "\t")

# File w/ baseline protein measures
baseline_sampleids <- fread_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_covariates.txt") %>%
  filter(baseline_age == age) %>%
  distinct(NWDID, .keep_all = T) %>%
  select(TOPID)

exam1_prot <- fread_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_prot_data.txt.gz") %>%
  filter(OlinkID %in% proteins_to_replicate$OlinkID_HT & SAMPLE_ID %in% baseline_sampleids$TOPID) %>%
  group_by(OlinkID) %>%
  mutate(NPX = ifelse(is.na(NPX), min(NPX), NPX),
         NPX_std = as.vector(scale(NPX)),
         NPX_INVN = INVN(NPX_std)) %>%
  left_join(proteins_to_replicate, by = c("OlinkID" = "OlinkID_HT")) %>%
  mutate(OlinkID_gene_name = paste0(OlinkID_gene_name, "_visit1")) %>%
  select(NWDID, OlinkID_gene_name, NPX_INVN) %>%
  pivot_wider(names_from = "OlinkID_gene_name", values_from = "NPX_INVN") 

covars_with_exam1_prot <- covars %>%
  left_join(exam1_prot, by = "NWDID") %>%
  arrange(NWDID)

colSums(is.na(covars_with_exam1_prot))

covars_with_exam1_prot_t <- covars_with_exam1_prot %>%
  pivot_longer(cols = -NWDID, names_to = "covariate", values_to = "value") %>%
  pivot_wider(names_from = NWDID, values_from = value)

write_delim_topmed(covars_with_exam1_prot_t, "07-mesa_linear_slope/data/cardia_olink_covariates_with_exam1_prot_for_tensorqtl.txt", delim = "\t")


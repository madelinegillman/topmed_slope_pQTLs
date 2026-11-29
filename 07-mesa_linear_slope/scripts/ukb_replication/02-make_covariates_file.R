library(tidyverse)
library(data.table)
source("helpers.R")
check <- fread("/work/users/m/g/mgillman/ukb_wgs/ukb_imp_chr12_v3_prot_subjects.fam")

proteins_to_replicate <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie.SuSiE_summary.parquet") %>%
  select(phenotype_id) %>%
  distinct() %>%
  mutate(OlinkID = str_split_i(phenotype_id, "_", 1))

olink_gene_locs <- fread("07-mesa_linear_slope/scripts/ukb_replication/proteins_to_replicate_ukb_genelocs.txt") 

proteins_to_replicate <- proteins_to_replicate %>%
  filter(phenotype_id %in% olink_gene_locs$phenotype_id) %>%
  left_join(olink_gene_locs, by = c("phenotype_id")) %>%
  #select(OlinkID_gene_name, chr, start, end) %>%
  filter(!is.na(start)) %>%
  distinct()

covars <- fread_topmed("01-data_preparation/ukb/olink_longitudinal_subjects_covariates.txt") %>%
  filter(baseline_age == age) %>%
  select(f.eid, age, sex, genotype_axiom, starts_with("PC"), starts_with("centre")) %>%
  distinct() %>%
  filter(f.eid %in% check$V1) %>%
  arrange(f.eid)

covars_t <- covars %>%
  pivot_longer(cols = -f.eid, names_to = "covariate", values_to = "value") %>%
  pivot_wider(names_from = f.eid, values_from = value)

write_delim_topmed(covars_t, "07-mesa_linear_slope/data/ukb_covariates_for_tensorqtl.txt", delim = "\t")

# File w/ baseline protein measures
exam1_prot <- fread_topmed("01-data_preparation/ukb/olink_longitudinal_subjects_prot_data.txt.gz") %>%
  filter(OlinkID %in% proteins_to_replicate$OlinkID.x & ins_index == 0) %>%
  left_join(proteins_to_replicate, by = c("OlinkID" = "OlinkID.x")) %>%
  distinct() %>%
  mutate(OlinkID_gene_name = paste0(phenotype_id, "_visit1")) %>%
  select(eid, OlinkID_gene_name, NPX_INVN) %>%
  pivot_wider(names_from = "OlinkID_gene_name", values_from = "NPX_INVN") 

covars_wtih_exam1_prot <- covars %>%
  left_join(exam1_prot, by = c("f.eid" = "eid")) %>%
  filter(f.eid %in% check$V1) %>%
  arrange(f.eid)

covars_wtih_exam1_prot_t <- covars_wtih_exam1_prot %>%
  pivot_longer(cols = -f.eid, names_to = "covariate", values_to = "value") %>%
  pivot_wider(names_from = f.eid, values_from = value)

write_delim_topmed(covars_wtih_exam1_prot_t, "07-mesa_linear_slope/data/ukb_olink_covariates_with_exam1_prot_for_tensorqtl.txt", delim = "\t")

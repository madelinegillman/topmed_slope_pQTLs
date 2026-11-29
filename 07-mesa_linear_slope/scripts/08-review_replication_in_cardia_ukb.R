# Review replication of MESA credible sets from 2-stage linear slope models
library(data.table)
library(arrow)
library(tidyverse)


mesa_baseline_unadj_cs <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_unadj/susie/mesa_slope_cis_nominal_all_chrs_cis_nominal_susie_FILTERED.SuSiE_summary.parquet") %>%
  relocate(phenotype_id, variant_id, slope, slope_se, pval_nominal)
length(unique(mesa_baseline_unadj_cs$cs_id))
length(unique(mesa_baseline_unadj_cs$phenotype_id))

# Join with CARDIA sumstats
cardia_sumstats_baseline_unadj <- arrow::read_parquet("07-mesa_linear_slope/results/cardia_replication/baseline_unadj/cardia_slope_cis_nominal_all_sumstats.cis_qtl_pairs.parquet") %>%
  mutate(Assay = str_split_i(phenotype_id, "_", 2)) %>%
  select(Assay, variant_id, phenotype_id, pval_nominal, slope, slope_se) %>%
  rename_with(.cols = c(3:6), .fn = ~paste0(.x, "_CARDIA"))

mesa_baseline_unadj_cs_cardia_lookups <- mesa_baseline_unadj_cs %>%
  mutate(Assay = str_split_i(phenotype_id, "_", 2)) %>%
  inner_join(cardia_sumstats_baseline_unadj, by = c("variant_id", "Assay"))

length(unique(mesa_baseline_unadj_cs_cardia_lookups$cs_id)) # 17 tested
any(mesa_baseline_unadj_cs_cardia_lookups$pval_nominal_CARDIA < 0.05/386)
# Join with UKB sumstats
ukb_sumstats_baseline_unadj <- fread("07-mesa_linear_slope/results/ukb_replication/baseline_unadj/ukb_slope_cis_nominal_all_sumstats_mapped_hg38.cis_qtl_pairs.txt.gz") %>%
  mutate(Assay = str_split_i(phenotype_id, "_", 2),
         variant_id = paste0(str_remove(chr, "chr"), "_", POS38, "_", REF, "_", ALT)) %>%
  select(Assay, variant_id, phenotype_id, pval_nominal, slope, slope_se) %>%
  rename_with(.cols = c(3:6), .fn = ~paste0(.x, "_UKB"))

mesa_baseline_unadj_cs_ukb_lookups <- mesa_baseline_unadj_cs %>%
  mutate(Assay = str_split_i(phenotype_id, "_", 2)) %>%
  inner_join(ukb_sumstats_baseline_unadj, by = c("variant_id", "Assay"))

length(unique(mesa_baseline_unadj_cs_ukb_lookups$cs_id)) # 10 tested
any(mesa_baseline_unadj_cs_ukb_lookups$pval_nominal_UKB < 0.05/212)

all_baseline_unadj_lookups <- mesa_baseline_unadj_cs_cardia_lookups %>%
  left_join(mesa_baseline_unadj_cs_ukb_lookups)

write_csv(all_baseline_unadj_lookups, "11-tables/linear_slope_baselineunadj_cs_lookups.csv")

# Baseline adjusted -------------------------------------------------------

mesa_baseline_adj_cs <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie_FILTERED.SuSiE_summary.parquet") %>%
  relocate(phenotype_id, variant_id, slope, slope_se, pval_nominal) 

# Join with CARDIA sumstats
cardia_sumstats_baseline_adj <- arrow::read_parquet("07-mesa_linear_slope/results/cardia_replication/baseline_adj/cardia_slope_baseline_adj_cis_nominal_all_chrs_sumstats.cis_qtl_pairs.parquet") %>%
  distinct() %>%
  filter(!is.na(pval_nominal)) %>%
  mutate(Assay = str_split_i(phenotype_id, "_", 2)) %>%
  select(Assay, variant_id, phenotype_id, pval_nominal, slope, slope_se) %>%
  rename_with(.cols = c(3:6), .fn = ~paste0(.x, "_CARDIA")) %>%
  distinct(variant_id, Assay, .keep_all = T)

mesa_baseline_adj_cs_cardia_lookups <- mesa_baseline_adj_cs %>%
  mutate(Assay = str_split_i(phenotype_id, "_", 2)) %>%
  left_join(cardia_sumstats_baseline_adj, by = c("variant_id", "Assay")) 

length(unique(mesa_baseline_adj_cs_cardia_lookups$cs_id)) # 826 tested

mesa_baseline_adj_cs_cardia_lookups_sig <- mesa_baseline_adj_cs_cardia_lookups %>%
  filter(pval_nominal_CARDIA < 0.05/9271 & sign(slope) == sign(slope_CARDIA))

length(unique(mesa_baseline_adj_cs_cardia_lookups_sig$cs_id)) 

# Join with UKB sumstats
ukb_sumstats_baseline_adj <- fread("07-mesa_linear_slope/results/ukb_replication/baseline_adj/ukb_slope_baseline_adj_cis_nominal_all_chrs_sumstats_mapped_hg38.cis_qtl_pairs.txt.gz") %>%
  mutate(Assay = str_split_i(phenotype_id, "_", 2),
         variant_id = paste0(str_remove(chr, "chr"), "_", POS38, "_", REF, "_", ALT)) %>%
  select(Assay, variant_id, phenotype_id, pval_nominal, slope, slope_se) %>%
  rename_with(.cols = c(4:6), .fn = ~paste0(.x, "_UKB")) %>%
  distinct(variant_id, Assay, .keep_all = T)

mesa_baseline_adj_cs_ukb_lookups <- mesa_baseline_adj_cs %>%
  mutate(Assay = str_split_i(phenotype_id, "_", 2)) %>%
  left_join(ukb_sumstats_baseline_adj, by = c("variant_id", "Assay"))

length(unique(mesa_baseline_adj_cs_ukb_lookups$cs_id)) # 441 tested

mesa_baseline_adj_cs_ukb_lookups_sig <- mesa_baseline_adj_cs_ukb_lookups %>%
  filter(pval_nominal_UKB < 0.05/3998 & sign(slope) == sign(slope_UKB))

length(unique(mesa_baseline_adj_cs_ukb_lookups_sig$cs_id)) #321 sig

length(unique(mesa_baseline_adj_cs_ukb_lookups$phenotype_id))


all_baseline_adj_lookups <- mesa_baseline_adj_cs_cardia_lookups %>%
  left_join(mesa_baseline_adj_cs_ukb_lookups)

write_csv(all_baseline_adj_lookups, "11-tables/linear_slope_baselineadj_cs_lookups.csv")

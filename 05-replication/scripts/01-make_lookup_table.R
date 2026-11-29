# Make a lookup table for all cohorts + eGFR adj results in MESA. 
library(tidyverse)
library(data.table)

# Just the credible sets for MESA for lookups
mesa_cs <- fread("02-mesa_gmmat_magee/results/time_interaction/susie/all_CS_FILTERED.txt") %>%
  mutate(OlinkID = str_split_i(OlinkID_gene, "_", 1),
         gene = str_split_i(OlinkID_gene, "_", 2)) %>%
  rename_with(.cols = 8:26, .fn = ~paste0(.x, "_MESA"))

length(unique(mesa_cs$cs_id_MESA))
length(unique(mesa_cs$OlinkID))
cardia_sumstats <- fread("03-cardia_gmmat_magee/results/time_interaction/all_cis_results_combined.txt.gz") %>%
  rename_with(.cols = 7:20, .fn = ~paste0(.x, "_CARDIA")) %>%
  dplyr::rename(OlinkID_HT = OlinkID) %>%
  filter(!is.na(P_Value_Interaction_CARDIA))
# 
ukb_sumstats_original <- fread("04-ukb_gmmat_magee/results/time_interaction/all_cis_results_combined_hg38.txt.gz") 

ukb_sumstats_flipped <- ukb_sumstats_original %>%
  rename(Effect_Allele = Non_Effect_Allele,
         Non_Effect_Allele = Effect_Allele) %>%
  mutate(across(c(Beta_Marginal, Beta_G, `Beta_G-time_since_baseline`), ~ -.x))

ukb_sumstats <- ukb_sumstats_original %>%
  bind_rows(ukb_sumstats_flipped) %>%
  mutate(CHR = str_remove(chr, "chr")) %>%
  rename_with(.cols = c(1:2, 5, 8:21), .fn = ~paste0(.x, "_UKB")) %>%
  distinct()

ukb_summary <- ukb_sumstats_original %>%
  filter(P_Value_Interaction_UKB < 5e-8) %>%
  distinct(OlinkID)

# Now join all for lookup table -------------------------------------------
p_replication <- 0.05/nrow(mesa_cs)

lookup_table <- mesa_cs %>%
  left_join(cardia_sumstats, by = c("gene", "RSID", "CHR", "POS", "Non_Effect_Allele", "Effect_Allele")) %>%
  left_join(ukb_sumstats, by = c("gene", "OlinkID", "CHR", "POS" = "POS38", "Non_Effect_Allele", "Effect_Allele")) %>%
  select(gene, OlinkID, RSID, CHR, POS, Non_Effect_Allele, Effect_Allele, ends_with("_MESA"), cs_id_MESA, OlinkID_HT, ends_with("_CARDIA"), ends_with("_UKB"))  %>%
  mutate(CARDIA_replicated = case_when(
    sign(`Beta_G-time_since_baseline_MESA`) == sign(`Beta_G-time_since_baseline_CARDIA`) & P_Value_Interaction_CARDIA < p_replication ~ 1,
    TRUE ~ 0)) %>%
  group_by(OlinkID, cs_id_MESA) %>%
  mutate(CARDIA_replicated_cs = ifelse(any(CARDIA_replicated == 1), 1, 0)) %>%
  ungroup() %>%
  mutate(UKB_replicated = case_when(
    sign(`Beta_G-time_since_baseline_MESA`) == sign(`Beta_G-time_since_baseline_UKB`) & P_Value_Interaction_UKB < 0.05/1160 ~ 1,
    TRUE ~ 0)) %>%
  group_by(OlinkID, cs_id_MESA) %>%
  mutate(UKB_replicated_cs = ifelse(any(UKB_replicated == 1), 1, 0))


write_csv(lookup_table, "11-tables/mesa_credible_set_lookups_cardia_ukb.csv")

# CARDIA replication ------------------------------------------------------

cardia_replicated <- lookup_table %>%
  mutate(CARDIA_replicated = case_when(
    sign(`Beta_G-time_since_baseline_MESA`) == sign(`Beta_G-time_since_baseline_CARDIA`) & P_Value_Interaction_CARDIA < p_replication ~ 1,
    TRUE ~ 0)) %>%
  group_by(OlinkID, cs_id_MESA) %>%
  mutate(CARDIA_replicated_cs = ifelse(any(CARDIA_replicated == 1), 1, 0)) %>%
  filter(CARDIA_replicated == 1)

# Could correlation between 3k and 5k measures drive some of these differences?
olink_cors <- readxl::read_xlsx("/proj/raffieldlab/users/mgillman/data/generic_resources/Kirsher_etal_olink3k5k_somascan_MS_comparison_supplement.xlsx", sheet = 4, skip = 1) %>%
  filter(Platform_1 == "Olink 3K" & Platform_2 == "Olink 5K" ) %>%
  mutate(`Spearman Rho` = as.numeric(`Spearman Rho`)) %>%
  filter(Platform_1_Analyte %in% mesa_cs$OlinkID)

median(olink_cors$`Spearman Rho`)


ukb_replicated <- lookup_table %>%
  mutate(UKB_replicated = case_when(
    sign(`Beta_G-time_since_baseline_MESA`) == sign(`Beta_G-time_since_baseline_UKB`) & P_Value_Interaction_UKB < 0.05/1160 ~ 1,
    TRUE ~ 0)) %>%
  group_by(OlinkID, cs_id_MESA) %>%
  mutate(UKB_replicated_cs = ifelse(any(UKB_replicated == 1), 1, 0)) %>%
  filter(!is.na(`Beta_G-time_since_baseline_UKB`)) %>%
  filter(UKB_replicated_cs == 1)

length(unique(ukb_replicated$OlinkID))
length(unique(ukb_sumstats$OlinkID))

# Compare betas estimated from model adjusting for eGFR vs not
library(tidyverse)
library(data.table)

mesa_cs <- fread("02-mesa_gmmat_magee/results/time_interaction/susie/all_CS_FILTERED.txt")

egfr_adj_sumstats <- fread("02-mesa_gmmat_magee/results/time_interaction_eGFR_adj/all_cis_results_combined.txt.gz") %>%
  rename_with(.cols = c(7:20), .fn = ~paste0(.x, "_egfr_adj"))

mesa_cs_with_egfr_sumstats <- mesa_cs %>%
  left_join(egfr_adj_sumstats %>% mutate(OlinkID_gene = paste0(OlinkID, "_", gene)), by =  c("OlinkID_gene", "RSID", "CHR", "POS", "Non_Effect_Allele", "Effect_Allele")) %>%
  select(OlinkID_gene, OlinkID, gene, RSID, CHR, POS, Non_Effect_Allele, Effect_Allele, AF, N_Samples, 12:24, cs_id, 32:42) %>%
  group_by(cs_id) %>%
  mutate(credible_set_attenuated = case_when(all(P_Value_Interaction_egfr_adj >= 5e-8) ~ "Attenuated",
         TRUE ~ "Retained"))

write_csv(mesa_cs_with_egfr_sumstats, "11-tables/mesa_credible_set_lookups_egfr_adj.csv")

attenuated_proteins <- mesa_cs_with_egfr_sumstats %>%
  filter(credible_set_attenuated == "Attenuated")
unique(attenuated_proteins$gene)

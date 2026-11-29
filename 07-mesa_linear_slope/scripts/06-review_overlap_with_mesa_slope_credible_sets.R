library(arrow)
library(tidyverse)
library(data.table)

# Assess overlap of slope pQTLs from long. lmm and overlap of linear slope pqtls
mesa_cs <- fread("02-mesa_gmmat_magee/results/time_interaction/susie/all_CS_FILTERED.txt")

# No baseline adjustment
linear_slope_no_baseline_adj <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_unadj/sumstats/mesa_slope_cis_nominal_all_sumstats.cis_qtl_pairs.parquet") %>%
  distinct() %>%
  rename_with(7:9, .fn = ~paste0(.x, "_linear_protein_slope")) %>%
  select(1:2, 7:9)

mesa_cs_with_baseline_unadj_sumstats <- mesa_cs %>%
  left_join(linear_slope_no_baseline_adj, by = c("OlinkID_gene" = "phenotype_id", "RSID" = "variant_id")) %>%
  mutate(linear_slope_sig = ifelse(pval_nominal_linear_protein_slope < 5e-8, 1, 0)) %>%
  filter(linear_slope_sig == 1) %>%
  group_by(cs_id) 
  
check <- mesa_cs_with_baseline_unadj_sumstats %>%
  select(starts_with("B"), slope_linear_protein_slope)
  
# Baseline adjusted
linear_slope_baseline_adj <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_sumstats.cis_qtl_pairs.parquet") %>%
  distinct() %>%
  rename_with(7:9, .fn = ~paste0(.x, "_linear_protein_slope_baseline_adj")) %>%
  select(1:2, 7:9)

mesa_cs_with_baseline_adj_sumstats <- mesa_cs %>%
  left_join(linear_slope_baseline_adj, by = c("OlinkID_gene" = "phenotype_id", "RSID" = "variant_id")) %>%
  mutate(linear_slope_sig = ifelse(pval_nominal_linear_protein_slope_baseline_adj < 5e-8, 1, 0)) %>%
  filter(linear_slope_sig == 1) %>%
  filter(sign(slope_linear_protein_slope_baseline_adj) == sign(`Beta_G-time_since_baseline`)) %>%
  group_by(cs_id) %>%
  slice_max(pval_nominal_linear_protein_slope_baseline_adj, with_ties = F)

# Write lookup table
mesa_cs_with_linear_slope_sumstats <- mesa_cs %>%
  left_join(linear_slope_no_baseline_adj, by = c("OlinkID_gene" = "phenotype_id", "RSID" = "variant_id")) %>%
  left_join(linear_slope_baseline_adj, by = c("OlinkID_gene" = "phenotype_id", "RSID" = "variant_id"))

colSums(is.na(mesa_cs_with_linear_slope_sumstats))
# "OID21239_FLI1" (chr11)  "OID21125_EFNA1" (chr1) "OID20711_MGLL" (chr3)  "OID20111_BMP6" (chr6)


write_csv(mesa_cs_with_linear_slope_sumstats, "11-tables/mesa_cs_with_linear_slope_lookups.csv")


# Now from a discovery angle, how many credible sets in each?

linear_slope_baseline_adj_cs <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie_FILTERED.SuSiE_summary.parquet") 

length(unique(linear_slope_baseline_adj_cs$cs_id))
length(unique(linear_slope_baseline_adj_cs$phenotype_id))

linear_slope_no_baseline_adj_cs <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_unadj/susie/mesa_slope_cis_nominal_all_chrs_cis_nominal_susie_FILTERED.SuSiE_summary.parquet") %>%
  mutate(cs_id = paste0(phenotype_id, "_", cs_id))
length(unique(linear_slope_no_baseline_adj_cs$cs_id))
length(unique(linear_slope_no_baseline_adj_cs$phenotype_id))

# Check that all proteins-genes were run successfully

library(tidyverse)
library(data.table)

files <- list.files("04-ukb_gmmat_magee/results/time_interaction/", pattern = "summary")

results_summaries <- NULL
for(f in files){
  tmp <- read_delim(paste0("04-ukb_gmmat_magee/results/time_interaction/", f), show_col_types = F)
  results_summaries <- bind_rows(tmp, results_summaries)
}
table(results_summaries$status)
# failed success (time) 
#   0      211

# failed success (age) 
chr9_check <- fread("/proj/raffieldlab/users/mgillman/data/UKB/olink_pqtls_nature_2023/olink_rsid_maps/olink_rsid_map_mac5_info03_b0_7_chr9_patched_v2.tsv.gz") %>%
  filter( abs(POS19 - 95146249) < 1e6)

# gene start: 92383268 in hg19
check3 <- fread("test.txt")
table(results_summaries$message)
# Ex: OID21123_OGN not in res
check2 <- fread("04-ukb_gmmat_magee/results/time_interaction/chr9_OID21123_OGN_cis.txt")

res <- fread("04-ukb_gmmat_magee/results/time_interaction/all_cis_results_combined.txt")
length(unique(res$OlinkID))

sig_ukb <- res %>%
  filter(P_Value_Interaction < 0.05/354) %>%
  group_by(OlinkID, gene) %>%
  slice_min(P_Value_Interaction, with_ties = F)

res_sig_mesa <- fread("02-mesa_gmmat_magee/results/time_interaction/all_cis_results_combined.txt")

dat <- res %>%
  left_join(res_sig_mesa, by = c("RSID", "gene")) 

dat %>% 
  filter(gene == "UMOD") %>%
  ggplot(aes(`Beta_G-time_since_baseline.x`, `Beta_G-time_since_baseline.y`, color = ifelse(P_Value_Interaction.y < 5e-8, "MESA significant", NA))) +
  geom_point() +
  geom_abline(linetype = "dashed", color = "blue") +
  xlab("CARDIA") + ylab("MESA") +
  scale_color_manual(values = c("red", "gray"))

sig_cardia <- res %>%
  filter(P_Value_Interaction < 0.05/354) %>%
  group_by(OlinkID, gene) %>%
  slice_min(P_Value_Interaction, with_ties = F)

sig_cardia_marginal <- res %>%
  filter(P_Value_Marginal < 5e-8) %>%
  group_by(OlinkID, gene) %>%
  slice_min(P_Value_Marginal, with_ties = F)

sig <- res %>%
  filter(RSID %in% res_sig_mesa$RSID) %>%
  filter(P_Value_Interaction < 0.05/74) 
  #group_by(OlinkID, gene) %>%
  #slice_min(P_Value_Interaction, with_ties = F)

write_delim(sig, "02-mesa_gmmat_magee/results/time_interaction_sig_proteins.txt", delim = "\t")

sum(sig$P_Value_Marginal < 5e-8)

for(i in c(2,4,17,22)) {
  res %>%
    filter(RSID %in% res_sig_mesa$RSID) %>%
    filter(P_Value_Interaction < 0.05/358) %>%
      filter(CHR == i) %>%
      select(RSID) %>%
      distinct() %>%
      write_delim(paste0("/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/03-cardia_gmmat_magee/data/chr", i, "_sig_snps.txt"), delim = "\t", col_names = F)
}

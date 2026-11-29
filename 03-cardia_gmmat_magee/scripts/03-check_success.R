# Check that all proteins-genes were run successfully

library(tidyverse)
library(data.table)

files <- list.files("03-cardia_gmmat_magee/results/time_interaction/", pattern = "summary")

results_summaries <- NULL
for(f in files){
  tmp <- read_delim(paste0("03-cardia_gmmat_magee/results/time_interaction/", f))
  results_summaries <- bind_rows(tmp, results_summaries)
}
table(results_summaries$status)
# failed success (time) 
#   4    345

tested <- fread("03-cardia_gmmat_magee/time_proteins_to_replicate_genelocs.txt")
failed <- results_summaries %>% filter(status == "failed")
check2 <- tested %>% filter(OlinkID_gene_name %in% failed$protein)

#write_delim(check2, "03-cardia_gmmat_magee/time_proteins_to_replicate_genelocs2.txt", delim = "\t")
# OID41296 on chr9
check <- results_summaries %>%
  filter(!is.na(message)) %>%
  left_join(tested, by = c("protein" = "OlinkID_gene_name"))

table(results_summaries$message)

res <- fread("03-cardia_gmmat_magee/results/time_interaction/all_cis_results_combined.txt.gz")
check <- res %>%
  filter(P_Value_Interaction < 5e-8)
unique(check$gene)
length(unique(check$OlinkID))
sum(res$P_Value_Interaction < 5e-8, na.rm = T)
length(unique(res$OlinkID))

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

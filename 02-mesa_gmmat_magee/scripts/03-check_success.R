# Check that all proteins-genes were run successfully

library(tidyverse)
library(data.table)

files <- list.files("02-mesa_gmmat_magee/results/time_interaction", pattern = "summary")

results_summaries <- NULL
for(f in files){
  tmp <- read_delim(paste0("02-mesa_gmmat_magee/results/time_interaction/", f), show_col_types = F)
  results_summaries <- bind_rows(tmp, results_summaries)
}
table(results_summaries$status)


table(results_summaries$message)

res <- fread("02-mesa_gmmat_magee/results/time_interaction/all_cis_results_combined.txt.gz")

sig <- res %>%
  filter(P_Value_Interaction < 5e-8) %>%
  group_by(OlinkID, gene) %>%
  slice_min(P_Value_Interaction, with_ties = F)

# How many have any GWS variant within the cis locus? 
has_cis <- res %>%
  filter(P_Value_Marginal < 5e-8) %>%
  group_by(OlinkID, gene) %>%
  slice_min(P_Value_Marginal, with_ties = F)

length(unique(has_cis$OlinkID))

write_delim(sig, "02-mesa_gmmat_magee/results/time_interaction_sig_proteins.txt", delim = "\t")

# Write files to extract SNPs
for(i in c(1:22, "X")) {
  res %>%
    filter(P_Value_Interaction < 5e-8) %>%
      filter(CHR == i) %>%
      select(RSID) %>%
      bind_rows(tmp) %>%
      distinct() %>%
      write_delim(paste0("/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/02-mesa_gmmat_magee/data/chr", i, "_sig_snps.txt"), delim = "\t", col_names = F)
}

# How many proteins have an interaction effect and marginal effect?
res <- res %>%
  mutate(OlinkID_gene_name = paste0(OlinkID, "_", gene)) %>%
  relocate(OlinkID_gene_name)

any_interaction_effect <- res %>%
  filter(P_Value_Interaction < 5e-8) 
length(unique(any_interaction_effect$OlinkID_gene_name))

any_marginal_effect <- res %>%
  filter(P_Value_Marginal < 5e-8) 
length(unique(any_marginal_effect$OlinkID_gene_name))

same_snp_interaction_marginal <- res %>%
  filter(P_Value_Interaction < 5e-8 & P_Value_Marginal < 5e-8) 
length(unique(same_snp_interaction_marginal$OlinkID_gene_name ))

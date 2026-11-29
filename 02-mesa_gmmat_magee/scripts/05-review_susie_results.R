# Review MESA susie results
library(tidyverse)
library(data.table)

sig_proteins <- fread("02-mesa_gmmat_magee/results/time_interaction_sig_proteins.txt") 

summaries <- fread("02-mesa_gmmat_magee/results/time_interaction/susie/susie_results_summary.txt")
table(summaries$susie_result_status)

mesa_cs <- fread("02-mesa_gmmat_magee/results/time_interaction/susie/all_CS.txt") %>%
  mutate(cs_id = paste0(OlinkID_gene, "_", cs)) %>%
  group_by(cs_id) %>%
  filter(any(P_Value_Interaction < 5e-8))

# How many credible sets?
length(unique(mesa_cs$cs_id))
# From how many proteins?
length(unique(mesa_cs$OlinkID_gene))

# How many SNPs per credible set?
cs_summary <- mesa_cs %>%
  select(OlinkID_gene, cs_id) %>%
  group_by(OlinkID_gene) %>%
  summarize(n = n())

median(cs_summary$n)
range(cs_summary$n)

# How many credible sets per protein?
cs_summary_by_prot <- mesa_cs %>%
  select(OlinkID_gene, cs_id) %>%
  distinct() %>%
  group_by(OlinkID_gene) %>%
  summarize(n = n())

sum(cs_summary_by_prot$n > 1)

# How many credible sets with PIP > 0.9?
cs_conf <- mesa_cs %>%
  group_by(OlinkID_gene, cs_id) %>%
  slice_max(variable_prob, with_ties = F)

sum(cs_conf$variable_prob >= 0.9)

write_delim(mesa_cs, "02-mesa_gmmat_magee/results/time_interaction/susie/all_CS_FILTERED.txt")

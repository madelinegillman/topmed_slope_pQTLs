library(tidyverse)
library(data.table)
source("helpers.R")
# Create list of proteins and locations to replicate in CARDIA. 

proteins_to_replicate <- fread("02-mesa_gmmat_magee/results/time_interaction_sig_proteins.txt") %>%
  select(OlinkID, gene)

olink5k_map <- fread("/proj/topmed/users/mgillman/data/CARDIA/olink/OlinkExplore3072_OlinkHT_mapping.csv")
olink_gene_locs <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/OlinkExplore3k_protein_geneloc_key.txt")

proteins_to_replicate <- proteins_to_replicate %>%
  left_join(olink5k_map, by = c("OlinkID" = "OlinkID_E3072")) %>%
  left_join(olink_gene_locs, by = c("OlinkID", "UniProt")) %>%
  mutate(OlinkID_gene_name = paste0(OlinkID_HT, "_", gene_name)) %>%
  #select(OlinkID_gene_name, chr, start, end) %>%
  filter(!is.na(start))

write_delim(proteins_to_replicate, "03-cardia_gmmat_magee/time_proteins_to_replicate_genelocs.txt", delim = "\t")

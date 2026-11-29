library(tidyverse)
library(data.table)
source("helpers.R")

INVN <- function(x){
  return(qnorm((rank(x,na.last="keep") - 0.5)/sum(!is.na(x))))
}

# Create list of proteins and locations to replicate in CARDIA. 
proteins_to_replicate <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie.SuSiE_summary.parquet") %>%
  select(phenotype_id) %>%
  distinct() %>%
  mutate(OlinkID = str_split_i(phenotype_id, "_", 1))

proteins_to_replicate <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_unadj/susie/mesa_slope_cis_nominal_all_chrs_cis_nominal_susie.SuSiE_summary.parquet") %>%
  select(phenotype_id) %>%
  distinct() %>%
  mutate(OlinkID = str_split_i(phenotype_id, "_", 1))

olink5k_map <- fread("/proj/topmed/users/mgillman/data/CARDIA/olink/OlinkExplore3072_OlinkHT_mapping.csv") %>%
  mutate(OlinkID_gene_name = paste0(OlinkID_HT, "_", Assay),
         OlinkID3k_gene_name = paste0(OlinkID_E3072, "_", Assay))
olink_gene_locs <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/OlinkExplore3k_protein_geneloc_key.txt")

proteins_to_replicate2 <- proteins_to_replicate %>%
  left_join(olink5k_map, by = c("phenotype_id" = "OlinkID3k_gene_name")) %>%
  filter(!is.na(OlinkID_gene_name)) %>%
  left_join(olink_gene_locs %>% select(-OlinkID_gene_name), by = c("OlinkID_E3072" = "OlinkID", "UniProt")) %>%
  filter(!is.na(start))

# Read in data ------------------------------------------------------------
prot_data <- fread_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_prot_data.txt.gz") 
covars <- fread_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_covariates.txt") %>%
  select(1:3, age)

dat <- prot_data %>%
  filter(OlinkID %in% proteins_to_replicate2$OlinkID_HT) %>%
  left_join(proteins_to_replicate2 %>%
              select(OlinkID_HT, OlinkID_gene_name), by = c("OlinkID" = "OlinkID_HT")) %>%
  left_join(covars, by = c("NWDID", "SAMPLE_ID" = "TOPID"))

# Calculate slopes --------------------------------------------------------
prot_slopes <- dat %>%
  group_by(OlinkID_gene_name, NWDID) %>%
  summarize(slope = ifelse(sd(NPX_INVN, na.rm = TRUE) == 0, 0, 
                           (sd(NPX_INVN, na.rm = TRUE) / sd(age, na.rm = TRUE)) * cor(NPX_INVN, age))) %>%
  ungroup() 

# Write file for tensorqtl-
# chr, start, end, phenotype_id
output_dat <- prot_slopes %>%
  group_by(OlinkID_gene_name) %>%
  mutate(slope = INVN(slope)) %>%
  ungroup() %>%
  left_join(proteins_to_replicate2, by = c("OlinkID_gene_name")) %>%
  mutate(`#chr` = chr, 
         start = start, 
         end = start + 1, 
         phenotype_id = OlinkID_gene_name) %>%
  select(`#chr`, start, end, phenotype_id, NWDID, slope) %>%
  arrange(NWDID) %>%
  pivot_wider(names_from = NWDID, values_from = slope) %>%
  arrange(`#chr`, start)

# Write file
write_delim_topmed(output_dat, "07-mesa_linear_slope/data/cardia_baseline_adj_linear_slopes.bed", delim = "\t")

# Write list of protein-genes to test on each chromosome
for(i in c(1:22, "X")) {
  proteins_to_replicate2 %>%
    filter(chr == i & OlinkID_gene_name %in% output_dat$phenotype_id) %>%
    select(OlinkID_gene_name) %>%
    write_delim_topmed(paste0("07-mesa_linear_slope/data/chr", i, "_cardia_replication_baseline_adj_OlinkID_gene_names_list.txt"), delim = "\t", col_names = FALSE)
}

library(tidyverse)
library(data.table)
source("helpers.R")
check <- fread("/work/users/m/g/mgillman/ukb_wgs/ukb_imp_chr12_v3_prot_subjects.fam")

INVN <- function(x){
  return(qnorm((rank(x,na.last="keep") - 0.5)/sum(!is.na(x))))
}

# Create list of proteins and locations to replicate in UKB. 
proteins_to_replicate <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie.SuSiE_summary.parquet") %>%
  select(phenotype_id) %>%
  distinct() %>%
  mutate(OlinkID = str_split_i(phenotype_id, "_", 1))

proteins_to_replicate <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_unadj/susie/mesa_slope_cis_nominal_all_chrs_cis_nominal_susie.SuSiE_summary.parquet") %>%
  select(phenotype_id) %>%
  distinct() %>%
  mutate(OlinkID = str_split_i(phenotype_id, "_", 1))

olink_gene_locs <- fread("07-mesa_linear_slope/scripts/ukb_replication/proteins_to_replicate_ukb_genelocs.txt") 

proteins_to_replicate2 <- proteins_to_replicate %>%
  filter(phenotype_id %in% olink_gene_locs$phenotype_id) %>%
  left_join(olink_gene_locs, by = c("phenotype_id")) %>%
  #select(OlinkID_gene_name, chr, start, end) %>%
  filter(!is.na(start)) %>%
  distinct()

# Read in data ------------------------------------------------------------
prot_data <- fread_topmed("01-data_preparation/ukb/olink_longitudinal_subjects_prot_data.txt.gz") 
covars <- fread_topmed("01-data_preparation/ukb/olink_longitudinal_subjects_covariates.txt") %>%
  select(1:3)

dat <- prot_data %>%
  filter(OlinkID %in% proteins_to_replicate2$OlinkID.x) %>%
  left_join(proteins_to_replicate2 %>%
              select(OlinkID.x, phenotype_id, Assay), by = c("OlinkID" = "OlinkID.x", "Assay" = "Assay")) %>%
  left_join(covars, by = c("eid" = "f.eid", "ins_index"))

# Calculate slopes --------------------------------------------------------
prot_slopes <- dat %>%
  select(-c(OlinkID, Assay)) %>%
  group_by(phenotype_id, eid) %>%
  summarize(slope = ifelse(sd(NPX_INVN, na.rm = TRUE) == 0, 0, 
                           (sd(NPX_INVN, na.rm = TRUE) / sd(age, na.rm = TRUE)) * cor(NPX_INVN, age))) %>%
  ungroup() 

# Write file for tensorqtl-
# chr, start, end, phenotype_id
output_dat <- prot_slopes %>%
  group_by(phenotype_id) %>%
  mutate(slope = INVN(slope)) %>%
  ungroup() %>%
  left_join(proteins_to_replicate2, by = c("phenotype_id")) %>%
  mutate(`#chr` = chr, 
         start = start, 
         end = start + 1) %>%
  select(`#chr`, start, end, phenotype_id, eid, slope) %>%
  filter(eid %in% check$V1) %>%
  arrange(eid) %>%
  pivot_wider(names_from = eid, values_from = slope) %>%
  arrange(`#chr`, start)


# Write file
write_delim_topmed(output_dat, "07-mesa_linear_slope/data/ukb_baseline_unadj_linear_slopes.bed", delim = "\t")
write_delim_topmed(output_dat %>% select(phenotype_id), "07-mesa_linear_slope/data/ukb_replication_baseline_unadj_OlinkID_gene_names_list.txt", delim = "\t", col_names = FALSE)

# Write list of protein-genes to test on each chromosome
for(i in c(1:22, "X")) {
  proteins_to_replicate2 %>%
    filter(chr == i & phenotype_id %in% output_dat$phenotype_id) %>%
    select(phenotype_id) %>%
    write_delim_topmed(paste0("07-mesa_linear_slope/data/chr", i, "_ukb_replication_baseline_unadj_OlinkID_gene_names_list.txt"), delim = "\t", col_names = FALSE)
}

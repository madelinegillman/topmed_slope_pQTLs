library(tidyverse)
library(data.table)
source("helpers.R")

INVN <- function(x){
  return(qnorm((rank(x,na.last="keep") - 0.5)/sum(!is.na(x))))
}

# Read in data ------------------------------------------------------------
prot_gene_locs <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/OlinkExplore3k_protein_geneloc_key.txt") %>%
  select(OlinkID, OlinkID_gene_name, chr, start)
prot_data <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_prot_data.txt.gz")
covars <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_covariates.txt") %>%
  select(1:3, age)

dat <- prot_data %>%
  left_join(prot_gene_locs %>%
              select(OlinkID, OlinkID_gene_name)) %>%
  left_join(covars)

# Calculate slopes --------------------------------------------------------
prot_slopes <- dat %>%
  group_by(OlinkID_gene_name, sidno, NWDID) %>%
  summarize(slope = ifelse(sd(NPX_INVN, na.rm = TRUE) == 0, 0, 
                                  (sd(NPX_INVN, na.rm = TRUE) / sd(age, na.rm = TRUE)) * cor(NPX_INVN, age))) %>%
  ungroup() 

# Write file for tensorqtl-
# chr, start, end, phenotype_id
output_dat <- prot_slopes %>%
  group_by(OlinkID_gene_name) %>%
  mutate(slope = INVN(slope)) %>%
  ungroup() %>%
  left_join(prot_gene_locs, by = c("OlinkID_gene_name")) %>%
  mutate(`#chr` = chr, 
         start = start, 
         end = start + 1, 
         phenotype_id = OlinkID_gene_name) %>%
  select(`#chr`, start, end, phenotype_id, NWDID, slope) %>%
  arrange(NWDID) %>%
  pivot_wider(names_from = NWDID, values_from = slope) %>%
  arrange(`#chr`, start)


# Write file
write_delim_topmed(output_dat, "07-mesa_linear_slope/data/MESA_Olink3k_12232024_linear_slopes.bed", delim = "\t")

# Write list of protein-genes to test on each chromosome
for(i in c(1:22, "X")) {
  prot_gene_locs %>%
    filter(chr == i) %>%
    select(OlinkID_gene_name) %>%
    write_delim_topmed(paste0("07-mesa_linear_slope/data/chr", i, "_OlinkID_gene_names_list.txt"), delim = "\t", col_names = FALSE)
}


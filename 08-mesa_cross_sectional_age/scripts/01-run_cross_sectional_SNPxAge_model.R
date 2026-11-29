library(data.table)
library(tidyverse)
library(broom)
source("helpers.R")

# Grab credible set lead with highest PIP for each credible set
leads <- fread("02-mesa_gmmat_magee/results/time_interaction/susie/all_CS_FILTERED.txt") %>%
  group_by(cs_id) %>%
  slice_max(variable_prob, with_ties = F) 
# 234 leads 

# Get prot data and covariates --------------------------------------------

dat <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_prot_data.txt.gz") %>%
  filter(Exam == 1) %>%
  mutate(OlinkID_gene = paste0(OlinkID, "_", Assay)) %>%
  filter(OlinkID_gene %in% leads$OlinkID_gene) 
covars <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_covariates.txt") %>%
  filter(Exam == 1)

res_interaction <- NULL

for(i in 1:nrow(leads)){
  print(i)
  lead_snp <- leads[i,]$RSID
  chr <- leads[i,]$CHR
  prot <- leads[i,]$OlinkID_gene
  lead_snp_colname <- paste0(lead_snp, "_", str_split_i(lead_snp, "_", 3))
  
  # read SNP data
  snp_data <- fread_topmed(paste0("02-mesa_gmmat_magee/data/snps/mesa_leads_chr_", chr, "_snps.raw")) %>%
    select(2, {{lead_snp_colname}})
  
  # Join with protein and covariate data
  df <- dat %>%
    filter(OlinkID_gene == prot) %>%
    left_join(covars, by = c("NWDID", "sampleid", "Exam")) %>%
    left_join(snp_data, by = c("NWDID" = "IID")) %>%
    dplyr::rename(snp = 43) %>%
    select(NWDID, OlinkID_gene, NPX_INVN, snp, age, gender1, site, Batch, PC1_AVG:PC10_AVG) %>%
    na.omit() %>%
    mutate(Batch = factor(Batch),
           site = factor(site))
  
  # Run model
  if(length(unique(df$Batch)) > 1) {
    f <- formula(paste0("NPX_INVN ~ 1 + snp + age + gender1 + age*snp + site + Batch + PC1_AVG + PC2_AVG + PC3_AVG + PC4_AVG + PC5_AVG + PC6_AVG + PC7_AVG + PC8_AVG + PC9_AVG + PC10_AVG"))
  } else { f <- formula(paste0("NPX_INVN ~ 1 + snp + age + gender1 + age*snp + site + PC1_AVG + PC2_AVG + PC3_AVG + PC4_AVG + PC5_AVG + PC6_AVG + PC7_AVG + PC8_AVG + PC9_AVG + PC10_AVG"))}
  mod <- broom::tidy(lm(formula = f, data = df))
  # store results
  temp_res <- mod %>%
    filter(term %in% c("snp", "age", "snp:age")) %>%
    mutate(OlinkID_gene_name = prot,
           SNP = lead_snp) %>%
    relocate(OlinkID_gene_name, SNP)
  
  res_interaction <- rbind(res_interaction, temp_res)
}

sum_sig <- res_interaction %>%
  filter(term == "snp:age") %>%
  filter(p.value < 0.05/234)

write_delim(res_interaction, "08-mesa_cross_sectional_age/results/mesa_credible_set_slope_leads_SNPxAge_cross-sectional.txt", delim = "\t")

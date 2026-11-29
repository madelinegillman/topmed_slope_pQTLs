# Get protein residuals and create a .phen file for each protein
# for input into vQTL analysis tool OSCA
# https://yanglab.westlake.edu.cn/software/osca/#vQTLAnalysis
# Following the same procedure outlined in Hillary et. al.: 
# https://www.nature.com/articles/s41467-024-51744-5#Sec10

library(data.table)
library(tidyverse)
source("helpers.R")

INVN <- function(x){
  return(qnorm((rank(x,na.last="keep") - 0.5)/sum(!is.na(x))))
}

proteins_to_test <- fread("01-data_preparation/mesa/mesa_proteins_to_test_longitudinal.txt")
prot_gene_locs <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/OlinkExplore3k_protein_geneloc_key.txt") %>%
  filter(OlinkID %in% proteins_to_test$OlinkID)

# Read in data 
dat <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_prot_data.txt.gz") %>%
  filter(Exam == 1)
covars <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_covariates.txt") %>%
  filter(Exam == 1) %>%
  distinct(NWDID, Exam, .keep_all = TRUE)


# Regress protein values on covariates of interest and store residuals:
proteins <- prot_gene_locs$OlinkID_gene_name
residuals <- data.frame(NWDID = covars$NWDID)
for(i in proteins) {
  cat(i, "\t")
  p <- str_split_i(i, "_", 1)
  dat_temp <- dat %>%
    filter(OlinkID == p) %>%
    left_join(covars, by = c("NWDID", "Exam", "sampleid")) %>%
    select(NWDID, Batch, OlinkID, Assay, NPX_INVN, age, gender1, site, PC1_AVG:PC10_AVG) %>%
      mutate(site = factor(site)) %>%
    na.omit()

    if(length(unique(dat_temp$Batch)) > 1) {
    f <- formula(paste0("NPX_INVN ~ 1 + age + Batch + gender1 + site + PC1_AVG + PC2_AVG + PC3_AVG + PC4_AVG + PC5_AVG + PC6_AVG + PC7_AVG + PC8_AVG + PC9_AVG + PC10_AVG"))
    } else { 
      f <- formula(paste0("NPX_INVN ~ 1 + age + gender1 + site + PC1_AVG + PC2_AVG + PC3_AVG + PC4_AVG + PC5_AVG + PC6_AVG + PC7_AVG + PC8_AVG + PC9_AVG + PC10_AVG"))
    }
  mod <- lm(formula = f, data = dat_temp)
  resid_temp <- dat_temp %>%
    mutate(!!i := resid(mod)) %>%
    select(NWDID, {{i}})
  
  residuals <- left_join(residuals, resid_temp, by = "NWDID")
}

residuals_scaled <- residuals
# Now standardize residuals to z-score again
for(i in proteins) {
  residuals_scaled[[i]] <- as.vector(scale(residuals[[i]]))
}

# Write files--1 for each protein OID20049_NPPB
for(i in proteins) {
  residuals_scaled %>%
    mutate(NWDID2 = NWDID) %>%
    select(NWDID, NWDID2, {{i}}) %>%
    write_delim_topmed(paste0("06-mesa_vqtl/data/", i, "_residuals.phen"), delim = " ", col_names = FALSE)
}

# Write file of proteins to test
write_delim(prot_gene_locs, "06-mesa_vqtl/proteins_to_test.txt", delim = "\t")

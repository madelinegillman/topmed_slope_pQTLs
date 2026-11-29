# Prepare proteomics and covariates data

library(tidyverse)
library(data.table)

source("helpers.R")

INVN <- function(x){
  return(qnorm((rank(x,na.last="keep") - 0.5)/sum(!is.na(x))))
}

# Read in data ------------------------------------------------------------
outliers <- fread("/proj/topmed/users/mgillman/data/CARDIA/olink/outliers.txt")  

long_subjects_unrelated <- fread_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_SUBJECT_ID_dbGaP_nwdid_topid.txt") %>%
  select(TOPID, NWDID, Collection_visit)


prot_data <- fread("/proj/topmed/dbGAP_topmed/91481/asp-topmed-dcc/exchange/phs001612_TOPMed_WGS_CARDIA/Omics/Proteomics/2024.0431.CARDIA.OlinkHT/CARDIA_OlinkHT_NPX_20240617.csv") %>%
  filter(SAMPLE_ID %in% long_subjects_unrelated$TOPID & SampleQC != "FAIL")

# Only use unrelated subjects with longitudinal data and WGS
prot_data <- prot_data %>%
  left_join(long_subjects_unrelated, by = c("SAMPLE_ID" = "TOPID")) %>%
  relocate(SAMPLE_ID, NWDID, Collection_visit) 

length(unique(prot_data$NWDID)) # 2658

# Within visit, standardize and INVN
prot_data_std_int <- prot_data %>%
  group_by(Collection_visit, OlinkID) %>%
  mutate(NPX_std = as.vector(scale(NPX)),
         NPX_INVN = INVN(NPX_std)) %>%
  ungroup()

write_delim_topmed(prot_data_std_int, "01-data_preparation/cardia/olink_longitudinal_subjects_prot_data.txt.gz", delim = "\t")

#write_delim(data.frame(OlinkID = unique(prot_data_std_int$OlinkID)), "01-data_preparation/cardia/cardia_proteins_to_test_longitudinal.txt", delim = "\t")

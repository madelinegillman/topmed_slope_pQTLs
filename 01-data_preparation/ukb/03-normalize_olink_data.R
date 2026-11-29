# Prepare proteomics and covariates data

library(tidyverse)
library(data.table)

source("helpers.R")

INVN <- function(x){
  return(qnorm((rank(x,na.last="keep") - 0.5)/sum(!is.na(x))))
}

# Read in data ------------------------------------------------------------
long_subjects_unrelated <- fread_topmed("01-data_preparation/ukb/olink_longitudinal_subjects.txt") 

prot_data <- fread("/proj/raffieldlab/users/mgillman/data/UKB/olink/ukbb_olink_data_oct_2023_with_batch_plate.txt.gz") 
olinkid_key <- fread("/proj/raffieldlab/users/mgillman/data/UKB/olink/olink_assay_with_OlinkID.txt") %>%
  select(Assay, OlinkID)

# std and int -------------------------------------------------------------

# Within batch std, within visit & across batch INT
prot_data2 <- prot_data %>%
  pivot_longer(6:last_col(), names_to = "Assay", values_to = "NPX") %>%
  left_join(olinkid_key, by = "Assay") %>%
  group_by(Batch, OlinkID) %>%
  mutate(NPX_std = as.vector(scale(NPX))) %>%
  ungroup() %>%
  filter(eid %in% long_subjects_unrelated$IID) %>%
  group_by(ins_index, OlinkID) %>%
  mutate(NPX_INVN = INVN(NPX_std)) %>%
  ungroup()
  
# There are several proteins that were not measured in follow up visits
# remove those, along with other high missingness proteins (1462 proteins removed)
missingness <- prot_data2 %>%
  group_by(OlinkID, ins_index) %>%
  summarize(prop_missing = sum(is.na(NPX)) / n()) %>%
  filter(prop_missing < 0.5)

prot_data3 <- prot_data2 %>%
  filter(OlinkID %in% missingness$OlinkID)

write_delim_topmed(prot_data3, "01-data_preparation/ukb/olink_longitudinal_subjects_prot_data.txt.gz", delim = "\t")

write_delim(data.frame(OlinkID = unique(prot_data3$OlinkID)), "01-data_preparation/ukb/ukb_proteins_to_test_longitudinal.txt", delim = "\t")

library(tidyverse)
library(data.table)

source("helpers.R")

long_subjects_unrelated <- fread_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_SUBJECT_ID_dbGaP_nwdid_topid.txt") %>%
  mutate(sex = ifelse(Gender == "M", 1, 0),
         age = Age_at_collection) %>%
  select(NWDID, 1:3, Collection_visit, age, sex) 

PCs <- fread('/proj/topmed/dbGAP_topmed/88668/topmed-dcc/exchange/phs001368_TOPMed_WGS_CHS_VTE/Combined_Study_Data/Genotypes/freeze.10.encore.resources/freeze.10.pca.txt') %>%
  filter(IID %in% long_subjects_unrelated$NWDID) %>%
  select(IID, PC1_AVG:PC10_AVG)



covariates <- long_subjects_unrelated %>%
  group_by(NWDID) %>%
  mutate(baseline_age = first(na.omit(age)),
         time_since_baseline = age - min(age)) %>%
  ungroup() %>%
  left_join(PCs, by = c("NWDID" = "IID")) %>%
  relocate(NWDID) %>%
  arrange(NWDID)

write_delim_topmed(covariates,  "01-data_preparation/cardia/olink_longitudinal_subjects_covariates.txt", delim = "\t")

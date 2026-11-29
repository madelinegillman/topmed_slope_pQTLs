# Purpose: Get list of MESA subjects with longitudinal data

library(tidyverse)
library(data.table)
source("helpers.R")

has_prot <- fread("/proj/topmed/users/mgillman/data/CARDIA/olink/TOPID_dbGaPsubjid_CARDIAsubjid_key_2024-12-05.csv") 
outliers <- fread("/proj/topmed/users/mgillman/data/CARDIA/olink/outliers.txt") 

long_subjects_list <- has_prot %>%
  filter(!TOPID %in% outliers$SampleID & !is.na(NWDID)) %>%
  filter(Collection_visit %in% c("Y15", "Y20", "Y25", "Y30")) %>% # because there are a few "Y15_dup" "Y20_dup"
  group_by(SUBJECT_ID_dbGaP) %>%
  filter(n() > 1) %>%
  ungroup()

long_subjects <- has_prot %>%
  filter(TOPID %in% long_subjects_list$TOPID)


# File for filtering related individuals
long_subjects %>%
  mutate(FID = NWDID, IID = NWDID) %>%
  select(FID, IID) %>%
  distinct() %>%
  write_delim_topmed("01-data_preparation/cardia/olink_longitudinal_subjects.txt", delim = "\t", col_names = T)

# AFTER IDENTIFYING UNRELATED -------------------------------------------
unrelated <- fread_topmed("01-data_preparation/cardia/plink2.king.cutoff.in.id")

# File for other analyses with sidno, NWDID, sampleid
long_subjects %>%
  filter(NWDID %in% unrelated$IID) %>%
  write_delim_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_SUBJECT_ID_dbGaP_nwdid_topid.txt", delim = "\t")

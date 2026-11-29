library(tidyverse)
library(data.table)

source("helpers.R")

long_subjects_unrelated <- fread_topmed("01-data_preparation/ukb/olink_longitudinal_subjects.txt")

wgs_covars <- fread("/proj/yunligrp/UKBB_phen_29983/example_scripts_GRM_Misa/covariate_file/UKBb_allcovar_geneticsample_02Feb2021.txt") %>%
  select(id, pc1:pc10, genotype_axiom) %>%
  filter(id%in% long_subjects_unrelated$IID)

ages <- fread("/proj/raffieldlab/users/mgillman/data/UKB/olink/olink_subject_UKB-PPP_and_visitdates.txt") %>%
  filter(f.eid %in% long_subjects_unrelated$IID) %>%
  select(f.eid, ins_index, age, Batch) 
# centre (53-0.0)
centre <- fread("/proj/raffieldlab/users/mgillman/data/UKB/pheno/ukb9883_centre.tab") %>%
  filter(f.eid %in% long_subjects_unrelated$IID) %>%
  select(f.eid, f.54.0.0) %>%
  rename(centre = f.54.0.0)
# sex (31-0.0) 
sex <- fread("/proj/raffieldlab/users/mgillman/data/UKB/pheno/ukb675972_basic_covariates.tab") %>%
  filter(f.eid %in% long_subjects_unrelated$IID) %>%
  select(f.eid, f.31.0.0) %>%
  rename(sex = f.31.0.0)

covariates <- ages %>%
  left_join(centre) %>%
  left_join(sex) %>%
  left_join(wgs_covars, by = c("f.eid" = "id")) %>%
  group_by(f.eid) %>%
  mutate(baseline_age = first(na.omit(age)),
         time_since_baseline = age - min(age)) %>%
  ungroup() %>%
  fastDummies::dummy_cols(select_columns = c("centre", "Batch"), remove_first_dummy = TRUE) %>%
  arrange(f.eid)

write_delim_topmed(covariates,  "01-data_preparation/ukb/olink_longitudinal_subjects_covariates.txt", delim = "\t")

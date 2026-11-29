# Purpose: Get list of UKB subjects with longitudinal data

library(tidyverse)
library(data.table)
source("helpers.R")

prot <- fread("/proj/raffieldlab/users/mgillman/data/UKB/olink/ukbb_olink_data_oct_2023_with_batch_plate.txt.gz")

EUR <- fread("/proj/yunligrp/UKBB_phen_29983/example_scripts_GRM_Misa/GRM/EUR/EUR_all_for_GRM.txt")

# Longitudinal subjects: Have at least 2 visits and EUR 
long_subjects <- prot %>%
  select(eid, ins_index) %>%
  group_by(eid) %>%
  summarize(n = n()) %>%
  filter(n > 1 & eid %in% EUR$V2)
table(long_subjects$n)  
#  2    3 
# 208 947


# File for filtering related individuals
prot %>%
  filter(eid %in% long_subjects$eid) %>%
  mutate(FID = eid, IID = eid) %>%
  select(FID, IID) %>%
  distinct() %>%
  write_delim_topmed("01-data_preparation/ukb/olink_longitudinal_subjects.txt", delim = "\t", col_names = T)

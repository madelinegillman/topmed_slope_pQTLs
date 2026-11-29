# Purpose: Get list of MESA subjects with longitudinal data

library(tidyverse)
library(data.table)
source("helpers.R")

sample_key <- fread("/proj/raffieldlab/projects/MESA/new_omics/olink_march_2025/Mapping_SMP_Plate_12232024.csv") 
outliers <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/olink3k_12232024/outliers.txt") 

prot_data <- fread("/proj/raffieldlab/projects/MESA/new_omics/olink_march_2025/SMP_IntensityNormalized_12232024.csv") %>%
  filter(sampleid != "TOP510188") %>% # sample missing visit 5 covariates
  select(1) %>%
  distinct() %>%
  left_join(sample_key, by = "sampleid") %>%
  filter(!is.na(sidno) & isBridging == "") %>%
  mutate(sidno = as.character(sidno)) 

has_wgs <- fread("/work/users/m/g/mgillman/mesa_wgs/topmed.freeze.10b.allchr.n7872.MESA.pass.fam")
wgs_key <- fread("/proj/topmed/dbGAP_topmed/90989/asp-topmed-dcc/exchange/phs001416_TOPMed_WGS_MESA/dbgap_submission/sub20221209/MESA_phs001416_SampleSubjectMappingDS_20221201.txt") %>%
  filter(str_detect(sample_id, "^NWD")) %>%
  mutate(subject_id = as.character(subject_id)) %>%
  filter(sample_id %in% has_wgs$V1) %>%
  group_by(subject_id) %>%
  slice_max(sample_id, with_ties = F) # some duplicates, select the later sample

# Join with subject IDs/exam, remove control samples and outliers, and duplicates across batches
prot_data2 <- prot_data %>%
  filter(!sampleid %in% outliers$SampleID) %>%
  group_by(sidno, Exam) %>%
  slice_min(Batch, with_ties = F) %>%
  ungroup() %>%
  left_join(wgs_key, by = c("sidno" = "subject_id")) %>%
  filter(!is.na(sample_id)) # remove if they dont have NWDID, thus no WGS

# Longitudinal subjects: Have at least 2 visits
long_subjects <- prot_data2 %>%
  select(sidno, sample_id, Exam) %>%
  distinct() %>%
  group_by(sidno) %>%
    summarize(n = n())

table(long_subjects$n)  


# want subjects with 2+ visits
long_subjects <- long_subjects %>% 
  filter(n > 1) 

# File for filtering related individuals
prot_data2 %>%
  filter(sidno %in% long_subjects$sidno) %>%
  mutate(FID = sample_id, IID = sample_id) %>%
  select(FID, IID) %>%
  distinct() %>%
  write_delim_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects.txt", delim = "\t", col_names = T)

# AFTER IDENTIFYING UNRELATED -------------------------------------------
unrelated <- fread_topmed("01-data_preparation/mesa/plink2.king.cutoff.in.id")

unrelated %>%
  write_delim_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_UNRELATED.txt", delim = "\t", col_names = T)


# File for other analyses with sidno, NWDID, sampleid
prot_data2 %>%
  filter(sample_id %in% unrelated$IID) %>%
  rename(NWDID = sample_id) %>%
  write_delim_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_sidno_nwdid_tomid.txt", delim = "\t")

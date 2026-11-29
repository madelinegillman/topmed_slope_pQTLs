library(tidyverse)
library(data.table)

source("helpers.R")

long_subjects_unrelated <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_sidno_nwdid_tomid.txt", colClasses = c(sidno = "character")) %>%
  select(1, 5, 6, 9)

PCs <- fread('/proj/topmed/dbGAP_topmed/88668/topmed-dcc/exchange/phs001368_TOPMed_WGS_CHS_VTE/Combined_Study_Data/Genotypes/freeze.10.encore.resources/freeze.10.pca.txt') %>%
  filter(IID %in% long_subjects_unrelated$NWDID) %>%
  select(IID, PC1_AVG:PC10_AVG)

phe_visit1 <- fread("/proj/raffieldlab/projects/MESA/share_phenotypes/SHARe_MesaExam1Main/SHARe_MesaExam1Main_DS.txt", colClasses = c(subject_id = "character")) %>%
  select(subject_id, site1c, age1c, gender1, creatin1c) %>%
  mutate(eGFR = case_when(gender1 == 1 ~ 142 * (pmin(creatin1c/0.9, 1)^-0.302) * (pmax(creatin1c/0.9, 1)^-1.200) * (0.9938^as.numeric(age1c)), # Male
                             gender1 == 0 ~ 142 * (pmin(creatin1c/0.7, 1)^-0.241) * (pmax(creatin1c/0.7, 1)^-1.200) * (0.9938^as.numeric(age1c)) * 1.012),
         Exam = 1) %>%
  rename(age = age1c, site = site1c)

phe_visit5 <- fread("/proj/raffieldlab/projects/MESA/share_phenotypes/SHARe_MesaExam5Main/SHARe_MesaExam5Main_DS.txt", colClasses = c(subject_id = "character")) %>%
  select(subject_id, gender1, age5c, creatin5c, site5c) %>%
  mutate(eGFR = case_when(gender1 == 1 ~ 142 * (pmin(creatin5c/0.9, 1)^-0.302) * (pmax(creatin5c/0.9, 1)^-1.200) * (0.9938^as.numeric(age5c)), # Male
                             gender1 == 0 ~ 142 * (pmin(creatin5c/0.7, 1)^-0.241) * (pmax(creatin5c/0.7, 1)^-1.200) * (0.9938^as.numeric(age5c)) * 1.012),
         Exam = 5) %>%
  rename(age = age5c, site = site5c)

phe_visit6 <- fread("/proj/raffieldlab/projects/MESA/share_phenotypes/SHARe_Exam6Main/SHARe_Exam6Main.txt", colClasses = c(subject_id = "character")) %>%
  select(subject_id, age6c, gender1, creatin6, site6c) %>%
  mutate(eGFR = case_when(gender1 == 1 ~ 142 * (pmin(creatin6/0.9, 1)^-0.302) * (pmax(creatin6/0.9, 1)^-1.200) * (0.9938^as.numeric(age6c)), # Male
                             gender1 == 0 ~ 142 * (pmin(creatin6/0.7, 1)^-0.241) * (pmax(creatin6/0.7, 1)^-1.200) * (0.9938^as.numeric(age6c)) * 1.012),
         Exam = 6) %>%
  rename(age = age6c, site = site6c)


covariates <- bind_rows(phe_visit1, phe_visit5, phe_visit6) %>%
  filter(subject_id %in% long_subjects_unrelated$sidno) %>%
  right_join(long_subjects_unrelated, by = c("subject_id" = "sidno", "Exam")) %>%
  group_by(subject_id) %>%
  mutate(site = first(na.omit(site)),
         baseline_age = first(na.omit(age)),
         time_since_baseline = age - min(age)) %>%
  ungroup() %>%
  fastDummies::dummy_cols(select_columns = c("site"), remove_first_dummy = TRUE) %>%
  select(-c(creatin1c, creatin5c, creatin6)) %>%
  left_join(PCs, by = c("NWDID" = "IID")) %>%
  relocate(subject_id, NWDID, sampleid) %>%
  arrange(NWDID)

write_delim_topmed(covariates,  "01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_covariates.txt", delim = "\t")

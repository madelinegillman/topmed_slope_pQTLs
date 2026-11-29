# Prepare proteomics and covariates data

library(tidyverse)
library(data.table)

source("helpers.R")

INVN <- function(x){
  return(qnorm((rank(x,na.last="keep") - 0.5)/sum(!is.na(x))))
}

# Read in data ------------------------------------------------------------
outliers <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/olink3k_12232024/outliers.txt") 

long_subjects_unrelated <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_sidno_nwdid_tomid.txt") 

high_missingness <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/olink3k_12232024/missingness_per_protein.txt") %>%
  filter(percent_missing > 50)
mesa_CVs <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/olink3k_12232024/mesa_olink3k_intra-plateCVs.txt") %>%
  filter(median_cv < 20) 

prot_data <- fread("/proj/raffieldlab/projects/MESA/new_omics/olink_march_2025/SMP_IntensityNormalized_12232024.csv") %>%
  filter(!OlinkID %in% high_missingness$OlinkID & !sampleid %in% outliers$SampleID & 
           OlinkID %in% mesa_CVs$OlinkID & sampleid %in% long_subjects_unrelated$sampleid)

# Only use unrelated subjects with longitudinal data and WGS
prot_data2 <- prot_data %>%
  filter(sampleid %in% long_subjects_unrelated$sampleid) %>%
  left_join(long_subjects_unrelated, by = "sampleid") %>%
  relocate(sidno, NWDID, sampleid, Exam) %>%
  select(-c(Plate, WellID, isBridging, Sample_Type))

length(unique(prot_data2$sidno)) # 3800

# Within batch standardize, within exam INVN
prot_data_std_int <- prot_data2 %>%
  group_by(Batch, OlinkID) %>%
  mutate(NPX_std = as.vector(scale(NPX))) %>%
  ungroup() %>%
  group_by(Exam, OlinkID) %>%
  mutate(NPX_INVN = INVN(NPX_std)) %>%
  ungroup()


write_delim_topmed(prot_data_std_int, "01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_prot_data.txt.gz", delim = "\t")

write_delim(data.frame(OlinkID = unique(prot_data_std_int$OlinkID)), "01-data_preparation/mesa/mesa_proteins_to_test_longitudinal.txt", delim = "\t")

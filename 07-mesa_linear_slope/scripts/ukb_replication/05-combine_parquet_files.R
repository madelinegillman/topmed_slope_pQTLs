# Combine parquet files for UKB

library(arrow)
library(tidyverse)
source("helpers.R")

# Combine parquet files for baseline unadjusted analysis
files <- list.files("07-mesa_linear_slope/results/ukb_replication/baseline_unadj", pattern = "\\.parquet$",
                    recursive = F, full.names = TRUE)
dataset <- arrow::open_dataset(files, format = "parquet")
arrow::write_parquet(dataset, "07-mesa_linear_slope/results/ukb_replication/baseline_unadj/ukb_slope_cis_nominal_all_sumstats.cis_qtl_pairs.parquet")

# Combine parquet files for baseline adjusted analysis
files <- list.files(paste0("07-mesa_linear_slope/results/ukb_replication/baseline_adj/"), pattern = "\\.parquet$",
                    recursive = T, full.names = TRUE)
dataset <- arrow::open_dataset(files, format = "parquet")
arrow::write_parquet(dataset, "07-mesa_linear_slope/results/ukb_replication/baseline_adj/ukb_slope_baseline_adj_cis_nominal_all_chrs_sumstats.cis_qtl_pairs.parquet")

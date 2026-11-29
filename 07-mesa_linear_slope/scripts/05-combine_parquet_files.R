library(arrow)
library(tidyverse)


# Combine parquet files for baseline unadjusted analysis
files <- Sys.glob("07-mesa_linear_slope/results/baseline_unadj/chr*/sumstats/*.parquet")
dataset <- arrow::open_dataset(files, format = "parquet")
arrow::write_parquet(dataset, "07-mesa_linear_slope/results/baseline_unadj/sumstats/mesa_slope_cis_nominal_all_sumstats.cis_qtl_pairs.parquet")

# credible sets
files <- Sys.glob("07-mesa_linear_slope/results/baseline_unadj/chr*/susie/*.parquet")
dataset <- arrow::open_dataset(files, format = "parquet")
arrow::write_parquet(dataset, "07-mesa_linear_slope/results/baseline_unadj/susie/mesa_slope_cis_nominal_all_chrs_cis_nominal_susie.SuSiE_summary.parquet")

# Filter out any credible sets w/o any genome-wide sig p-values
mesa_sumstats <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_unadj/sumstats/mesa_slope_cis_nominal_all_sumstats.cis_qtl_pairs.parquet")

mesa_cs <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_unadj/susie/mesa_slope_cis_nominal_all_chrs_cis_nominal_susie.SuSiE_summary.parquet") %>%
  left_join(mesa_sumstats, by = c("phenotype_id", "variant_id", "af"))
mesa_cs_filtered <- mesa_cs %>%
  mutate(cs_id = paste0(phenotype_id, "_", cs_id)) %>%
  group_by(cs_id) %>%
  filter(any(pval_nominal < 5e-8))
arrow::write_parquet(mesa_cs_filtered, "07-mesa_linear_slope/results/baseline_unadj/susie/mesa_slope_cis_nominal_all_chrs_cis_nominal_susie_FILTERED.SuSiE_summary.parquet")


# Combine parquet files for baseline adjusted analysis
for(i in c(1:22, "X")) {
  files <- list.files(paste0("07-mesa_linear_slope/results/baseline_adj/chr", i, "/sumstats/"), pattern = "\\.parquet$",
                      recursive = F, full.names = TRUE)
  dataset <- arrow::open_dataset(files, format = "parquet")
  arrow::write_parquet(dataset, paste0("07-mesa_linear_slope/results/baseline_adj/chr", i, "mesa_slope_baseline_adj_cis_nominal.cis_qtl_pairs.parquet"))
}

files <- Sys.glob("07-mesa_linear_slope/results/baseline_adj/chr*/sumstats/*.parquet")

files <- list.files("07-mesa_linear_slope/results/baseline_adj/", pattern = "\\.parquet$",
                    recursive = F, full.names = TRUE)
dataset <- arrow::open_dataset(files, format = "parquet")
arrow::write_parquet(dataset, "07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_sumstats.cis_qtl_pairs.parquet")

# credible sets
files <- Sys.glob("07-mesa_linear_slope/results/baseline_adj/chr*/susie/*.parquet")

dataset <- arrow::open_dataset(files, format = "parquet")
arrow::write_parquet(dataset, "07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie.SuSiE_summary.parquet")


# Filter out any credible sets w/o any genome-wide sig p-values
mesa_sumstats <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_sumstats.cis_qtl_pairs.parquet") %>%
  distinct()
mesa_cs <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie.SuSiE_summary.parquet") %>%
  distinct() %>%
  left_join(mesa_sumstats, by = c("phenotype_id", "variant_id", "af"))
mesa_cs_filtered <- mesa_cs %>%
  mutate(cs_id = paste0(phenotype_id, "_", cs_id)) %>%
  group_by(cs_id) %>%
  filter(any(pval_nominal < 5e-8))

arrow::write_parquet(mesa_cs_filtered, "07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie_FILTERED.SuSiE_summary.parquet")

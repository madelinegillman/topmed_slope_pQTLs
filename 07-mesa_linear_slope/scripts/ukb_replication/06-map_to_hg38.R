# Map UKB results to build 38
library(tidyverse)
library(data.table)
library(rtracklayer)
library(GenomicRanges)

ukb_res_baseline_unadj <- arrow::read_parquet("07-mesa_linear_slope/results/ukb_replication/baseline_unadj/ukb_slope_cis_nominal_all_sumstats.cis_qtl_pairs.parquet") %>%
  mutate(chr = paste0("chr", str_split_i(variant_id, "_", 1)),
         POS = as.numeric(str_split_i(variant_id, "_", 2)),
         REF = str_split_i(variant_id, "_", 3),
         ALT = str_split_i(variant_id, "_", 4))
ukb_res_baseline_adj <- arrow::read_parquet("07-mesa_linear_slope/results/ukb_replication/baseline_adj/ukb_slope_baseline_adj_cis_nominal_all_chrs_sumstats.cis_qtl_pairs.parquet") %>%
  mutate(chr = paste0("chr", str_split_i(variant_id, "_", 1)),
         POS = as.numeric(str_split_i(variant_id, "_", 2)),
         REF = str_split_i(variant_id, "_", 3),
         ALT = str_split_i(variant_id, "_", 4))
# example of one that is not lifting over correctly: 
# 5:10056_A_C rs528775171 05 10056 10056 from chr5_OID20163_PDCD6_cis.txt
# build GRanges 
gr <- GRanges(seqnames = c(ukb_res_baseline_adj$chr, ukb_res_baseline_unadj$chr),
              ranges = IRanges(start = c(ukb_res_baseline_adj$POS, ukb_res_baseline_unadj$POS), 
                               end = c(ukb_res_baseline_adj$POS, ukb_res_baseline_unadj$POS)),
              CHR = c(ukb_res_baseline_adj$chr, ukb_res_baseline_unadj$chr), 
              POS_b37 = c(ukb_res_baseline_adj$POS, ukb_res_baseline_unadj$POS), 
              REF = c(ukb_res_baseline_adj$REF, ukb_res_baseline_unadj$REF), 
              ALT = c(ukb_res_baseline_adj$ALT, ukb_res_baseline_unadj$ALT))


# ---- liftover ----
chain <- import.chain("/users/m/g/mgillman/ukb_bgen/hg19ToHg38.over.chain")
lifted <- liftOver(gr, chain)

# liftOver returns a GRangesList (some SNPs may map to 0 or >1 regions)
n_hits <- lengths(lifted)
table(n_hits)   # sanity check: how many map 1:1, 0:1 (failed), or >1 (ambiguous)

# keep only unique 1:1 mappings
lifted_unlisted <- unlist(lifted[n_hits == 1])

# make df of mapped snps
result <- data.frame(
  CHR = lifted_unlisted$CHR,
  POS19 = lifted_unlisted$POS_b37,
  REF = lifted_unlisted$REF,
  ALT = lifted_unlisted$ALT,
  CHR_b38 = as.character(seqnames(lifted_unlisted)),
  POS38= start(lifted_unlisted)
)

# Map back to UKB sumstats
ukb_res_baseline_unadj_mapped <- ukb_res_baseline_unadj %>%
  left_join(result, by = c("chr" = "CHR", "POS" = "POS19", "REF" = "REF", "ALT" = "ALT")) %>%
  distinct() %>%
  dplyr::rename("POS19" = "POS") %>%
  select( phenotype_id, variant_id, chr, REF, ALT, POS19, POS38, af, pval_nominal, slope, slope_se)

ukb_res_baseline_adj_mapped <- ukb_res_baseline_adj %>%
  left_join(result, by = c("chr" = "CHR", "POS" = "POS19", "REF" = "REF", "ALT" = "ALT")) %>%
  distinct() %>%
  dplyr::rename("POS19" = "POS") %>%
  select( phenotype_id, variant_id, chr, REF, ALT, POS19, POS38, af, pval_nominal, slope, slope_se)


write_delim(ukb_res_baseline_unadj_mapped, "07-mesa_linear_slope/results/ukb_replication/baseline_unadj/ukb_slope_cis_nominal_all_sumstats_mapped_hg38.cis_qtl_pairs.txt.gz", delim = "\t")
write_delim(ukb_res_baseline_adj_mapped, "07-mesa_linear_slope/results/ukb_replication/baseline_adj/ukb_slope_baseline_adj_cis_nominal_all_chrs_sumstats_mapped_hg38.cis_qtl_pairs.txt.gz", delim = "\t")


# Map UKB results to build 38
library(tidyverse)
library(data.table)
library(rtracklayer)
library(GenomicRanges)

ukb_res <- fread("04-ukb_gmmat_magee/results/time_interaction/all_cis_results_combined.txt.gz") 

# build GRanges 
gr <- GRanges(seqnames = ukb_res$chr,
              ranges = IRanges(start = ukb_res$POS, end = ukb_res$POS),
              CHR = ukb_res$chr, POS_b37 = ukb_res$POS, REF = ukb_res$Non_Effect_Allele, ALT = ukb_res$Effect_Allele)


# liftover 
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

failed <- ukb_res[n_hits == 0, ]
ambiguous <- ukb_res[n_hits > 1, ]

cat("Total SNPs:", nrow(ukb_res), "\n")
cat("Successfully lifted (1:1):", nrow(result), "\n")
cat("Failed to lift:", nrow(failed), "\n")
cat("Ambiguous (>1 mapping):", nrow(ambiguous), "\n")

# Map back to UKB sumstats
ukb_res_mapped <- ukb_res %>%
  left_join(result, by = c("chr" = "CHR", "POS" = "POS19", "Non_Effect_Allele" = "REF", "Effect_Allele" = "ALT")) %>%
  dplyr::rename("POS19" = "POS") %>%
  relocate(SNPID, RSID, CHR, POS38, POS19, Non_Effect_Allele, Effect_Allele) %>%
  filter(!is.na(P_Value_Interaction))

write_delim(ukb_res_mapped, "04-ukb_gmmat_magee/results/time_interaction/all_cis_results_combined_hg38.txt")
system2("gzip", "04-ukb_gmmat_magee/results/time_interaction/all_cis_results_combined_hg38.txt")

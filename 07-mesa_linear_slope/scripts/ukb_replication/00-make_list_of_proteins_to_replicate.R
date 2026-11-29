library(tidyverse)
library(data.table)
source("helpers.R")
# Create list of proteins and locations to replicate in UKB

proteins_to_replicate_baseline_adj <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_adj/mesa_slope_baseline_adj_cis_nominal_all_chrs_susie.SuSiE_summary.parquet") %>%
  select(phenotype_id) %>%
  distinct() %>%
  mutate(OlinkID = str_split_i(phenotype_id, "_", 1))

proteins_to_replicate_baseline_unadj <- arrow::read_parquet("07-mesa_linear_slope/results/baseline_unadj/susie/mesa_slope_cis_nominal_all_chrs_cis_nominal_susie.SuSiE_summary.parquet") %>%
  select(phenotype_id) %>%
  distinct() %>%
  mutate(OlinkID = str_split_i(phenotype_id, "_", 1))

proteins_to_replicate <- bind_rows(proteins_to_replicate_baseline_adj,proteins_to_replicate_baseline_unadj)

olink_gene_locs <- fread("/proj/raffieldlab/users/mgillman/data/UKB/olink_pqtls_nature_2023/protein_annotation/olink_protein_map_1.5k_v1.tsv")

# Need to map to grch37
hg19_genelocs <- rtracklayer::import("/proj/raffieldlab/users/mgillman/data/UKB/olink_pqtls_nature_2023/gencode.v19.annotation.gtf.gz")
genes <- hg19_genelocs[hg19_genelocs$type == "gene"]
df <- as.data.frame(genes)[, c("gene_id", "gene_name", "gene_type",
                               "seqnames", "start", "end", "strand")]
df$gene_id <- sub("\\..*$", "", df$gene_id)

#df <- df %>%
#  filter(gene_id %in% olink_gene_locs$ensembl_id)

match_by_gene_id <- olink_gene_locs %>%
  left_join(df, by = c("ensembl_id" = "gene_id"))

match_by_name <- match_by_gene_id %>%
  filter(is.na(start)) %>%
  select(1:17) %>%
  left_join(df, by = c("Assay" = "gene_name"))

olink_gene_locs_hg19 <- match_by_gene_id %>%
  filter(!is.na(start)) %>%
  bind_rows(match_by_name) %>%
  mutate(chr = str_remove(seqnames, "chr"),
         OlinkID_gene_name = paste0(OlinkID, "_", gene_name)) %>%
  rename(gene_start_hg38 = gene_start,
         gene_end_hg38 = gene_end) %>%
  select(1:9, OlinkID_gene_name, chr, start, end, strand, gene_name, Dilution_factor, gene_start_hg38, gene_end_hg38)

proteins_to_replicate2 <- proteins_to_replicate %>%
  left_join(olink_gene_locs_hg19, by = c("OlinkID", "phenotype_id" = "OlinkID_gene_name")) %>%
  filter(!is.na(start))

write_delim(proteins_to_replicate2, "07-mesa_linear_slope/scripts/ukb_replication/proteins_to_replicate_ukb_genelocs.txt", delim = "\t")

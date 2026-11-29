library(data.table)
library(tidyverse)


vqtl_res <- fread("06-mesa_vqtl/results/all_cis_vqtl_results_combined.txt.gz") %>%
  mutate(OlinkID_gene = paste0(OlinkID, "_", gene))

length(unique(vqtl_res$OlinkID_gene_name))

sig_vqtls <- vqtl_res %>%
  filter(P < 5e-8)

check_dist_sig <- sig_vqtls %>%
  group_by(OlinkID) %>%
  summarize(range_sig = max(bp) - min(bp))

# OID20655
vqtl_res %>% 
  filter(OlinkID == "OID21372") %>%
  ggplot(aes(bp, -log10(P))) +
  geom_point(fill = "lightblue", alpha = 0.8) +
  geom_hline(yintercept = -log10(5e-8))


length(unique(sig_vqtls$OlinkID_gene_name))
length(unique(sig_vqtls$OlinkID))

mesa_cs <- fread("02-mesa_gmmat_magee/results/time_interaction/susie/all_CS_FILTERED.txt")

sig_vqtls_with_slope_pqtl <- sig_vqtls %>%
  filter(OlinkID_gene_name %in% mesa_cs$OlinkID_gene) %>%
  distinct(OlinkID_gene_name)

length(unique(sig_vqtls_with_slope_pqtl$OlinkID_gene))

sig_vqtls_with_slope_pqtl <- sig_vqtls %>%
  filter(OlinkID_gene_name %in% mesa_cs$OlinkID_gene) %>%
  inner_join(mesa_cs, by = c("OlinkID_gene_name" = "OlinkID_gene", "SNP" = "RSID"))

length(unique(sig_vqtls_with_slope_pqtl$OlinkID_gene_name))

# 9 proteins have a variance pQTL that overlaps with a slope pQTL. 

# Create lookup table
mesa_cs_with_vqtl_lookups <- mesa_cs %>%
  left_join(vqtl_res %>%
              rename_with(.cols = 3:13, .fn = ~paste0(.x, "_vqtl")) %>%
              mutate(Chr = as.character(Chr)), by = c("OlinkID_gene", "RSID" = "SNP", "CHR" = "Chr")) %>%
  filter(CHR != "X")

write_csv(mesa_cs_with_vqtl_lookups, "11-tables/mesa_credible_set_lookups_variance_pQTLs.csv")

# Overlap with UKB vQTL ---------------------------------------------------

ukb_vqtl <- readxl::read_xlsx("/proj/raffieldlab/users/mgillman/data/UKB/protein_vqtl/Hillary_2024_NatureComm_UKB_vqtl_SuppTable2_41467_2024_51744_MOESM5_ESM.xlsx", skip = 3) %>%
  mutate(OlinkID = str_extract(Analyte, "OID\\d{5}")) %>%
  filter(Type == "Cis")

sum(unique(sig_vqtls$OlinkID) %in% unique(ukb_vqtl$OlinkID))
# 184
on_both <- intersect(sig_vqtls$OlinkID, ukb_vqtl$OlinkID)

# Create lookup table
mesa_vqtl_with_ukb_lookups <- vqtl_res %>%
  left_join(ukb_vqtl, by = c("OlinkID", "bp" = "Position - vQTL (hg38)", "Chr" = "Chromosome - vQTL")) %>%
  filter(!is.na(A1.y) & P < 5e-8)

mesa_vqtl_with_ukb_lookups2 <- ukb_vqtl %>%
  left_join(vqtl_res, by = c("OlinkID", "Position - vQTL (hg38)" = "bp", "Chromosome - vQTL" = "Chr")) %>%
  mutate(replicated_in_mesa = case_when(
    (A1.x == A1.y | A1.x == A2.y) & P < 5e-8 ~ "Replicated, same SNP",
    OlinkID %in% sig_vqtls$OlinkID ~ "Replicated, different SNP",
    (A1.x == A1.y | A1.x == A2.y) & !OlinkID %in% sig_vqtls$OlinkID ~ "Not replicated in MESA",
    !OlinkID %in% sig_vqtls$OlinkID  ~ "Not significant vQTL in MESA",
    TRUE ~ "CHECK ME"
  )) %>%
  select(1:9, 13:18, 33:48)

#108
check <- mesa_vqtl_with_ukb_lookups2 %>%
  filter(replicated_in_mesa == "Replicated, different SNP")

check2 <- mesa_vqtl_with_ukb_lookups2 %>%
  filter(replicated_in_mesa == "Replicated, different SNP") %>%
  mutate(ukb_snp1 = paste0("chr", `Chromosome - vQTL`, ":", `Position - vQTL (hg38)`, ":", A1.x, ":", A2.x)) 
  #select(OlinkID, ukb_snp1)

mesa_snps_to_check <- sig_vqtls %>%
  filter(OlinkID %in% check$OlinkID) %>%
  group_by(OlinkID) %>%
  slice_min(P, with_ties = F) %>%
  mutate(mesa_snp = paste0("chr", Chr, ":", bp, ":", A1, ":", A2)) 
  #select(OlinkID, mesa_snp)

check6 <- check2 %>%
  left_join(mesa_snps_to_check, by = "OlinkID") %>%
  #filter(is.na(mesa_snp)) %>%
  mutate(top_ld_query = paste0(ukb_snp1, ",", mesa_snp)) %>%
  select(OlinkID, top_ld_query)


check8 <- check6 %>% filter(!OlinkID %in% mesa_snps_to_check$OlinkID)

write_delim(check6, "11-tables/ukb_vqtls_with_mesa_lookups2.txt", delim = "\t")

check2 <- check %>%
  filter(A1.x == A1.y)

check3 <- check %>%
  filter(A1.x == A2.y)

check5 <- check %>%
  filter(!OlinkID %in% c(check2$OlinkID, check3$OlinkID))


result_df <- data.frame(OlinkID = on_both)

result_df <- result_df %>%
  mutate(snp_status = case_when(OlinkID %in% mesa_vqtl_with_ukb_lookups$OlinkID ~ "Same SNP",
                                OlinkID %in% check$OlinkID ~ "Different SNP",
                              TRUE ~ "AA CHECK ME"))
write_delim(result_df, "11-tables/ukb_vqtls_with_mesa_lookups2.txt")

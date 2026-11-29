library(tidyverse)
library(data.table)
source("helpers.R")

INVN <- function(x){
  return(qnorm((rank(x,na.last="keep") - 0.5)/sum(!is.na(x))))
}

# Read in data ------------------------------------------------------------
prot_gene_locs <- fread("/proj/topmed/users/mgillman/data/MESA/proteomics/OlinkExplore3k_protein_geneloc_key.txt") %>%
  select(OlinkID, OlinkID_gene_name)
prot_data <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_prot_data.txt.gz")
covars <- fread_topmed("01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_covariates.txt") %>%
  select(1:3, age, gender1, site)

dat <- prot_data %>%
  left_join(prot_gene_locs %>%
              select(OlinkID, OlinkID_gene_name)) %>%
  left_join(covars) %>%
  mutate(site = factor(site),
         Batch = factor(Batch))

# Calculate slope based on NPX ----------------------------------------------
prot_slopes_NPX <- dat %>%
  group_by(OlinkID_gene_name, sidno, NWDID) %>%
  summarize(slope_NPX = ifelse(sd(NPX, na.rm = TRUE) == 0, 0, 
                           (sd(NPX, na.rm = TRUE) / sd(age, na.rm = TRUE)) * cor(NPX, age))) %>%
  ungroup() 

# Calculate slope based on INT NPX -----------------------------------------
prot_slopes_INT <- dat %>%
  group_by(OlinkID_gene_name, sidno, NWDID) %>%
  summarize(slope_INT = ifelse(sd(NPX_INVN, na.rm = TRUE) == 0, 0, 
                           (sd(NPX_INVN, na.rm = TRUE) / sd(age, na.rm = TRUE)) * cor(NPX_INVN, age))) %>%
  ungroup() %>%
  mutate(slope_INT = INVN(slope_INT)) %>%
  ungroup() 


# Calculate slope based on protein residuals ------------------------------

f <- formula(paste0("NPX ~ age + gender1 + site"))
prot_residuals <- dat %>%
  group_by(Exam, OlinkID_gene_name) %>%
  mutate(NPX_resid = resid(lm(f, data = pick(everything()), na.action = na.exclude))) %>%
  ungroup()

# Now get slope and INT
prot_slopes_resid <- prot_residuals %>%
  group_by(OlinkID_gene_name, sidno, NWDID) %>%
  summarize(slope_resid = ifelse(sd(NPX_resid, na.rm = TRUE) == 0, 0, 
                           (sd(NPX_resid, na.rm = TRUE) / sd(age, na.rm = TRUE)) * cor(NPX_resid, age))) %>%
  ungroup() %>%
  group_by(OlinkID_gene_name) %>%
  mutate(slope_resid = INVN(slope_resid)) %>%
  ungroup() 


# Join together and save file ---------------------------------------------

dat_all_slopes <- prot_slopes_INT %>%
  left_join(prot_slopes_NPX) %>%
  left_join(prot_slopes_resid)

# Write file
write_delim_topmed(dat_all_slopes, "07-mesa_linear_slope/data/MESA_Olink3k_12232024_linear_slopes_from_NPX_INT_residuals.txt", delim = "\t")

# Calculate correlations 
dat_all_slopes_cors <- dat_all_slopes %>%
  group_by(OlinkID_gene_name) %>%
  summarize(r_INT_NPX = cor(slope_NPX, slope_INT, method = "spearman", use = "pairwise.complete.obs"),
            r_INT_resid = cor(slope_resid, slope_INT, method = "spearman", use = "pairwise.complete.obs"),
            r_NPX_resid = cor(slope_NPX, slope_resid, method = "spearman", use = "pairwise.complete.obs"))

# Write file
write_delim_topmed(dat_all_slopes_cors, "07-mesa_linear_slope/data/MESA_Olink3k_12232024_linear_slopes_from_NPX_INT_residuals_correlations.txt", delim = "\t")

# median correlation of slopes
median(dat_all_slopes_cors$r_INT_NPX)
median(dat_all_slopes_cors$r_INT_resid)
median(dat_all_slopes_cors$r_NPX_resid)

# histograms
dat_all_slopes_cors <- fread_topmed("07-mesa_linear_slope/data/MESA_Olink3k_12232024_linear_slopes_from_NPX_INT_residuals_correlations.txt")

dat_all_slopes_cors_long <- dat_all_slopes_cors %>%
  pivot_longer(cols = 2:4, names_to = "slope_comparison", values_to = "spearman_correlation") %>%
  mutate(slope_comparison = factor(slope_comparison, 
                                   levels = c("r_INT_NPX", "r_INT_resid", "r_NPX_resid"), 
                                   labels = c("INT and NPX slopes", "INT and residual slopes", 
                                              "NPX and residual slopes")))

p <- ggplot(dat_all_slopes_cors_long, aes(spearman_correlation)) +
  geom_histogram(fill = "#69b3a2", 
                 color = "#e9ecef", 
                 alpha = 0.9,
                 binwidth = 0.05,
                 boundary = 0) +
  xlim(0, 1) +
  theme_bw(base_size = 12) +
  labs(x = "Spearman correlation") +
  theme(axis.text.x = element_text(size = 8)) +
  facet_wrap(~slope_comparison, nrow = 1)

png("10-figures/supp-figure-01-data_transformation_slope_calculation_comparison_histogram.png", height = 3, width = 6, res = 300, units = "in")
print(p)
dev.off()

library(data.table)
library(dplyr)
library(GMMAT)
library(MAGEE)
library(Matrix)
library(doParallel)
library(foreach)
library(tidyverse)
source("helpers.R")

args <- commandArgs(trailingOnly = TRUE)

chrom <- args[1]
chrom <- as.character(chrom)
if(chrom == 23){
  chrom <- "X"
}

prot_gene_locs <- fread("03-cardia_gmmat_magee/time_proteins_to_replicate_genelocs.txt")

# select the proteins to test for this chromosome
protein_list <- prot_gene_locs %>% 
  filter(chr == chrom)

cat(paste0("Testing ", nrow(protein_list), " proteins for replication in CARDIA on chromsome ", chrom, "..."))

# Read in data 
dat <- fread_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_prot_data.txt.gz") 
covars <- fread_topmed("01-data_preparation/cardia/olink_longitudinal_subjects_covariates.txt")

run_protein <- function(protein_gene, chrom) {
                     
       protein <- str_split_i(protein_gene, "_", 1) # Get OlinkID
       bgen_file <- paste0("/users/m/g/mgillman/cardia_bgen/cis_bgen_chr", chrom, "/", protein_gene, "_cis_filtered.bgen")
       bgen.samplefile <- paste0("/users/m/g/mgillman/cardia_bgen/cis_bgen_chr", chrom, "/", protein_gene, "_cis_filtered.sample")
       outfile <- paste0("03-cardia_gmmat_magee/results/time_interaction/chr", chrom, "_", protein_gene, "_cis.txt")
       
       # merge covariates with npx
       df <- dat %>%
         filter(OlinkID == protein) %>%
         left_join(covars, by = c("Collection_visit", "NWDID", c("SAMPLE_ID" = "TOPID")))
       
       # Fit null model 
       formula <- paste0("NPX_INVN ~ sex + baseline_age + time_since_baseline + ", paste(paste0("PC", 1:10, "_AVG"), collapse = " + "))
       #formula <- paste0("NPX_INVN ~ sex + age + ", paste(paste0("PC", 1:10, "_AVG"), collapse = " + "))
       interaction <- "time_since_baseline"
       random.slope <- "time_since_baseline"
       id <- "NWDID"
       
       mod <- glmmkin(
         fixed = formula,
         data = df,
         id = id,
         random.slope = random.slope,
         family = gaussian(link = "identity"))
    
       cat("Finished fitting null model...\n")
       glmm.gei(
         mod,
         interaction = interaction,
         geno.file = bgen_file,
         bgen.samplefile = bgen.samplefile,
         outfile = outfile,
         covar.center = "none",
         geno.center = TRUE,
         meta.output = TRUE,
         missing.method = "omit",
         MAC.cutoff = 5,
         MAF.range = c(0.05, 0.5),
         cat.threshold = 0)
       
       cat("Finished fitting longitudinal model.\n")
}

results_list <- vector("list", nrow(protein_list))

for (i in 1:nrow(protein_list)) {
  
  protein_gene <- protein_list$OlinkID_gene_name[i]
  
  cat("Running:", protein_gene, "\n")
  
  results_list[[i]] <- tryCatch({
    run_protein(protein_gene, chrom)
    data.frame(protein = protein_gene, status = "success", message = NA, stringsAsFactors = FALSE)
  }, error = function(e) {
    cat("FAILED:", protein_gene, "-", conditionMessage(e), "\n")
    data.frame(protein = protein_gene, status = "failed", message = conditionMessage(e), stringsAsFactors = FALSE)
  })
  
  gc()
}

results_df <- do.call(rbind, results_list)

# write out just the failures, protein names one per line
failed <- results_df$protein[results_df$status == "failed"]

if (length(failed) > 0) {
  writeLines(failed, paste0("03-cardia_gmmat_magee/results/time_interaction/chr", chrom, "_failed_proteins.txt"))
  cat(length(failed), "of", nrow(protein_list), "proteins failed on chr", chrom, "\n")
} else {
  cat("All proteins on chr", chrom, "completed successfully\n")
}

#  save the full results df (success + failure + error messages) for later inspection
write_delim(results_df, paste0("03-cardia_gmmat_magee/results/time_interaction/chr", chrom, "_run_summary.txt"), delim = "\t")

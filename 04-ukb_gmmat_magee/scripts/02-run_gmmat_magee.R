library(data.table)
library(dplyr)
library(GMMAT)
library(MAGEE)
library(Matrix)
library(tidyverse)
source("helpers.R")

args <- commandArgs(trailingOnly = TRUE)

chrom <- args[1]
chrom <- as.character(chrom)
if(chrom == 23){
  chrom <- "X"
}

prot_gene_locs <- fread("04-ukb_gmmat_magee/time_proteins_to_replicate_genelocs.txt")

# select the proteins to test for this chromosome
protein_list <- prot_gene_locs %>% 
  filter(chr == chrom)

cat(paste0("Testing ", nrow(protein_list), " proteins for replication in UKB on chromsome ", chrom, "..."))

# Read in data 
dat <- fread_topmed("01-data_preparation/ukb/olink_longitudinal_subjects_prot_data.txt.gz") 
covars <- fread_topmed("01-data_preparation/ukb/olink_longitudinal_subjects_covariates.txt")

run_protein <- function(protein_gene, chrom) {

       protein <- str_split_i(protein_gene, "_", 1) # Get OlinkID
       bgen_file <- paste0("/users/m/g/mgillman/ukb_bgen/cis_bgen_chr", chrom, "/", protein_gene, "_cis.bgen")
       if(chrom == "X") {
         bgen.samplefile <- "/proj/yunligrp/ukbiobank/genetics/data/imputed_v3/data/ukb25953_imp_chrX_v3_s486743.sample"
       } else { 
         bgen.samplefile <- paste0("/proj/yunligrp/ukbiobank/genetics/data/imputed_v3/data/ukb22783_imp_chr22_v3_s487395.sample")
         }
       outfile <- paste0("04-ukb_gmmat_magee/results/time_interaction/chr", chrom, "_", protein_gene, "_cis.txt")
       
       # merge covariates with npx
       df <- dat %>%
         filter(OlinkID == protein) %>%
         left_join(covars, by = c("eid" = "f.eid", "ins_index", "Batch"))
       
       # Fit null model 
       #formula <- paste0("NPX_INVN ~ sex + age + Batch + genotype_axiom ", paste(paste0("pc", 1:10, "_AVG"), collapse = " + "))
       formula <- paste0("NPX_INVN ~ sex + baseline_age + time_since_baseline + genotype_axiom + ", paste(paste0("Batch_", 2:7), collapse = " + "), " + ", paste(paste0("pc", 1:10), collapse = " + "), " + ", paste(colnames(df)[27:43], collapse = " + "))
       interaction <- "time_since_baseline"
       random.slope <- "time_since_baseline"
       id <- "eid"
       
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
  writeLines(failed, paste0("04-ukb_gmmat_magee/results/time_interaction/chr", chrom, "_failed_proteins.txt"))
  cat(length(failed), "of", nrow(protein_list), "proteins failed on chr", chrom, "\n")
} else {
  cat("All proteins on chr", chrom, "completed successfully\n")
}

#  save the full results df (success + failure + error messages) for later inspection
write_delim(results_df, paste0("04-ukb_gmmat_magee/results/time_interaction/chr", chrom, "_run_summary.txt"), delim = "\t")

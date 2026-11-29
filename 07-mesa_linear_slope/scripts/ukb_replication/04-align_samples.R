#!/usr/bin/env Rscript
suppressPackageStartupMessages(library(data.table))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) stop("Usage: align_samples.R <pheno.bed> <covars.txt>")
pheno_file <- args[1]
covar_file <- args[2]

read_tab <- function(f) {
  data.table::fread(f, sep = "\t", header = TRUE, check.names = FALSE,
        na.strings = c("NA", "", "NaN", "nan"), data.table = FALSE)
}

pheno <- read_tab(pheno_file)
covar <- read_tab(covar_file)

pheno_samples <- names(pheno)[-(1:4)]   # cols 1-4 = chr/start/end/phenotype_id
covar_samples <- names(covar)[-1]       # col 1 = covariate ID

# samples with no NAs in each file
pheno_ok <- pheno_samples[colSums(is.na(pheno[, pheno_samples, drop = FALSE])) == 0]
covar_ok <- covar_samples[colSums(is.na(covar[, covar_samples, drop = FALSE])) == 0]

# samples present and complete in BOTH files (order follows the phenotype file)
keep <- intersect(pheno_ok, covar_ok)

cat(sprintf("Samples: %d pheno, %d covars -> %d kept (%d dropped)\n",
            length(pheno_samples), length(covar_samples), length(keep),
            length(union(pheno_samples, covar_samples)) - length(keep)))

if (length(keep) == 0) {
  message("No samples left after filtering")
  quit(status = 2)
}

# subset and put columns in identical order in both files
pheno_out <- pheno[, c(names(pheno)[1:4], keep), drop = FALSE]
covar_out <- covar[, c(names(covar)[1], keep), drop = FALSE]

fwrite(pheno_out, pheno_file, sep = "\t", quote = FALSE, na = "NA")
fwrite(covar_out, covar_file, sep = "\t", quote = FALSE, na = "NA")
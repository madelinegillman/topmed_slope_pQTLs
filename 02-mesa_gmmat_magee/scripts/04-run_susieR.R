#!/usr/bin/env Rscript
args = commandArgs(trailingOnly=TRUE)
# args[1] = chr
library(susieR)
library(Matrix)
library(data.table)
library(tidyverse)
library(bitops)
source("helpers.R")
set.seed(1)

chrom <- args[1]
if(chrom == 23){
  chrom <- "X"
}
out_dir <- "02-mesa_gmmat_magee/results/time_interaction/susie/"

# Get list of signals we can fine-map
sig_proteins <- fread("02-mesa_gmmat_magee/results/time_interaction_sig_proteins.txt") %>%
  filter(CHR == chrom & P_Value_Interaction < 5e-8) %>%
  mutate(protein = paste0(OlinkID, "_", gene)) %>%
  distinct(protein)

cat(paste0("Fine-mapping ", nrow(sig_proteins), " signals on chromosome ", chrom, "..."))

susie_results_summary <- data.frame(protein = sig_proteins$protein, susie_result_status = NA)
for(i in 1:nrow(sig_proteins)){
  
  p <- sig_proteins[i,]$protein
  cat(paste0("Now working on ", p, "\n"))
  
  # Get sumstats for this protein-gene
  sumstat <- fread(paste0("02-mesa_gmmat_magee/results/time_interaction/chr", chrom, "_", p, "_cis.txt"), na.strings=getOption("NaN","NA")) %>%
    filter(!is.na(`Beta_G-time_since_baseline`) & !is.na(P_Value_Marginal)) # removing SNPs that weren't tested due to low MAC/MAF
  N <- max(sumstat$N_Samples)

  # Get LD matrix
  sumstat %>%
    select(RSID) %>%
    write_delim_topmed(paste0("02-mesa_gmmat_magee/data/temp_snps_to_extract_chr", chrom, ".txt"), delim = "\t", col_names = F)
  
  # Correlation matrix
  bfile <- paste0("/users/m/g/mgillman/mesa_wgs/bed/topmed.freeze.10b.chr", chrom, ".n7872.MESA.pass")
  plink_command <- paste(
    " --bfile ", bfile,
    "--allow-extra-chr --extract ", paste0("/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/02-mesa_gmmat_magee/data/temp_snps_to_extract_chr", chrom, ".txt"),
    "--keep /proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_UNRELATED.txt",
    "--keep-allele-order --r square gz --write-snplist",
    "--out", file.path(paste0("/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/02-mesa_gmmat_magee/data/temp_mesa_ld_matrix_chr", chrom)),
    sep = " "
  )
  plink_path <- "/nas/longleaf/apps/plink/1.90b3/bin/plink"
  # Run the command
  system2(plink_path, plink_command)
  
  # Read in LD matrix
  ld_m <- as.matrix(fread_topmed(paste0("02-mesa_gmmat_magee/data/temp_mesa_ld_matrix_chr", chrom, ".ld.gz")))
  snps <- fread_topmed(paste0("02-mesa_gmmat_magee/data/temp_mesa_ld_matrix_chr", chrom, ".snplist"), header = F)
  rownames(ld_m) <- snps$V1
  colnames(ld_m) <- snps$V1
  # reorder sumstats to match ld_m exactly
  sumstat <- sumstat[match(snps$V1, sumstat$RSID), ]
  
  if(any(is.na(ld_m))) {
    print("WARNING! NAs in LD matrix, removing SNPs from LD matrix and sumstats.")
    bad <- which(rowSums(is.na(ld_m)) > 0)
    bad_snps <- colnames(ld_m)[bad]   # capture the SNP names before removing them
    
    message(paste0(length(bad_snps), "Look into LD matrix; SNPs w/ NAs:\n"))
    message(bad_snps)
  }
  # Run susie
  for(l in c(10:20)){
    
        fitted_rss1 <- tryCatch({susie_rss(bhat = sumstat$`Beta_G-time_since_baseline`, shat = sumstat$`SE_Beta_G-time_since_baseline`, n = N, R = ld_m, L = l, min_abs_corr = 0.5, estimate_residual_variance = TRUE, var_y = 1)},
                             error=function(cond) {return(NA)})

    if(fitted_rss1[["converged"]] && !is.na(fitted_rss1[1])){
      break
    }
  }
  if(identical(fitted_rss1, NA)) {
    susie_results_summary[susie_results_summary$protein == p, "susie_result_status"] <- "susie_rss returned NA"
    next
  }
  if(!fitted_rss1[["converged"]]){
    message(paste(p,"still failed to converge with max signal = 20"))

  }else{
    message(paste(p,"converged with max signal =", l))
  }
  # If it converges and has SNPs in credible set, write files
  if(fitted_rss1[["converged"]] && !is.null(summary(fitted_rss1)[[2]][,5])) {
    susie_results_summary[susie_results_summary$protein == p, "susie_result_status"] <- "converged with coverage = 0.95"
    cs <- summary(fitted_rss1)[[2]][,5]
    index <- as.numeric(unlist(strsplit(cs,',')))
    selected <- sumstat[index,]
    selected$index <- index
    selected$coverage <- 0.95
    out <- left_join(selected, summary(fitted_rss1)$vars, c("index"="variable")) %>%
      mutate(OlinkID_gene = p) %>%
      relocate(OlinkID_gene)

    write_delim(out, paste0(out_dir, "chr", chrom, "_", p, "_CS.txt"), delim = "\t")
  } 
  
  # If it converges but no SNPs in credible set, try out lower coverages 
  if(fitted_rss1[["converged"]] && is.null(summary(fitted_rss1)[[2]][,5])) {
    # Try out lower coverages if it did not converge
    print("no credible sets, trying lower coverage")
    for(j in c(0.9, 0.85, 0.8, 0.75, 0.7)) {
      print(j)
      fitted_rss2 <- susie_rss(bhat = sumstat$`Beta_G-time_since_baseline`, 
                               shat = sumstat$`SE_Beta_G-time_since_baseline`, 
                               n = N, R = ld_m, L = l, var_y = 1, min_abs_corr = 0.5, 
                               estimate_residual_variance = TRUE,
                               coverage = j)
      if(!is.null(summary(fitted_rss2)[[2]][,5])) {
        print(paste0("susie converged with j = ", j))
        
        # Plots for visual confirmation if lower coverage results in a credible set
        pdf(paste0(out_dir, "plots/", p, ".pdf"), width = 11, height = 10.5)
        susie_plot(fitted_rss1,y = "PIP", add_legend = TRUE, main = paste0(p, " with coverage = 0.95"))
        susie_plot(fitted_rss2,y = "PIP", add_legend = TRUE, main = paste0(p, " with coverage = ", j))
        colnames(ld_m) <- sumstat$RSID
        rownames(ld_m) <- sumstat$RSID
        lead_snp <- sumstat %>% slice_min(P_Value_Interaction, with_ties = F) 
        ld_new <- data.frame(r = ld_m[,lead_snp$RSID]) 
        ld_new$RSID <- rownames(ld_new)
        sumstat_new <- left_join(sumstat, ld_new, by = "RSID")
        p2 <- ggplot(sumstat_new, aes(POS, -log10(P_Value_Interaction), fill = r^2)) +
          geom_point(size = 3, alpha = 0.85, shape = 21, color = "black") +
          geom_hline(yintercept = -log10(5e-8)) +
          theme_bw(base_size = 14) +
          scale_fill_distiller(palette = "Spectral") +
          labs(title = paste0(p, " (chr", chrom, ")"))
        print(p2)
        dev.off()
        
        # Get credible sets and save file
        susie_results_summary[susie_results_summary$protein == p, "susie_result_status"] <- paste0("converged with coverage = ", j)
        cs <- summary(fitted_rss2)[[2]][,5]
        index <- as.numeric(unlist(strsplit(cs,',')))
        selected <- sumstat[index,]
        selected$index <- index
        selected$coverage <- j
        out <- left_join(selected, summary(fitted_rss2)$vars, c("index"="variable")) %>%
          mutate(OlinkID_gene = p) %>%
          relocate(OlinkID_gene)
        write_delim(out, paste0(out_dir, "chr", chrom, "_", p, "_CS.txt"), delim = "\t")
        break
      } }
    # After trying all lower coverages, no credible set
    if(is.null(summary(fitted_rss2)[[2]][,5])){ 
      susie_results_summary[susie_results_summary$protein == p, "susie_result_status"] <- paste0("converged: ", fitted_rss1[["converged"]], ". Did not converge with coverage ", j)
      
      colnames(ld_m) <- sumstat$RSID
      rownames(ld_m) <- sumstat$RSID
      lead_snp <- sumstat %>% slice_min(P_Value_Interaction, with_ties = F) 
      ld_new <- data.frame(r = ld_m[,lead_snp$RSID]) 
      ld_new$RSID <- rownames(ld_new)
      sumstat_new <- left_join(sumstat, ld_new, by = "RSID")
      pdf(paste0(out_dir, "plots/", p, ".pdf"), width = 11, height = 10.5)
      p2 <- ggplot(sumstat_new, aes(POS, -log10(P_Value_Interaction), fill = r^2)) +
        geom_point(size = 3, alpha = 0.85, shape = 21, color = "black") +
        geom_hline(yintercept = -log10(5e-8)) +
        theme_bw(base_size = 14) +
        scale_fill_distiller(palette = "Spectral") +
        labs(title = paste0(p, " (chr", chrom, ")"))
      print(p2)
      dev.off()
    }
  } 
  
  # Remove temp LD matrix and SNP list
  ld_fname <- paste0("/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/02-mesa_gmmat_magee/data/temp_mesa_ld_matrix_chr", chrom, ".ld.gz")
  ld_snplist_fname <- paste0("/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/02-mesa_gmmat_magee/data/temp_mesa_ld_matrix_chr", chrom, ".snplist")
  snplist_fname <-  paste0("/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/02-mesa_gmmat_magee/data/temp_snps_to_extract_chr", chrom, ".txt")
  system2("rm", ld_fname)
  system2("rm", ld_snplist_fname)
  system2("rm", snplist_fname)
  
}

write_delim(susie_results_summary, paste0(out_dir, "chr",  chrom,  "_susie_results_summary.txt"), delim = "\t" )

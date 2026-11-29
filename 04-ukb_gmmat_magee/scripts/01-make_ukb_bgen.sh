#!/bin/bash

#SBATCH --job-name make_ukb_bgen
#SBATCH -N 1
#SBATCH -t 03:00:00
#SBATCH --mem=64g
#SBATCH --array=1-22
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mgillman@email.unc.edu

module load plink

cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/

CHR=$SLURM_ARRAY_TASK_ID
BGEN_FILE="/proj/yunligrp/ukbiobank/genetics/data/imputed_v3/data/ukb_imp_chr${CHR}_v3"
PROTEIN_LIST="04-ukb_gmmat_magee/time_proteins_to_replicate_genelocs.txt"
TMP_DIR=/users/m/g/mgillman/ukb_bgen/cis_bgen_chr${CHR}
mkdir -p $TMP_DIR

# filter chr rows from protein list, skip header
awk -F'\t' -v chr="$CHR" 'NR > 1 && $12 == chr {print $11, $12, $13, $14}' OFS='\t' "$PROTEIN_LIST" |
  while IFS=$'\t' read -r OlinkID_gene_name chr start end; do
    from_bp=$((start - 1000000))
    to_bp=$((start + 1000000))
    
    out_bgen=${TMP_DIR}/${OlinkID_gene_name}_cis.bgen
    # zero-pad chromosome to 2 digits for bgenix range string (matches BGEN file's internal coding)
    chr_padded=$(printf "%02d" "$chr")
    
    #/proj/raffieldlab/users/mgillman/tools/bgen_v1.1.4-Ubuntu16.04-x86_64/bgenix -g "$BGEN_FILE.bgen" -incl-range ${chr_padded}:${from_bp}-${to_bp} > $out_bgen
    
    plink2 \
      --bgen $out_bgen ref-last \
      --keep /proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/01-data_preparation/ukb/olink_longitudinal_subjects.txt \
      --sample /proj/yunligrp/ukbiobank/genetics/data/imputed_v3/data/ukb22783_imp_chr22_v3_s487395.sample \
      --maf 0.05 \
      --export bgen-1.2 \
      --out ${TMP_DIR}/${OlinkID_gene_name}_cis_filtered \
      --allow-misleading-out-arg
      
done

echo "Filtering done for chr${CHR}, files in $TMP_DIR"

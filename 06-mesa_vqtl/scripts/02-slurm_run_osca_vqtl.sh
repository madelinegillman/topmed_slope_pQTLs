#!/bin/bash
#SBATCH --job-name mesa_vqtl
#SBATCH --mem=32g
#SBATCH --time=02:00:00
#SBATCH --array=1-22
#SBATCH --mail-type=BEGIN,FAIL,END
#SBATCH --mail-user=mgillman@unc.edu # send-to address

module load plink

cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/06-mesa_vqtl

if [ ${SLURM_ARRAY_TASK_ID} == "23" ]
then
	CHR="X"
else
	CHR=${SLURM_ARRAY_TASK_ID}
fi

PROTEIN_LIST="proteins_to_test.txt"
BGEN_DIR=/users/m/g/mgillman/mesa_bgen/cis_bgen_chr${CHR}

# Run vQTL analysis for each protein
awk -F'\t' -v chr="$CHR" 'NR > 1 && $7 == chr {print $4, $7, $8, $9}' OFS='\t' "$PROTEIN_LIST" |
while IFS=$'\t' read -r OlinkID_gene_name chr start end; do
  echo "Processing protein: $OlinkID_gene_name"
  bgen=${BGEN_DIR}/${OlinkID_gene_name}_cis_filtered.bgen
  sample=${BGEN_DIR}/${OlinkID_gene_name}_cis_filtered.sample
  # Create results directory
  mkdir results/${OlinkID_gene_name}
  # Make the bed file
  plink2 --bgen $bgen ref-first --sample $sample --make-bed --out ${BGEN_DIR}/${OlinkID_gene_name}_cis_filtered_tmp

  /proj/raffieldlab/users/mgillman/tools/osca-0.46.1-linux-x86_64/osca --vqtl \
    --bfile ${BGEN_DIR}/${OlinkID_gene_name}_cis_filtered_tmp \
    --pheno /proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/06-mesa_vqtl/data/${OlinkID_gene_name}_residuals.phen  \
    --vqtl-mtd 2 \
    --thread-num 24 \
    --maf 0.05 \
    --out results/${OlinkID_gene_name}/chr${CHR}_${OlinkID_gene_name}
  #gzip results/${OlinkID_gene_name}/chr${CHR}*
  
  # Remove the tmp plink
  rm ${BGEN_DIR}/${OlinkID_gene_name}_cis_filtered_tmp*
done 

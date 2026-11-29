#!/bin/bash

#SBATCH --job-name make_cardia_bgen
#SBATCH -N 1
#SBATCH -t 00:15:00
#SBATCH --mem=64g
#SBATCH --array=1-23
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mgillman@email.unc.edu

cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/
  
CHR=$SLURM_ARRAY_TASK_ID
PLINK_PREFIX="/users/m/g/mgillman/cardia_jhs_mesa_wgs/topmed.freeze.10b.chr${CHR}.CARDIA.JHS.MESA.pass"
BGEN_FILE="/users/m/g/mgillman/cardia_bgen/topmed.freeze.10b.chr${CHR}.CARDIA.JHS.MESA"
PROTEIN_LIST="03-cardia_gmmat_magee/time_proteins_to_replicate_genelocs.txt"
TMP_DIR=/users/m/g/mgillman/cardia_bgen/cis_bgen_chr${CHR}
mkdir -p $TMP_DIR

module load plink 

# --- Step 1: convert PLINK (bed/bim/fam) to BGEN, if not already done ---
#if [ ! -f "$BGEN_FILE" ]; then
#echo "Converting chr${CHR} PLINK files to BGEN..."
#plink2 --bfile "$PLINK_PREFIX" \
#  --export bgen-1.2 \
#  --out "${BGEN_FILE%.bgen}" \
  #--threads $SLURM_CPUS_PER_TASK
  # plink2 --export bgen-1.2 writes ${BGEN_FILE%.bgen}.bgen and .sample automatically
#fi


# make sure the bgen is indexed once (skip if .bgi already exists)
#if [ ! -f "${BGEN_FILE}.bgi" ]; then
#  /proj/raffieldlab/users/mgillman/tools/bgen_v1.1.4-Ubuntu16.04-x86_64/bgenix -g "$BGEN_FILE.bgen" -index
#fi

# filter chr rows from protein list, skip header
awk -F'\t' -v chr="$CHR" 'NR > 1 && $14 == chr {print $11, $14, $15, $16}' OFS='\t' "$PROTEIN_LIST" |
  while IFS=$'\t' read -r OlinkID_gene_name chr start end; do
    echo ${OlinkID_gene_name}
    from_bp=$((start - 1000000))
    to_bp=$((start + 1000000))
    out_bgen=${TMP_DIR}/${OlinkID_gene_name}_cis.bgen
    
    /proj/raffieldlab/users/mgillman/tools/bgen_v1.1.4-Ubuntu16.04-x86_64/bgenix -g "$BGEN_FILE.bgen" -incl-range ${chr}:${from_bp}-${to_bp} > $out_bgen
    
    plink2 \
      --bgen $out_bgen ref-last \
      --keep /proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/01-data_preparation/cardia/plink2.king.cutoff.in.id \
      --sample /users/m/g/mgillman/cardia_bgen/topmed.freeze.10b.chr${CHR}.CARDIA.JHS.MESA.sample \
      --maf 0.05 \
      --export bgen-1.2 \
      --out ${TMP_DIR}/${OlinkID_gene_name}_cis_filtered \
      --allow-misleading-out-arg
done

echo "Filtering done for chr${CHR}, files in $TMP_DIR"

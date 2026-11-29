#!/bin/bash

#SBATCH --job-name make_mesa_bgen
#SBATCH -N 1
#SBATCH -t 00:45:00
#SBATCH --mem=64g
#SBATCH --array=1-23
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mgillman@email.unc.edu

module load plink

cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/

CHR=$SLURM_ARRAY_TASK_ID
BGEN_FILE="/users/m/g/mgillman/mesa_bgen/topmed.freeze.10b.chr${CHR}.n7872.MESA.pass.bgen"
PROTEIN_LIST="/proj/topmed/users/mgillman/data/MESA/proteomics/OlinkExplore3k_protein_geneloc_key.txt"
TMP_DIR=/users/m/g/mgillman/mesa_bgen/cis_bgen_chr${CHR}
mkdir -p $TMP_DIR

# make sure the bgen is indexed once (skip if .bgi already exists)
if [ ! -f "${BGEN_FILE}.bgi" ]; then
    /proj/raffieldlab/users/mgillman/tools/bgen_v1.1.4-Ubuntu16.04-x86_64/bgenix -g $BGEN_FILE -index
fi

# filter chr rows from protein list, skip header
awk -F'\t' -v chr="$CHR" 'NR > 1 && $7 == chr {print $4, $7, $8, $9}' OFS='\t' "$PROTEIN_LIST" |
while IFS=$'\t' read -r OlinkID_gene_name chr start end; do
    from_bp=$((start - 1000000))
    to_bp=$((start + 1000000))
    #echo ${OlinkID_gene_name}
    out_bgen=${TMP_DIR}/${OlinkID_gene_name}_cis.bgen

    /proj/raffieldlab/users/mgillman/tools/bgen_v1.1.4-Ubuntu16.04-x86_64/bgenix -g $BGEN_FILE -incl-range ${chr}:${from_bp}-${to_bp} > $out_bgen
    
    plink2 \
    --bgen $out_bgen ref-last \
    --keep /proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/01-data_preparation/mesa/olink_march_2025_longitudinal_subjects_UNRELATED.txt \
    --sample /users/m/g/mgillman/mesa_bgen/topmed.freeze.10b.chr${CHR}.n7872.MESA.pass.sample \
    --maf 0.05 \
    --export bgen-1.2 \
    --out ${TMP_DIR}/${OlinkID_gene_name}_cis_filtered \
    --allow-misleading-out-arg # --split-par hg38
done

echo "Filtering done for chr${CHR}, files in $TMP_DIR"

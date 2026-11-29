#!/bin/bash
#SBATCH -p a100-gpu,l40-gpu
#SBATCH --job-name cardia_baseline_adj_tensorqtl
#SBATCH --qos=gpu_access 
#SBATCH --gres=gpu:1
#SBATCH -t 03:00:00
#SBATCH --mem=32g
#SBATCH --array=1-23
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mgillman@email.unc.edu


module load python
module load r

if [ ${SLURM_ARRAY_TASK_ID} == "23" ]
then
	CHR="X"
else
	CHR=${SLURM_ARRAY_TASK_ID}
fi


cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope

mkdir results/cardia_replication/baseline_adj/chr${CHR}
mkdir results/cardia_replication/baseline_adj/chr${CHR}/sumstats

PHENO_FILE="/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope/data/cardia_baseline_adj_linear_slopes.bed"
COVARS_FILE="/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope/data/cardia_olink_covariates_with_exam1_prot_for_tensorqtl.txt"
GENOTYPE_FILE="/users/m/g/mgillman/cardia_jhs_mesa_wgs/topmed.freeze.10b.chr${CHR}.CARDIA.JHS.MESA.pass"
PROTEIN_LIST="/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope/data/chr${CHR}_cardia_replication_baseline_adj_OlinkID_gene_names_list.txt"  
TMP_DIR="/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope/tmp"
#mkdir -p "$OUTPUT_DIR"
#protein_gene="OID20049_NPPB"
N_FILE="results/cardia_replication/baseline_adj/chr${CHR}/chr${CHR}_phenotype_N.tsv"
mkdir -p "$(dirname "$N_FILE")"
printf "protein_gene\tchr\tN\n" > "$N_FILE"

while read -r protein_gene; do

    echo "Processing: $protein_gene"

    TMP_COVARS="${TMP_DIR}/chr${CHR}_${protein_gene}_cardia_covars.txt"
    TMP_PHENO="${TMP_DIR}/chr${CHR}_${protein_gene}_cardia_pheno.bed"
    OUTPUT_FNAME="results/cardia_replication/baseline_adj/chr${CHR}/sumstats/chr${CHR}_${protein_gene}_cardia_slope_baseline_adj_cis_nominal"
    PARQUET="${OUTPUT_FNAME}.cis_qtl_pairs.${CHR}.parquet"

    # --- Build protein-specific covariates file: header + first 12 data rows + matching row ---
    awk -F'\t' -v OFS='\t' -v protein="${protein_gene}_visit1" '
        NR == 1 { print; next }                # header (sample IDs)
        NR >= 2 && NR <= 13 { print; next }     # first 12 covariate rows
        $1 == protein { print }                 # protein-specific covariate row
    ' "$COVARS_FILE" > "$TMP_COVARS"

    # --- Build protein-specific phenotype file: header + matching row (col 4 = phenotype_id) ---
    awk -F'\t' -v OFS='\t' -v protein="$protein_gene" '
        NR == 1 { print; next }
        $4 == protein { print }
    ' "$PHENO_FILE" > "$TMP_PHENO"

    # sanity check: make sure both temp files actually got a data row, not just a header
    n_covar_rows=$(($(wc -l < "$TMP_COVARS") - 1))
    n_pheno_rows=$(($(wc -l < "$TMP_PHENO") - 1))

    if [ "$n_pheno_rows" -eq 0 ]; then
        echo "WARNING: no phenotype row found for $protein_gene, skipping"
        continue
    fi

    echo "  $n_covar_rows covariate rows, $n_pheno_rows phenotype row(s)"
    
    # Remove subjects with NAs for any phenotypes or covariates
    if ! Rscript scripts/cardia_replication/04-align_samples.R "$TMP_PHENO" "$TMP_COVARS" < /dev/null; then
      echo "WARNING: no usable samples for $protein_gene after NA filtering, skipping"
      continue
    fi
    
    # Save sample size to file
    N=$(head -1 "$TMP_PHENO" | awk -F'\t' '{print NF - 4}')
    printf "%s\t%s\t%s\n" "$protein_gene" "$CHR" "$N" >> "$N_FILE"

    python3 -m tensorqtl "${GENOTYPE_FILE}" "${TMP_PHENO}" "${OUTPUT_FNAME}" \
        --covariates "${TMP_COVARS}" --mode cis_nominal --maf_threshold 0.05
        
done < "$PROTEIN_LIST"

# clean up
rm $TMP_DIR/chr${CHR}_*_covars.txt
rm $TMP_DIR/chr${CHR}_*_pheno.bed

echo "All proteins on chromosome ${CHR} processed."
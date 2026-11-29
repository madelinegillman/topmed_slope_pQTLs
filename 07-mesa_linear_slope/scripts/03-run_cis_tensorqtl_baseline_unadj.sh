#!/bin/bash
#SBATCH -p a100-gpu,l40-gpu
#SBATCH --qos=gpu_access 
#SBATCH --gres=gpu:1
#SBATCH -t 10:00:00
#SBATCH --mem=32g
#SBATCH --array=1
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mgillman@email.unc.edu

module load python

if [ ${SLURM_ARRAY_TASK_ID} == "23" ]
then
	CHR="X"
else
	CHR=${SLURM_ARRAY_TASK_ID}
fi


cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope
mkdir results/baseline_unadj/chr${CHR}
mkdir results/baseline_unadj/chr${CHR}/sumstats
mkdir results/baseline_unadj/chr${CHR}/susie
PROTEIN_LIST="/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope/data/chr${CHR}_OlinkID_gene_names_list.txt"  
PHENO_FILE="/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope/data/MESA_Olink3k_12232024_linear_slopes.bed"
COVARS_FILE="/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope/data/mesa_olink_march_2025_covariates_for_tensorqtl.txt"
GENOTYPE_FILE="/users/m/g/mgillman/mesa_wgs/bed/topmed.freeze.10b.chr${CHR}.n7872.MESA.pass"
#OUTPUT_FNAME="results/baseline_unadj/chr${CHR}_mesa_slope_cis_nominal"
TMP_DIR="/proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/07-mesa_linear_slope/tmp"
N_FILE="results/baseline_unadj/chr${CHR}_phenotype_N.tsv"

while read -r protein_gene; do

    echo "Processing: $protein_gene"

    TMP_COVARS="${TMP_DIR}/chr${CHR}_${protein_gene}_covars.txt"
    TMP_PHENO="${TMP_DIR}/chr${CHR}_${protein_gene}_pheno.bed"
    OUTPUT_FNAME="results/baseline_unadj/chr${CHR}/sumstats/chr${CHR}_${protein_gene}_mesa_slope_cis_nominal"
    PARQUET="${OUTPUT_FNAME}.cis_qtl_pairs.${CHR}.parquet"

    # --- Build protein-specific covariates file: header + first 18 data rows  ---
    awk -F'\t' -v OFS='\t' -v protein="${protein_gene}_visit1" '
        NR == 1 { print; next }                # header (sample IDs)
        NR >= 2 && NR <= 19 { print; next }     # first 18 covariate rows
    ' "$COVARS_FILE" > "$TMP_COVARS"

    # --- Build protein-specific phenotype file: header + matching row (col 4 = phenotype_id) ---
    awk -F'\t' -v OFS='\t' -v protein="$protein_gene" '
        NR == 1 { print; next }
        $4 == protein { print }
    ' "$PHENO_FILE" > "$TMP_PHENO"

    # sanity check: make sure both temp files actually got a data row, not just a header
    n_covar_rows=$(($(wc -l < "$TMP_COVARS") - 1))
    n_pheno_rows=$(($(wc -l < "s$TMP_PHENO") - 1))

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
        --covariates "${TMP_COVARS}" --mode cis_nominal 
        
    # Run susie
        # --- skip proteins with no genome-wide significant nominal hits ---
    if [ ! -f "$PARQUET" ]; then
        echo "  $protein_gene: no nominal parquet found, skipping"
        continue
    fi

    python3 scripts/04-check_signif.py "$PARQUET" 5e-8 < /dev/null
    status=$?

    if [ "$status" -eq 10 ]; then
        echo "  $protein_gene: no variants with pval_nominal < 5e-8, skipping SuSiE"
        continue
    elif [ "$status" -ne 0 ]; then
        echo "  $protein_gene: error reading parquet (exit $status), skipping"
        continue
    fi
    
    SUSIE_OUTPUT_FNAME="results/baseline_unadj/chr${CHR}/susie/chr${CHR}_${protein_gene}_mesa_slope_cis_nominal_susie"

    python3 -m tensorqtl "${GENOTYPE_FILE}" "${TMP_PHENO}" "${SUSIE_OUTPUT_FNAME}" \
      --cis_output "${OUTPUT_FNAME}.cis_qtl_pairs.${CHR}.parquet" \
      --covariates "${TMP_COVARS}" --mode cis_susie --seed 1234 --maf_threshold 0.05

done < "$PROTEIN_LIST"

# clean up
rm $TMP_DIR/chr${CHR}_*_covars.txt
rm $TMP_DIR/chr${CHR}_*_pheno.bed

echo "All proteins on chromosome ${CHR} processed."



#python3 -m tensorqtl "${GENOTYPE_FILE}" "${PHENO_FILE}" "${OUTPUT_FNAME}" \
#        --covariates "${COVARS_FILE}" --mode cis_nominal --maf_threshold 0.05


# Run susie
#GENOTYPE_FILE="/users/m/g/mgillman/mesa_wgs/bed/topmed.freeze.10b.chr${CHR}.n7872.MESA.pass"
#OUTPUT_FNAME="results/baseline_unadj/chr${CHR}_mesa_slope_cis_nominal_susie"

#python3 -m tensorqtl "${GENOTYPE_FILE}" "${PHENO_FILE}" "${OUTPUT_FNAME}" --cis_output #"results/baseline_unadj/chr${CHR}_mesa_slope_cis_nominal.cis_qtl_pairs.${CHR}.parquet" \
#    --covariates "${COVARS_FILE}" --mode cis_susie --seed 1234 --maf_threshold 0.05

#!/bin/bash

#SBATCH --job-name mesa-time-egfr-gmmat
#SBATCH -N 1
#SBATCH -t 03:00:00
#SBATCH --mem=32g
#SBATCH --array=1-23
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mgillman@email.unc.edu

module load r/4.5.0

cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/
 
CHR=$SLURM_ARRAY_TASK_ID
# "time_interaction", "age_interaction", "time_interaction_eGFR_adj"
ANALYSIS_TYPE="time_interaction_eGFR_adj"

Rscript /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/02-mesa_gmmat_magee/scripts/02-run_gmmat_magee.R ${CHR} ${ANALYSIS_TYPE}
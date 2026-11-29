#!/bin/bash

#SBATCH --job-name gmmat-time-cardia
#SBATCH -N 1
#SBATCH -t 00:30:00
#SBATCH --mem=32g
#SBATCH --array=1-23
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mgillman@email.unc.edu

module load r/4.5.0

cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/

CHR=$SLURM_ARRAY_TASK_ID

Rscript /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/03-cardia_gmmat_magee/scripts/02-run_gmmat_magee.R ${CHR}
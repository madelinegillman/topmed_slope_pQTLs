#!/bin/bash

#SBATCH --job-name mesa_susieR
#SBATCH -p general
#SBATCH -N 1
#SBATCH -t 02:00:00
#SBATCH --mem=32g
#SBATCH --array=16,19-20
#SBATCH -n 1
#SBATCH --mail-type=BEGIN,END,FAIL
#SBATCH --mail-user=mgillman@email.unc.edu

CHR=$SLURM_ARRAY_TASK_ID

module load r/4.5.0

# Make out directories
cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/

#mkdir 02-mesa_gmmat_magee/results/time_interaction/susie
#mkdir 02-mesa_gmmat_magee/results/time_interaction/susie/plots

Rscript 02-mesa_gmmat_magee/scripts/04-run_susieR.R ${CHR}

# ### awk 'FNR==1 && NR!=1 {next} {print}' chr*_*_CS.txt > all_CS.txt
#cd /proj/raffieldlab/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/02-mesa_gmmat_magee/results/time_interaction/susie
## awk 'FNR==1 && NR!=1 {next} {print}' chr*_susie_results_summary.txt > susie_results_summary.txt
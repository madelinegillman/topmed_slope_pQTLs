#!/bin/bash
#SBATCH --job-name king
#SBATCH -p general
#SBATCH -N 1
#SBATCH --mem=32g
#SBATCH -n 1
#SBATCH -t 1-
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=mgillman@unc.edu # send-to address

cd /proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/01-data_preparation/cardia/

# Input: plink files for chrom 1-23, filtered to include only CARDIA subjects

module load plink
plink2 -bfile /work/users/m/g/mgillman/cardia_wgs/topmed.freeze.10b.allchr.n3470.CARDIA.pass --make-king square --make-king-table 

# Prune related -- 2nd degree
plink2 -bfile /work/users/m/g/mgillman/cardia_wgs/topmed.freeze.10b.allchr.n3470.CARDIA.pass --keep olink_longitudinal_subjects.txt --king-cutoff-table /work/users/m/g/mgillman/cardia_wgs/plink2.kin0 0.0884

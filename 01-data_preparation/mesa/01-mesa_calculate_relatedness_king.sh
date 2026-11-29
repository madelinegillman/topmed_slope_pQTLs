#!/bin/bash
#SBATCH --job-name king
#SBATCH -p general
#SBATCH -N 1
#SBATCH --mem=32g
#SBATCH -n 1
#SBATCH -t 1-
#SBATCH --mail-type=FAIL,END
#SBATCH --mail-user=mgillman@unc.edu # send-to address

cd /proj/topmed/users/mgillman/projects/20251107_protein_qtl/protein_slope_qtl/01-data_preparation/mesa/

# Input: plink files for chrom 1-23, filtered to include only MESA subjects

module load plink
plink2 -bfile /work/users/m/g/mgillman/mesa_wgs/topmed.freeze.10b.allchr.n7872.MESA.pass --make-king square --make-king-table 

# Prune related -- 2nd degree
plink2 -bfile /work/users/m/g/mgillman/mesa_wgs/topmed.freeze.10b.allchr.n7872.MESA.pass --keep olink_march_2025_longitudinal_subjects.txt --king-cutoff-table plink2.kin0 0.0884

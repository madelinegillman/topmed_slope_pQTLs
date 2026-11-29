#!/bin/bash
#SBATCH --job-name mesa-grm
#SBATCH -p general
#SBATCH -N 1
#SBATCH --mem=64g
#SBATCH -n 1
#SBATCH -t 1-
#SBATCH --mail-type=BEGIN,FAIL,END
#SBATCH --mail-user=mgillman@unc.edu 

module load plink
cd /users/m/g/mgillman/mesa_wgs/bed

# common, well-genotyped, biallelic autosomal SNPs, then LD pruning
plink2 --bfile topmed.freeze.10b.allchr.n7872.MESA.pass \
       --autosome \
       --snps-only just-acgt \
       --max-alleles 2 \
       --maf 0.01 \
       --geno 0.05 \
       --hwe 1e-6 \
       --indep-pairwise 1000 50 0.1 \
       --threads 8 \
       --out grm/pruned

# GRM from the pruned set, written as a square text matrix
plink2 --bfile topmed.freeze.10b.allchr.n7872.MESA.pass \
       --extract grm/pruned.prune.in \
       --make-rel square \
       --threads 8 \
       --out grm/mesa_grm
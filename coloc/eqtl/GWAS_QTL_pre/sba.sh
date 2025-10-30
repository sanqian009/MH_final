#!/bin/bash
#SBATCH -J qtl_intervals
#SBATCH -p LiuLiHe
#SBATCH --cpus-per-task=64
#SBATCH -o ./log/%x-%j.o
#SBATCH -e ./log/%x-%j.e

# conda init
# conda activate r_gwas
Rscript 01_test.R
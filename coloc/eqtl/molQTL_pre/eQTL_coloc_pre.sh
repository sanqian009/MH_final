#!/bin/bash
#SBATCH --job-name eQTL_coloc
#SBATCH --partition LiuLiHe
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=1
#SBATCH -o   log/%x_%j.o
#SBATCH -e   log/%x_%j.e

Rscript eQTL_coloc_pre.R

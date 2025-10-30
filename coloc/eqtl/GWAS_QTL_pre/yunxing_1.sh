#! /bin/bash
#SBATCH --job-name tissue_coloc_1e-5
#SBATCH --partition LiuLiHe
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=64
##SBATCH --nodelist=r02c08n04
#SBATCH --mem=256G
#SBATCH -o  %x_%j.o
#SBATCH -e  %x_%j.e
# conda activate r_gwas

cat tissue.txt | while read id
do
Rscript coloc_ok.R \
	-g /work/home/ztron/muhongmei/mh_genomic_22329/GWAS/rMVP/hcpanel/coloc/coloc_gwas_1e-5_pre \
	-b /work/home/ztron/muhongmei/mh_genomic_22329/GWAS/rMVP/hcpanel/coloc/molQTL/eQTL/tissue/${id}_coloc.bed \
	-r /work/home/ztron/muhongmei/mh_genomic_22329/GWAS/rMVP/hcpanel/coloc/results/result_eqtl_1e-5 \
	-n ${id} \
	-m 10 \
	-p 0.8 \
	-c 10 \
	-s _coloc.bed
done

#!/bin/bash
#SBATCH --job-name=gwas_distance_1e-5
#SBATCH --partition=LiuLiHe
#SBATCH --nodes=1
#SBATCH --tasks-per-node=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=32G
#SBATCH -o %x_%j.o
#SBATCH -e %x_%j.e

# 设置工作目录和路径
GWAS_dir="/work/home/ztron/muhongmei/mh_genomic_22329/GWAS/rMVP/hcpanel/result_pc3_005/del_info09_result/gwas_rmvp_result_all"
QTL_dir="/work/home/ztron/muhongmei/mh_genomic_22329/GWAS/rMVP/hcpanel/coloc/pre_QTL/QTL_all_indfo09"
OUTPUT_DIR="/work/home/ztron/muhongmei/mh_genomic_22329/GWAS/rMVP/hcpanel/coloc/coloc_gwas_all_snp_info09"

# 创建输出目录
mkdir -p "${OUTPUT_DIR}" || { echo "Failed to create output directory"; exit 1; }

# 记录开始时间
echo "Job started at: $(date)"
echo "Processing GWAS file: ${GWAS_file}"
echo "Using QTL intervals from: ${QTL_file}"
echo "Output directory: ${OUTPUT_DIR}"

# 从文件名提取表型名称 (如 hypothalamus_MEplum_pc2)
PHE=$(basename "${QTL_file}" | sed 's/_1e-5QTL_intervals_filter.txt//')
    
# 初始化计数器
QTL_COUNT=0
EMPTY_COUNT=0
    
# 处理每个QTL区间
while read -r CHR START END _; do
    # 跳过表头和非数据行
    if [[ "${CHR}" == "Chromosome" || -z "${CHR}" ]]; then
        continue
    fi
        
    # 生成输出文件名 (如 hypothalamus_MEplum_QTL1_1000_2000_coloc.bed)
    OUTPUT_FILE="${OUTPUT_DIR}/${PHE}_QTL${CHR}_${START}_${END}_coloc.bed"
        
    echo "  Processing QTL: Chr${CHR}:${START}-${END}"
    echo "  Output file: ${OUTPUT_FILE}"
        
    # 使用awk提取GWAS结果中匹配的SNP
    awk -F',' -v chr="$CHR" -v start="$START" -v end="$END" '
        BEGIN{OFS="\t"; print "variant_id","P_val","effect_ALT_allele","standard_error","N","freq"}
        NR>1{
        # 去掉字段两端双引号
        for(i=1;i<=NF;i++) gsub(/^"|"$/,"",$i)
        pos = ($3+0)
        if($2==chr && pos>=start && pos<=end) {
            print $1, $9, $7, $8, 600, $6
        }
        }
        ' "$GWAS_file" > "$OUTPUT_FILE"
        
    # 检查生成的文件是否为空 
    if [ ! -s "${OUTPUT_FILE}" ]; then
        echo "  Warning: No SNPs found in this interval, removing empty file"
        rm -f "${OUTPUT_FILE}"
        ((EMPTY_COUNT++))
    else
        echo "  Generated ${OUTPUT_FILE} with $(wc -l < "${OUTPUT_FILE}") lines"
        ((QTL_COUNT++))
    fi
done < "${QTL_file}"
    
echo "Processed ${PHE}: ${QTL_COUNT} QTL intervals generated, ${EMPTY_COUNT} empty intervals skipped"
 
echo "All done! Output files saved to ${OUTPUT_DIR}"
echo "Job finished at: $(date)"

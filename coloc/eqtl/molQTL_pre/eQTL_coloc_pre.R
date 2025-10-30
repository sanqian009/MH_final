library(dplyr)
library(readr)
library(purrr)
library(stringr)

# 设置输入输出路径
input_dir <- "/work/home/hxxgroup01/muhongmei/MH/QC/step5_molQTL/gene/cis_threshold/results/fdr005_egene"
eqtl_dir <- "/work/home/hxxgroup01/muhongmei/MH/QC/step5_molQTL/gene/cis_threshold/results"
output_dir <- "/work/home/hxxgroup01/muhongmei/MH/QC/step12_coloc/molQTL/phase_tissue/eqtl"

# 读取样本数量信息（假设它在当前工作目录，也可使用绝对路径）
sample_sizes <- read_tsv("/work/home/hxxgroup01/muhongmei/MH/QC/step12_coloc/molQTL/code/phase_tissue.txt")

# 获取所有组织名
tissues <- sample_sizes$Phase_Tissue

# 逐个组织处理
for (tissue in tissues) {
  message("Processing: ", tissue)

  # 获取样本数
  N <- sample_sizes %>% filter(Phase_Tissue == tissue) %>% pull(N)

  # 构建 eGene 文件路径
  egene_file <- file.path(input_dir, paste0(tissue, "_eGene.txt"))
  if (!file.exists(egene_file)) {
    warning("Missing eGene file for ", tissue)
    next
  }

  egene_list <- read_tsv(egene_file, col_names = FALSE) %>% pull(1)

  # 构建染色体文件路径并筛选存在的
  chr_files_all <- file.path(eqtl_dir, paste0(tissue, "_gene.cis_qtl_pairs.", 1:39, ".txt.gz"))
  chr_files_exist <- chr_files_all[file.exists(chr_files_all)]

  if (length(chr_files_exist) == 0) {
    warning("No eQTL files found for ", tissue)
    next
  }

  # 读取并合并所有存在的染色体文件
  eqtl_data <- map_dfr(chr_files_exist, ~{
    read_tsv(.x, col_types = cols(
      pheno_id = col_character(),
      variant_id = col_character(),
      start_distance = col_integer(),
      af = col_double(),
      beta_g1 = col_double(),
      beta_se_g1 = col_double(),
      pval_g1 = col_double()
    ))
  })

  # 筛选 eGene
  filtered <- eqtl_data %>%
    filter(pheno_id %in% egene_list)

  # 计算 MAF
  filtered <- filtered %>%
    mutate(maf = if_else(af > 0.5, 1 - af, af))

  # 整理输出格式
  result <- filtered %>%
    transmute(
      variant_id,
      gene_id = pheno_id,
      pval_nominal = pval_g1,
      slope = beta_g1,
      slope_se = beta_se_g1,
      N = N,
      maf = maf
    )

  # 写出结果
  output_file <- file.path(output_dir, paste0(tissue, "_coloc.bed"))
  write_tsv(result, output_file)
}

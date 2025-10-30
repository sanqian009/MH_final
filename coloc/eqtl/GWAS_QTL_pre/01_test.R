###处理QTL区间，按1Mb进行划分

library(dplyr)
library(readr)
library(stringr)

# 获取目录中所有 *_bon0.05.txt 文件
dir <- '/work/home/ztron/muhongmei/mh_genomic_22329/GWAS/rMVP/hcpanel/result_pc3_005/del_info09_result'
files <- list.files(dir,
                    pattern = "\\.MLM\\.del\\.csv$",
                    full.names = TRUE)

outdir <- "/work/home/ztron/muhongmei/mh_genomic_22329/GWAS/rMVP/hcpanel/coloc/pre_QTL/QTL_all_indfo09"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# file <- '/work/home/ztron/muhongmei/mh_genomic_22329/GWAS/rMVP/hcpanel/result_pc3_005/result_1e-5/total_eggs.rmvp.txt'
for (file in files) {
    message("Processing: ", basename(file))
    df <- read_csv(file)


    # 确保包含必需的列
    if (!all(c("CHROM", "POS") %in% colnames(df))) {
            message(paste("跳过列名缺失文件:", file))
        }

    # 保留 Chr 和 bp 并排序
    df <- df %>%
    select(Chromosome = CHROM, Position = POS) %>%
    arrange(Chromosome, Position)

    # 初始化变量
    qtl_intervals <- list()
    current_chr <- NULL
    start_pos <- NULL
    prev_pos <- NULL
    snp_count <- 0

    for (i in 1:nrow(df)) {
            chr_num <- df$Chromosome[i]
        pos <- df$Position[i]

            if (!identical(chr_num, current_chr)) {
                if (!is.null(current_chr) && snp_count >= 2) {
                        qtl_intervals[[length(qtl_intervals) + 1]] <- c(current_chr, start_pos, prev_pos)
            }
            # 新染色体
            current_chr <- chr_num
                start_pos <- pos
                snp_count <- 1
                } else if (!is.null(prev_pos) && (pos - prev_pos > 1e6)) {
                        if (snp_count >= 2) {
                                qtl_intervals[[length(qtl_intervals) + 1]] <- c(current_chr, start_pos, prev_pos)
                }
                start_pos <- pos
                    snp_count <- 1
                } else {
                            snp_count <- snp_count + 1
                    }

            prev_pos <- pos
        }

    # 处理最后一个区间
    if (!is.null(start_pos) && start_pos != prev_pos && snp_count >= 2) {
            qtl_intervals[[length(qtl_intervals) + 1]] <- c(current_chr, start_pos, prev_pos)
        }

    # 转换为数据框
    if (length(qtl_intervals) > 0) {
            qtl_df <- as.data.frame(do.call(rbind, qtl_intervals), stringsAsFactors = FALSE)
        colnames(qtl_df) <- c("Chromosome", "Start", "End")



    output_file <- file.path(
    outdir,
    str_replace(basename(file),
                              "\\.MLM\\.del\\.csv$",
                              "_1e-5QTL_intervals_filter.txt")
    )

    write_tsv(qtl_df, output_file)
        message(paste("输出完成:", output_file))
    } else {
        message(paste("文件没有满足条件的区间:", file))
    }
}

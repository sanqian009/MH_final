#!/usr/bin/env Rscript

# ---------------- Load libraries ----------------
options(stringsAsFactors = FALSE)
suppressMessages({
	library(data.table)
	library(dplyr)
	library(coloc)
	library(optparse)
	library(parallel)
})

# ---------------- Command line options ----------------
option_list <- list(
  make_option(c("-g", "--gwas_dir"), type = "character",
              help = "Directory containing GWAS files"),
  make_option(c("-l", "--gwas_list"), type = "character",
              help = "File containing list of GWAS files (one per line)"),
  make_option(c("-b", "--bulk_file"), type = "character",
              help = "Path to bulk eQTL file for a tissue"),
  make_option(c("-r", "--result_dir"), type = "character",
              help = "Directory to save coloc results"),
  make_option(c("-m", "--min_snps"), type = "integer", default = 10,
              help = "Minimum number of SNPs required for analysis [default: %default]"),
	make_option(c("-p", "--pph4_threshold"), type = "numeric", default = 0.8,
				help = "PPH4 threshold for outputting SNP-level results [default: %default]"),
	make_option(c("-n", "--tissue_name"), type = "character", help = "Name of the tissue being analyzed"),
	make_option(c("-c", "--cores"), type = "integer", default = 1,
				help = "Number of CPU cores to use [default: %default]"),
  make_option(c("-s", "--suffix"), type = "character", default = ".csv",
              help = "Suffix of GWAS files [default: %default]")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

# ---------------- Validate input ----------------
validate_input <- function(opt) {
	if ((is.null(opt$gwas_dir) && is.null(opt$gwas_list)) ||
	    is.null(opt$bulk_file) || is.null(opt$result_dir) ||
		is.null(opt$tissue_name)) {
		print_help(opt_parser)
    stop("Required options must be specified", call. = FALSE)
      }

  # Get GWAS files
  # 子目录下递归寻找
  if (!is.null(opt$gwas_list)) {
	if (!file.exists(opt$gwas_list)) {
		stop("GWAS list file does not exist: ", opt$gwas_list)
      }
    gwas_files <- readLines(opt$gwas_list)
    trait_names <- tools::file_path_sans_ext(basename(gwas_files))
        } else {
		gwas_files <- list.files(opt$gwas_dir, pattern = paste0("\\", opt$suffix, "$"), full.names = TRUE, recursive = TRUE, ignore.case = TRUE)
	    trait_names <- tools::file_path_sans_ext(basename(gwas_files))
	      }

    if (length(gwas_files) == 0) {
	    stop("No GWAS files found")
      }

    # Check bulk file
    if (!file.exists(opt$bulk_file)) {
	    stop("Bulk file does not exist: ", opt$bulk_file)
      }

    # Create result directory
    dir.create(opt$result_dir, showWarnings = FALSE, recursive = TRUE)

    # Validate core count
    max_cores <- detectCores()
    if (opt$cores > max_cores) {
		message(sprintf("Warning: Requested %d cores but only %d available. Using %d cores.",
			opt$cores, max_cores, max_cores))
          	opt$cores <- max_cores
	    }

    # Return parsed inputs
        list(
	        gwas_files = gwas_files,
		    trait_names = trait_names,
		    bulk_file = opt$bulk_file,
		    result_dir = opt$result_dir,
		    tissue_name = opt$tissue_name,
			min_snps = opt$min_snps,
			pph4_threshold = opt$pph4_threshold,
			cores = opt$cores
		)
}

params <- validate_input(opt)

# ---------------- Data loading functions ----------------
# replace column names and lowercase 
load_gwas_data <- function(gwas_file) {
	dt <- fread(gwas_file, showProgress = FALSE, nThread = 1)
  	setnames(dt, tolower(names(dt)))

    # Standardize column names
    # if ("effect_ALT_allele" %in% names(dt)) setnames(dt, "effect_alt", "effect_alt_allele")
    # if ("p_val" %in% names(dt)) setnames(dt, "p_val", "p_val")

    # Calculate MAF
	# maf = min(freq, 1 - freq)
    if ("maf" %in% names(dt)) {
	        dt[, maf := as.numeric(maf)]
      } else if ("freq" %in% names(dt)) {
	        dt[, maf := ifelse(freq > 0.5, 1 - freq, freq)]
        } else {
		    stop("Neither 'maf' nor 'freq' column found")
	  }

    # Check required columns
    required_cols <- c("variant_id", "p_val", "effect_alt_allele", "standard_error", "n", "maf")
    missing_cols <- setdiff(required_cols, names(dt))
    if (length(missing_cols) > 0) {
		stop("Missing columns in GWAS data: ", paste(missing_cols, collapse = ", "))
	}

	return(dt)
}

load_qtl_data <- function(qtl_file) {
	dt <- fread(qtl_file, showProgress = FALSE, nThread = 1)
  	setnames(dt, tolower(names(dt)))

    # Check required columns
    required_cols <- c("variant_id", "gene_id", "pval_nominal", "slope", "slope_se", "n", "maf")
    missing_cols <- setdiff(required_cols, names(dt))
    if (length(missing_cols) > 0) {
	    stop("Missing columns in QTL data: ", paste(missing_cols, collapse = ", "))
    }

    return(dt)
}

# ---------------- Coloc analysis function ----------------
### Define a function with the inputs being the GWAS file path, trait name, QTL table, and parameter list.
### function : define a function to perform coloc analysis for a single GWAS file
analyze_coloc <- function(gwas_file, trait_name, qtl, params) {
  gwas <- tryCatch({
        load_gwas_data(gwas_file)}, error = function(e) {message("Error loading GWAS data for ", trait_name, ": ", e$message)
    return(NULL)
    })

  	if (is.null(gwas)) return(NULL)

    merged <- merge(qtl, gwas, by = "variant_id", suffixes = c("_qtl", "_gwas"))
    merged <- na.omit(merged)
    ### 变异太少会使 Bayes 因子和 posterior 不稳定，假阳性或假阴性概率上升，结论不可靠
	### Too little variation will make the Bayes factor and posterior unstable, increase the probability of false positives or false negatives, and make the conclusions unreliable.
    if (nrow(merged) < params$min_snps) {
	    message("  Only ", nrow(merged), " common variants - skipping (min ", params$min_snps, " required)")
    return(NULL)
	}

    gene_results <- list()
    snp_results <- list()

    for (gene in unique(merged$gene_id)) {
		input <- merged[gene_id == gene]
	    if (nrow(input) < params$min_snps) next

	    input[, `:=`(
			        varbeta1 = slope_se ^ 2,
				    varbeta2 = standard_error ^ 2
				    )]
	    input <- unique(input, by = "variant_id")

		    res <- tryCatch({
			          coloc.abf(
					            dataset1 = list(
								    snp = input$variant_id,
									pvalues = input$pval_nominal,
									beta = input$slope,
									varbeta = input$varbeta1,
									N = input$n_qtl,
									type = "quant",
									MAF = input$maf_qtl
								),
					            dataset2 = list(
								    snp = input$variant_id,
									pvalues = input$p_val,
									beta = input$effect_alt_allele,
									varbeta = input$varbeta2,
									N = input$n_gwas,
									type = "quant",
									MAF = input$maf_gwas
									)
						          )
				      }, error = function(e) {
			message("    Error in coloc for gene ", gene, ": ", e$message)
				    return(NULL)
					})

		    if (!is.null(res)) {
			    gene_result <- data.table(
							    trait = trait_name,
								tissue = params$tissue_name,
								gene_id = gene,
								PP.H0.abf = res$summary["PP.H0.abf"],
								PP.H1.abf = res$summary["PP.H1.abf"],
								PP.H2.abf = res$summary["PP.H2.abf"],
								PP.H3.abf = res$summary["PP.H3.abf"],
								PP.H4.abf = res$summary["PP.H4.abf"],
								nsnps = res$summary["nsnps"],
								lead_snp = input[which.min(pval_nominal), variant_id],
								lead_snp_pval = input[which.min(pval_nominal), pval_nominal]
							)
		        gene_results[[length(gene_results) + 1]] <- gene_result
			    if (res$summary["PP.H4.abf"] >= params$pph4_threshold) {
					        snp_data <- data.table(
								trait = trait_name,
								tissue = params$tissue_name,
								gene_id = gene,
								variant_id = input$variant_id,
								SNP.PP.H4 = res$results$SNP.PP.H4,
								pval_nominal = input$pval_nominal,
								p_val = input$p_val,
								maf_qtl = input$maf_qtl,
								maf_gwas = input$maf_gwas,
								gene_PPH4 = res$summary["PP.H4.abf"]
							)
			    snp_results[[length(snp_results) + 1]] <- snp_data
				        }
			      }
		      }

	  list(gene_results = if (length(gene_results) > 0) rbindlist(gene_results) else NULL,
		snp_results = if (length(snp_results) > 0) rbindlist(snp_results) else NULL)
}

# ---------------- Main analysis function ----------------
run_coloc_analysis <- function(params) {
	  qtl <- tryCatch({
		      load_qtl_data(params$bulk_file)
		        }, error = function(e) {
				    message("Error loading QTL data: ", e$message)
		          return(NULL)
			    })

  if (is.null(qtl)) return(NULL)

    total_traits <- length(params$gwas_files)
    start_time <- Sys.time()

      if (params$cores > 1) {
	          message(sprintf("Using parallel processing with %d cores", params$cores))
		
		# 创建一个包含 params$cores 个 worker 的并行集群（默认 SOCK 类型）
        cl <- makeCluster(params$cores)
	    clusterExport(cl, varlist = c("load_gwas_data", "analyze_coloc", "coloc.abf", "qtl", "params"),
			                    envir = environment())
	    clusterEvalQ(cl, library(data.table))
	    clusterEvalQ(cl, library(coloc))
        results <- parLapply(cl, seq_along(params$gwas_files), function(i) {
					           analyze_coloc(params$gwas_files[i], params$trait_names[i], qtl, params)
						       })
		    stopCluster(cl)

		  } else {
			      results <- lapply(seq_along(params$gwas_files), function(i) {
							      analyze_coloc(params$gwas_files[i], params$trait_names[i], qtl, params)
							          })
		    }

      all_genes <- rbindlist(lapply(results, function(x) x$gene_results))
        high_pph4_snps <- rbindlist(lapply(results, function(x) x$snp_results))

        if (nrow(all_genes) > 0) {
		    out_dir <- file.path(params$result_dir, params$tissue_name)
	    dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

	        fwrite(all_genes, file.path(out_dir, paste0(params$tissue_name, "_all_genes_coloc_results.csv")))
	        message("\nSaved gene-level results to: ", file.path(out_dir, paste0(params$tissue_name, "_all_genes_coloc_results.csv")))

		    if (nrow(high_pph4_snps) > 0) {
			          fwrite(high_pph4_snps, file.path(out_dir, paste0(params$tissue_name, "_high_pph4_snps_coloc_results.csv")))
		      message("Saved SNP-level results to: ",
			                    file.path(out_dir, paste0(params$tissue_name, "_high_pph4_snps_coloc_results.csv")))
		          }

		    message("\nAnalysis summary for tissue: ", params$tissue_name)
		        message("- Total traits analyzed: ", length(params$gwas_files))
		        message("- Total genes analyzed: ", length(unique(all_genes$gene_id)))
			    message("- Genes with PPH4 >= ", params$pph4_threshold, ": ",
				                sum(all_genes$PP.H4.abf >= params$pph4_threshold))
			    if (nrow(high_pph4_snps) > 0) {
				          message("- Total SNPs in high PPH4 genes: ", nrow(high_pph4_snps))
			        }
			        message("- Total time: ", format(Sys.time() - start_time))
			      } else {
				          message("\nNo colocalization results found for tissue: ", params$tissue_name)
			        }
}

# ---------------- Run analysis ----------------
params <- validate_input(opt)
run_coloc_analysis(params)

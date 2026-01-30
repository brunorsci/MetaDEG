#' @title Filter Meta-Analysis Results
#'
#' @description
#' Filters meta-analysis results based on effect size, significance, and
#' heterogeneity criteria.
#'
#' @param meta_result A \code{MetaDEGResult} object from \code{\link{metaDEG}}.
#' @param pval_threshold Adjusted p-value threshold. Default is 0.05.
#' @param fc_threshold Absolute log2 fold change threshold. Default is 0
#'   (no filtering by effect size).
#' @param min_studies Minimum number of studies with data for a gene.
#'   Default is NULL (use all genes).
#' @param max_I2 Maximum I-squared value for heterogeneity filtering.
#'   Default is NULL (no filtering by heterogeneity).
#' @param direction Filter by direction of effect: "any" (default), "up", or "down".
#'
#' @return A filtered \code{MetaDEGResult} object with the same structure as input.
#'
#' @examples
#' \dontrun{
#' # Get significantly upregulated genes
#' sig_up <- filter_meta_results(meta_results,
#'                                pval_threshold = 0.05,
#'                                fc_threshold = 1,
#'                                direction = "up")
#'
#' # Filter for low heterogeneity
#' low_het <- filter_meta_results(meta_results, max_I2 = 50)
#' }
#'
#' @seealso \code{\link{metaDEG}}
#'
#' @export
filter_meta_results <- function(meta_result,
                                 pval_threshold = 0.05,
                                 fc_threshold = 0,
                                 min_studies = NULL,
                                 max_I2 = NULL,
                                 direction = c("any", "up", "down")) {

    if (!inherits(meta_result, "MetaDEGResult")) {
        stop("'meta_result' must be a MetaDEGResult object")
    }

    direction <- match.arg(direction)

    res <- meta_result$results

    # Determine column names
    if (meta_result$method == "both") {
        effect_col <- "effect_size_random"
        padj_col <- "p_adj_random"
    } else {
        effect_col <- "effect_size"
        padj_col <- "p_adj"
    }

    # Apply filters
    keep <- rep(TRUE, nrow(res))

    # P-value filter
    if (!is.null(pval_threshold)) {
        keep <- keep & (res[[padj_col]] < pval_threshold)
    }

    # Effect size filter
    if (fc_threshold > 0) {
        keep <- keep & (abs(res[[effect_col]]) >= fc_threshold)
    }

    # Direction filter
    if (direction == "up") {
        keep <- keep & (res[[effect_col]] > 0)
    } else if (direction == "down") {
        keep <- keep & (res[[effect_col]] < 0)
    }

    # Min studies filter
    if (!is.null(min_studies)) {
        keep <- keep & (res$n_studies >= min_studies)
    }

    # Heterogeneity filter
    if (!is.null(max_I2)) {
        keep <- keep & (res$I2 <= max_I2)
    }

    # Handle NA values
    keep[is.na(keep)] <- FALSE

    # Create filtered result
    filtered <- meta_result
    filtered$results <- res[keep, , drop = FALSE]
    filtered$n_genes_analyzed <- sum(keep)

    return(filtered)
}


#' @title Export Meta-Analysis Results
#'
#' @description
#' Exports meta-analysis results to various formats (CSV, TSV, or RDS).
#'
#' @param meta_result A \code{MetaDEGResult} object from \code{\link{metaDEG}}.
#' @param file File path for output. The extension determines the format.
#' @param include_metadata Logical indicating whether to include analysis
#'   metadata in the output. Default is TRUE for RDS, FALSE for CSV/TSV.
#'
#' @return Invisibly returns the file path.
#'
#' @examples
#' \dontrun{
#' # Export to CSV
#' export_results(meta_results, "results.csv")
#'
#' # Export to RDS (preserves all metadata)
#' export_results(meta_results, "results.rds")
#' }
#'
#' @export
#' @importFrom utils write.csv write.table
export_results <- function(meta_result,
                           file,
                           include_metadata = NULL) {

    if (!inherits(meta_result, "MetaDEGResult")) {
        stop("'meta_result' must be a MetaDEGResult object")
    }

    # Determine format from extension
    ext <- tolower(tools::file_ext(file))

    if (ext == "rds") {
        if (is.null(include_metadata)) include_metadata <- TRUE
        if (include_metadata) {
            saveRDS(meta_result, file)
        } else {
            saveRDS(meta_result$results, file)
        }
    } else if (ext == "csv") {
        utils::write.csv(meta_result$results, file, row.names = FALSE)
    } else if (ext %in% c("tsv", "txt")) {
        utils::write.table(meta_result$results, file,
                           sep = "\t", row.names = FALSE, quote = FALSE)
    } else {
        stop("Unsupported file format. Use .csv, .tsv, .txt, or .rds")
    }

    invisible(file)
}


#' @title Get Top Genes from Meta-Analysis
#'
#' @description
#' Returns the top N most significant genes from meta-analysis results.
#'
#' @param meta_result A \code{MetaDEGResult} object from \code{\link{metaDEG}}.
#' @param n Number of top genes to return. Default is 20.
#' @param by Column to sort by: "pvalue" (default), "effect_size", or "I2".
#' @param decreasing Logical indicating sort order. Default is FALSE for p-value
#'   (smallest first), TRUE for effect_size.
#'
#' @return A data frame with the top N genes.
#'
#' @examples
#' \dontrun{
#' # Get top 20 most significant genes
#' top_genes <- get_top_genes(meta_results, n = 20)
#'
#' # Get genes with largest effect sizes
#' top_effect <- get_top_genes(meta_results, n = 10, by = "effect_size")
#' }
#'
#' @export
get_top_genes <- function(meta_result,
                          n = 20,
                          by = c("pvalue", "effect_size", "I2"),
                          decreasing = NULL) {

    if (!inherits(meta_result, "MetaDEGResult")) {
        stop("'meta_result' must be a MetaDEGResult object")
    }

    by <- match.arg(by)

    res <- meta_result$results

    # Determine column names
    if (meta_result$method == "both") {
        effect_col <- "effect_size_random"
        pval_col <- "p_value_random"
        padj_col <- "p_adj_random"
    } else {
        effect_col <- "effect_size"
        pval_col <- "p_value"
        padj_col <- "p_adj"
    }

    # Determine sort column and order
    if (by == "pvalue") {
        sort_col <- padj_col
        if (is.null(decreasing)) decreasing <- FALSE
    } else if (by == "effect_size") {
        res$abs_effect <- abs(res[[effect_col]])
        sort_col <- "abs_effect"
        if (is.null(decreasing)) decreasing <- TRUE
    } else {
        sort_col <- "I2"
        if (is.null(decreasing)) decreasing <- TRUE
    }

    # Sort and select top n
    res <- res[order(res[[sort_col]], decreasing = decreasing), ]
    res <- head(res, n)

    # Remove temporary column if added
    res$abs_effect <- NULL

    return(res)
}


#' @title Heterogeneity Summary
#'
#' @description
#' Provides a detailed summary of heterogeneity statistics across all genes
#' in the meta-analysis.
#'
#' @param meta_result A \code{MetaDEGResult} object from \code{\link{metaDEG}}.
#'
#' @return A list with heterogeneity summary statistics including:
#' \describe{
#'   \item{I2_summary}{Summary statistics for I-squared values}
#'   \item{tau2_summary}{Summary statistics for tau-squared values}
#'   \item{Q_summary}{Summary statistics for Cochran's Q}
#'   \item{n_low_heterogeneity}{Number of genes with I2 < 25\%}
#'   \item{n_moderate_heterogeneity}{Number of genes with 25\% <= I2 < 75\%}
#'   \item{n_high_heterogeneity}{Number of genes with I2 >= 75\%}
#' }
#'
#' @examples
#' \dontrun{
#' het_summary <- heterogeneity_summary(meta_results)
#' print(het_summary)
#' }
#'
#' @export
heterogeneity_summary <- function(meta_result) {

    if (!inherits(meta_result, "MetaDEGResult")) {
        stop("'meta_result' must be a MetaDEGResult object")
    }

    res <- meta_result$results

    # Calculate summaries
    I2_vals <- res$I2[!is.na(res$I2)]
    tau2_vals <- res$tau2[!is.na(res$tau2)]
    Q_vals <- res$Q[!is.na(res$Q)]

    summary_stats <- list(
        I2_summary = summary(I2_vals),
        tau2_summary = summary(tau2_vals),
        Q_summary = summary(Q_vals),
        n_low_heterogeneity = sum(I2_vals < 25),
        n_moderate_heterogeneity = sum(I2_vals >= 25 & I2_vals < 75),
        n_high_heterogeneity = sum(I2_vals >= 75),
        n_significant_Q = sum(res$Q_pvalue < 0.05, na.rm = TRUE),
        median_tau2 = median(tau2_vals)
    )

    class(summary_stats) <- "HeterogeneitySummary"
    return(summary_stats)
}


#' @title Print Method for HeterogeneitySummary
#' @param x HeterogeneitySummary object
#' @param ... Additional arguments (not used)
#' @return Invisibly returns the input
#' @export
print.HeterogeneitySummary <- function(x, ...) {
    cat("\n=== Heterogeneity Summary ===\n\n")
    cat("I-squared Distribution:\n")
    print(x$I2_summary)
    cat(sprintf("\n  Low (I2 < 25%%): %d genes\n", x$n_low_heterogeneity))
    cat(sprintf("  Moderate (25%% <= I2 < 75%%): %d genes\n", x$n_moderate_heterogeneity))
    cat(sprintf("  High (I2 >= 75%%): %d genes\n", x$n_high_heterogeneity))
    cat(sprintf("\nSignificant Cochran's Q (p < 0.05): %d genes\n", x$n_significant_Q))
    cat(sprintf("Median tau-squared: %.4f\n", x$median_tau2))
    invisible(x)
}


#' @title Combine Multiple MetaDEG Results
#'
#' @description
#' Combines results from multiple meta-analyses (e.g., from different
#' comparisons or datasets) into a single comparison table.
#'
#' @param ... MetaDEGResult objects to combine.
#' @param names Optional character vector of names for each analysis.
#'
#' @return A data frame with combined results, with columns prefixed by
#'   analysis names.
#'
#' @export
combine_meta_results <- function(..., names = NULL) {
    results_list <- list(...)

    if (length(results_list) < 2) {
        stop("At least 2 MetaDEGResult objects required")
    }

    # Validate all inputs
    for (i in seq_along(results_list)) {
        if (!inherits(results_list[[i]], "MetaDEGResult")) {
            stop(sprintf("Argument %d is not a MetaDEGResult object", i))
        }
    }

    # Generate names if not provided
    if (is.null(names)) {
        names <- paste0("Analysis", seq_along(results_list))
    }

    # Get all unique genes
    all_genes <- unique(unlist(lapply(results_list, function(x) x$results$gene)))

    # Create combined data frame
    combined <- data.frame(gene = all_genes, stringsAsFactors = FALSE)

    for (i in seq_along(results_list)) {
        res <- results_list[[i]]$results
        prefix <- names[i]

        # Determine column names based on method
        if (results_list[[i]]$method == "both") {
            effect_col <- "effect_size_random"
            padj_col <- "p_adj_random"
        } else {
            effect_col <- "effect_size"
            padj_col <- "p_adj"
        }

        # Merge results
        res_subset <- res[, c("gene", effect_col, padj_col, "I2")]
        colnames(res_subset) <- c("gene",
                                   paste0(prefix, "_logFC"),
                                   paste0(prefix, "_padj"),
                                   paste0(prefix, "_I2"))

        combined <- merge(combined, res_subset, by = "gene", all.x = TRUE)
    }

    rownames(combined) <- combined$gene
    return(combined)
}


#' @title Check Package Dependencies
#'
#' @description
#' Checks if all required packages for MetaDEG are installed and returns
#' their versions.
#'
#' @return A data frame with package names, required status, and versions.
#'
#' @export
check_dependencies <- function() {
    required <- c("limma", "edgeR", "meta")
    suggested <- c("ggplot2", "BiocStyle", "knitr", "testthat")

    check_pkg <- function(pkg) {
        installed <- requireNamespace(pkg, quietly = TRUE)
        version <- if (installed) {
            as.character(utils::packageVersion(pkg))
        } else {
            NA_character_
        }
        list(installed = installed, version = version)
    }

    results <- data.frame(
        package = c(required, suggested),
        type = c(rep("Required", length(required)),
                 rep("Suggested", length(suggested))),
        installed = NA,
        version = NA_character_,
        stringsAsFactors = FALSE
    )

    for (i in seq_len(nrow(results))) {
        info <- check_pkg(results$package[i])
        results$installed[i] <- info$installed
        results$version[i] <- info$version
    }

    # Print summary
    n_missing_req <- sum(!results$installed[results$type == "Required"])
    if (n_missing_req > 0) {
        warning(sprintf("%d required package(s) not installed", n_missing_req))
    }

    return(results)
}

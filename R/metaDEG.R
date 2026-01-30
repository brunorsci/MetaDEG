#' @title Meta-Analysis of Differential Expression Results
#'
#' @description
#' Performs gene-level meta-analysis by combining differential expression results
#' from multiple independent studies. This function implements inverse-variance
#' weighted meta-analysis using the \pkg{meta} package, with options for both
#' fixed and random effects models.
#'
#' @details
#' The meta-analysis approach implemented here follows established statistical
#' methodology for combining effect sizes across studies:
#'
#' \strong{Effect Size and Standard Error:}
#' For each gene, the log fold change (logFC) from each study is used as the

#' effect size. The standard error is correctly derived from the moderated
#' t-statistics: \eqn{SE = logFC / t}.
#'
#' \strong{Random Effects Model:}
#' The default random effects model accounts for between-study heterogeneity
#' in effect sizes. This is appropriate when studies may differ in:
#' \itemize{
#'   \item Sample populations
#'   \item Experimental conditions
#'   \item Technical platforms
#'   \item Other sources of variation
#' }
#'
#' \strong{Heterogeneity Estimation:}
#' Between-study variance (\eqn{\tau^2}) is estimated using REML (default),
#' which provides less biased estimates than the DerSimonian-Laird method,
#' especially when the number of studies is small.
#'
#' \strong{Hartung-Knapp Adjustment:}
#' When enabled (default), this adjustment provides more conservative confidence
#' intervals and p-values for the random effects model, which is recommended
#' when combining a small number of studies (<10).
#'
#' @param de_results_list A list of differential expression results. Each element
#'   should be either:
#'   \itemize{
#'     \item A list returned by \code{\link{diff_expression}}, containing a
#'       \code{results} data frame
#'     \item A data frame with columns \code{logFC}, \code{t} (t-statistic),
#'       and row names corresponding to gene identifiers
#'   }
#' @param study_labels Optional character vector of study names/identifiers.
#'   If not provided, studies will be labeled "Study1", "Study2", etc.
#' @param method Character string specifying the meta-analysis method.
#'   Options: \code{"random"} (default) for random effects model,
#'   \code{"fixed"} for fixed effects model, or \code{"both"} for both.
#' @param method_tau Character string specifying the method for estimating
#'   between-study variance (\eqn{\tau^2}). Options:
#'   \itemize{
#'     \item \code{"REML"}: Restricted maximum likelihood (default, recommended)
#'     \item \code{"DL"}: DerSimonian-Laird
#'     \item \code{"PM"}: Paule-Mandel
#'     \item \code{"ML"}: Maximum likelihood
#'     \item \code{"HS"}: Hunter-Schmidt
#'     \item \code{"SJ"}: Sidik-Jonkman
#'     \item \code{"HE"}: Hedges
#'     \item \code{"EB"}: Empirical Bayes
#'   }
#' @param hakn Logical indicating whether to apply the Hartung-Knapp adjustment
#'   for random effects model confidence intervals. Default is \code{TRUE}.
#'   Recommended when number of studies is small.
#' @param prediction Logical indicating whether to calculate prediction intervals
#'   for the random effects model. Default is \code{TRUE}.
#' @param min_studies Integer specifying the minimum number of studies with
#'   valid data required to perform meta-analysis for a gene. Default is 2.
#' @param adjust_method Character string specifying the method for p-value
#'   adjustment. Options: \code{"BH"} (Benjamini-Hochberg, default),
#'   \code{"bonferroni"}, \code{"holm"}, \code{"hochberg"}, \code{"hommel"},
#'   \code{"BY"}, \code{"fdr"}, \code{"none"}.
#' @param verbose Logical indicating whether to print progress messages.
#'   Default is \code{TRUE}.
#'
#' @return A list of class \code{"MetaDEGResult"} containing:
#' \describe{
#'   \item{results}{A data frame with meta-analysis results for each gene:
#'     \itemize{
#'       \item \code{gene}: Gene identifier
#'       \item \code{n_studies}: Number of studies with data for this gene
#'       \item \code{effect_size}: Combined effect size (logFC)
#'       \item \code{se}: Standard error of combined effect
#'       \item \code{ci_lower}: Lower bound of 95\% confidence interval
#'       \item \code{ci_upper}: Upper bound of 95\% confidence interval
#'       \item \code{z_value}: Z-statistic (or t-statistic with HKSJ)
#'       \item \code{p_value}: P-value for the combined effect
#'       \item \code{p_adj}: Adjusted p-value
#'       \item \code{I2}: I-squared heterogeneity statistic (\%)
#'       \item \code{tau2}: Between-study variance estimate
#'       \item \code{Q}: Cochran's Q statistic
#'       \item \code{Q_pvalue}: P-value for Cochran's Q test
#'     }
#'     If \code{method = "both"}, separate columns are provided for fixed
#'     and random effects results.
#'   }
#'   \item{n_genes_analyzed}{Number of genes with sufficient data for analysis}
#'   \item{n_genes_excluded}{Number of genes excluded due to insufficient studies}
#'   \item{n_studies}{Total number of studies}
#'   \item{study_labels}{Labels for each study}
#'   \item{method}{Meta-analysis method used}
#'   \item{method_tau}{Tau-squared estimation method}
#'   \item{genes_per_study}{Named vector showing genes analyzed per study}
#' }
#'
#' @examples
#' \dontrun{
#' # Assuming de_results_1, de_results_2, de_results_3 are outputs from
#' # diff_expression()
#'
#' # Combine results for meta-analysis
#' de_list <- list(de_results_1, de_results_2, de_results_3)
#'
#' # Perform meta-analysis with default settings (random effects)
#' meta_results <- metaDEG(de_list)
#'
#' # View top significant genes
#' head(meta_results$results[order(meta_results$results$p_adj), ])
#'
#' # Perform both fixed and random effects analysis
#' meta_both <- metaDEG(de_list, method = "both")
#'
#' # Custom study labels
#' meta_results <- metaDEG(
#'   de_list,
#'   study_labels = c("GSE12345", "GSE67890", "TCGA"),
#'   method = "random",
#'   hakn = TRUE
#' )
#' }
#'
#' @references
#' Borenstein M, Hedges LV, Higgins JPT, Rothstein HR (2009). \emph{Introduction
#' to Meta-Analysis}. John Wiley & Sons.
#'
#' Hartung J, Knapp G (2001). On tests of the overall treatment effect in
#' meta-analysis with normally distributed responses. \emph{Statistics in
#' Medicine}, 20(12):1771-1782.
#'
#' Viechtbauer W (2005). Bias and efficiency of meta-analytic variance
#' estimators in the random-effects model. \emph{Journal of Educational and
#' Behavioral Statistics}, 30(3):261-293.
#'
#' @seealso
#' \code{\link{diff_expression}} for generating input data,
#' \code{\link{plot_forest}} for visualizing results,
#' \code{\link{filter_meta_results}} for filtering significant genes,
#' \code{\link[meta]{metagen}} for the underlying meta-analysis function
#'
#' @export
#' @importFrom meta metagen
#' @importFrom stats p.adjust setNames
metaDEG <- function(de_results_list,
                    study_labels = NULL,
                    method = c("random", "fixed", "both"),
                    method_tau = c("REML", "DL", "PM", "ML", "HS", "SJ", "HE", "EB"),
                    hakn = TRUE,
                    prediction = TRUE,
                    min_studies = 2,
                    adjust_method = "BH",
                    verbose = TRUE) {

    # =========================================================================
    # Input validation
    # =========================================================================

    # Match arguments
    method <- match.arg(method)
    method_tau <- match.arg(method_tau)

    # Check de_results_list
    if (missing(de_results_list) || is.null(de_results_list)) {
        stop("'de_results_list' is required and cannot be NULL")
    }
    if (!is.list(de_results_list)) {
        stop("'de_results_list' must be a list")
    }
    if (length(de_results_list) < 2) {
        stop("At least 2 studies are required for meta-analysis")
    }

    # Validate min_studies
    if (!is.numeric(min_studies) || length(min_studies) != 1 ||
        min_studies < 2 || min_studies != floor(min_studies)) {
        stop("'min_studies' must be an integer >= 2")
    }

    # Validate boolean parameters
    if (!is.logical(hakn) || length(hakn) != 1) {
        stop("'hakn' must be TRUE or FALSE")
    }
    if (!is.logical(prediction) || length(prediction) != 1) {
        stop("'prediction' must be TRUE or FALSE")
    }
    if (!is.logical(verbose) || length(verbose) != 1) {
        stop("'verbose' must be TRUE or FALSE")
    }

    # Validate adjust_method
    valid_adjust <- c("BH", "bonferroni", "holm", "hochberg", "hommel",
                      "BY", "fdr", "none")
    if (!adjust_method %in% valid_adjust) {
        stop("Invalid 'adjust_method'. Options: ",
             paste(valid_adjust, collapse = ", "))
    }

    # =========================================================================
    # Process input data
    # =========================================================================

    n_studies <- length(de_results_list)

    # Generate study labels if not provided
    if (is.null(study_labels)) {
        study_labels <- paste0("Study", seq_len(n_studies))
    } else {
        if (length(study_labels) != n_studies) {
            stop("Length of 'study_labels' must match number of studies")
        }
    }

    # Extract results data frames
    de_data_list <- lapply(seq_len(n_studies), function(i) {
        de_res <- de_results_list[[i]]

        # Handle different input formats
        if (is.list(de_res) && "results" %in% names(de_res)) {
            # Output from diff_expression()
            df <- de_res$results
        } else if (is.data.frame(de_res)) {
            # Direct data frame
            df <- de_res
        } else {
            stop(sprintf("Study %d: Expected a data frame or list with 'results' element",
                         i))
        }

        # Validate required columns
        required_cols <- c("logFC", "t")
        missing_cols <- setdiff(required_cols, colnames(df))
        if (length(missing_cols) > 0) {
            stop(sprintf("Study %d: Missing required columns: %s",
                         i, paste(missing_cols, collapse = ", ")))
        }

        # Ensure gene names are available
        if (is.null(rownames(df)) || all(rownames(df) == as.character(seq_len(nrow(df))))) {
            stop(sprintf("Study %d: Row names (gene identifiers) are required", i))
        }

        return(df)
    })

    names(de_data_list) <- study_labels

    # =========================================================================
    # Identify common genes
    # =========================================================================

    # Get all unique genes across studies
    all_genes <- unique(unlist(lapply(de_data_list, rownames)))

    # Count genes per study
    genes_per_study <- sapply(de_data_list, nrow)
    names(genes_per_study) <- study_labels

    if (verbose) {
        message(sprintf("Processing %d studies with %d unique genes",
                        n_studies, length(all_genes)))
        message(sprintf("Genes per study: %s",
                        paste(paste(study_labels, genes_per_study, sep = "="),
                              collapse = ", ")))
    }

    # =========================================================================
    # Perform meta-analysis for each gene
    # =========================================================================

    # Initialize results storage
    results_list <- vector("list", length(all_genes))
    names(results_list) <- all_genes

    n_excluded <- 0

    for (gene in all_genes) {
        # Extract effect sizes and standard errors for this gene
        effect_sizes <- numeric(n_studies)
        std_errors <- numeric(n_studies)
        valid_studies <- logical(n_studies)

        for (i in seq_len(n_studies)) {
            df <- de_data_list[[i]]

            if (gene %in% rownames(df)) {
                logfc <- df[gene, "logFC"]
                t_stat <- df[gene, "t"]

                # Calculate SE correctly: SE = logFC / t
                if (!is.na(t_stat) && !is.na(logfc) && t_stat != 0) {
                    se <- abs(logfc / t_stat)
                    effect_sizes[i] <- logfc
                    std_errors[i] <- se
                    valid_studies[i] <- TRUE
                }
            }
        }

        # Check if enough studies have valid data
        n_valid <- sum(valid_studies)

        if (n_valid < min_studies) {
            n_excluded <- n_excluded + 1
            next
        }

        # Perform meta-analysis using meta::metagen
        tryCatch({
            meta_res <- meta::metagen(
                TE = effect_sizes[valid_studies],
                seTE = std_errors[valid_studies],
                studlab = study_labels[valid_studies],
                sm = "MD",  # Mean difference (logFC is already on log scale)
                method.tau = method_tau,
                hakn = hakn,
                prediction = prediction,
                random = (method %in% c("random", "both")),
                common = (method %in% c("fixed", "both"))
            )

            # Extract results based on method
            gene_results <- list(
                gene = gene,
                n_studies = n_valid,
                I2 = meta_res$I2 * 100,  # Convert to percentage
                tau2 = meta_res$tau2,
                Q = meta_res$Q,
                Q_pvalue = meta_res$pval.Q
            )

            if (method %in% c("random", "both")) {
                gene_results$effect_size_random <- meta_res$TE.random
                gene_results$se_random <- meta_res$seTE.random
                gene_results$ci_lower_random <- meta_res$lower.random
                gene_results$ci_upper_random <- meta_res$upper.random
                gene_results$z_random <- meta_res$statistic.random
                gene_results$p_value_random <- meta_res$pval.random

                if (prediction && !is.null(meta_res$lower.predict)) {
                    gene_results$pred_lower <- meta_res$lower.predict
                    gene_results$pred_upper <- meta_res$upper.predict
                }
            }

            if (method %in% c("fixed", "both")) {
                gene_results$effect_size_fixed <- meta_res$TE.common
                gene_results$se_fixed <- meta_res$seTE.common
                gene_results$ci_lower_fixed <- meta_res$lower.common
                gene_results$ci_upper_fixed <- meta_res$upper.common
                gene_results$z_fixed <- meta_res$statistic.common
                gene_results$p_value_fixed <- meta_res$pval.common
            }

            results_list[[gene]] <- gene_results

        }, error = function(e) {
            if (verbose) {
                warning(sprintf("Meta-analysis failed for gene %s: %s",
                                gene, conditionMessage(e)))
            }
            n_excluded <<- n_excluded + 1
        })
    }

    # =========================================================================
    # Compile results into data frame
    # =========================================================================

    # Remove NULL entries
    results_list <- results_list[!sapply(results_list, is.null)]

    if (length(results_list) == 0) {
        stop("No genes could be analyzed. Check input data quality.")
    }

    # Convert to data frame
    results_df <- do.call(rbind, lapply(results_list, function(x) {
        as.data.frame(x, stringsAsFactors = FALSE)
    }))
    rownames(results_df) <- results_df$gene

    # =========================================================================
    # Adjust p-values
    # =========================================================================

    if (adjust_method != "none") {
        if (method %in% c("random", "both")) {
            results_df$p_adj_random <- stats::p.adjust(
                results_df$p_value_random,
                method = adjust_method
            )
        }
        if (method %in% c("fixed", "both")) {
            results_df$p_adj_fixed <- stats::p.adjust(
                results_df$p_value_fixed,
                method = adjust_method
            )
        }
    }

    # =========================================================================
    # Simplify column names for single-method results
    # =========================================================================

    if (method == "random") {
        colnames(results_df) <- gsub("_random$", "", colnames(results_df))
    } else if (method == "fixed") {
        colnames(results_df) <- gsub("_fixed$", "", colnames(results_df))
    }

    # Sort by p-value
    sort_col <- if (method == "both") "p_value_random" else "p_value"
    results_df <- results_df[order(results_df[[sort_col]]), ]

    # =========================================================================
    # Print summary
    # =========================================================================

    if (verbose) {
        message(sprintf("\nMeta-analysis complete:"))
        message(sprintf("  - Genes analyzed: %d", nrow(results_df)))
        message(sprintf("  - Genes excluded (< %d studies): %d",
                        min_studies, n_excluded))
        message(sprintf("  - Method: %s effects", method))
        message(sprintf("  - Tau-squared estimation: %s", method_tau))
        message(sprintf("  - Hartung-Knapp adjustment: %s",
                        ifelse(hakn, "Yes", "No")))
    }

    # =========================================================================
    # Return results
    # =========================================================================

    output <- list(
        results = results_df,
        n_genes_analyzed = nrow(results_df),
        n_genes_excluded = n_excluded,
        n_studies = n_studies,
        study_labels = study_labels,
        method = method,
        method_tau = method_tau,
        hakn = hakn,
        genes_per_study = genes_per_study
    )

    class(output) <- c("MetaDEGResult", "list")

    return(output)
}


#' @title Print Method for MetaDEGResult Objects
#'
#' @description
#' Prints a summary of meta-analysis results.
#'
#' @param x A \code{MetaDEGResult} object
#' @param n Number of top genes to display. Default is 10.
#' @param ... Additional arguments (not used)
#'
#' @return Invisibly returns the input object
#'
#' @export
print.MetaDEGResult <- function(x, n = 10, ...) {
    cat("\n=== MetaDEG Meta-Analysis Results ===\n\n")
    cat(sprintf("Studies combined: %d\n", x$n_studies))
    cat(sprintf("Study labels: %s\n", paste(x$study_labels, collapse = ", ")))
    cat(sprintf("Method: %s effects\n", x$method))
    cat(sprintf("Tau-squared estimation: %s\n", x$method_tau))
    cat(sprintf("Hartung-Knapp adjustment: %s\n",
                ifelse(x$hakn, "Yes", "No")))
    cat(sprintf("\nGenes analyzed: %d\n", x$n_genes_analyzed))
    cat(sprintf("Genes excluded: %d\n", x$n_genes_excluded))

    # Determine significance column
    sig_col <- if (x$method == "both") "p_adj_random" else "p_adj"

    if (sig_col %in% colnames(x$results)) {
        n_sig <- sum(x$results[[sig_col]] < 0.05, na.rm = TRUE)
        cat(sprintf("Significant genes (FDR < 0.05): %d\n", n_sig))
    }

    cat(sprintf("\nTop %d genes:\n", min(n, nrow(x$results))))
    print(head(x$results[, c("gene", "n_studies",
                              grep("effect_size|p_value|p_adj|I2",
                                   colnames(x$results), value = TRUE)[1:4])], n))

    invisible(x)
}


#' @title Summary Method for MetaDEGResult Objects
#'
#' @description
#' Provides a detailed summary of meta-analysis results.
#'
#' @param object A \code{MetaDEGResult} object
#' @param ... Additional arguments (not used)
#'
#' @return A list with summary statistics
#'
#' @export
summary.MetaDEGResult <- function(object, ...) {
    # Determine which columns to use based on method
    if (object$method == "both") {
        effect_col <- "effect_size_random"
        pval_col <- "p_value_random"
        padj_col <- "p_adj_random"
    } else {
        effect_col <- "effect_size"
        pval_col <- "p_value"
        padj_col <- "p_adj"
    }

    res <- object$results

    summary_stats <- list(
        n_studies = object$n_studies,
        n_genes_analyzed = object$n_genes_analyzed,
        n_genes_excluded = object$n_genes_excluded,
        method = object$method,
        method_tau = object$method_tau,
        hakn = object$hakn,
        effect_size_summary = summary(res[[effect_col]]),
        n_significant_005 = sum(res[[padj_col]] < 0.05, na.rm = TRUE),
        n_significant_001 = sum(res[[padj_col]] < 0.01, na.rm = TRUE),
        n_upregulated = sum(res[[effect_col]] > 0 & res[[padj_col]] < 0.05,
                           na.rm = TRUE),
        n_downregulated = sum(res[[effect_col]] < 0 & res[[padj_col]] < 0.05,
                             na.rm = TRUE),
        heterogeneity_summary = list(
            mean_I2 = mean(res$I2, na.rm = TRUE),
            median_I2 = median(res$I2, na.rm = TRUE),
            high_heterogeneity = sum(res$I2 > 75, na.rm = TRUE)
        )
    )

    class(summary_stats) <- "summary.MetaDEGResult"
    return(summary_stats)
}

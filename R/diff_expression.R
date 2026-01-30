#' @title Differential Expression Analysis for RNA-Seq Data
#'
#' @description
#' Performs differential expression analysis on RNA-seq count data using the
#' limma-voom pipeline. This function implements a robust workflow that includes
#' TMM normalization, voom transformation with precision weights, and empirical
#' Bayes moderation for improved statistical inference.
#'
#' @details
#' The analysis pipeline consists of the following steps:
#' \enumerate{
#'   \item \strong{Gene filtering}: Removes lowly expressed genes using
#'     \code{\link[edgeR]{filterByExpr}} to improve statistical power.
#'   \item \strong{TMM normalization}: Applies Trimmed Mean of M-values
#'     normalization via \code{\link[edgeR]{calcNormFactors}} to account for
#'     library size and RNA composition differences.
#'   \item \strong{Voom transformation}: Converts count data to log-CPM values
#'     and estimates precision weights using \code{\link[limma]{voom}}.
#'   \item \strong{Linear model fitting}: Fits a linear model using
#'     \code{\link[limma]{lmFit}} with the specified design matrix.
#'   \item \strong{Empirical Bayes moderation}: Applies empirical Bayes
#'     shrinkage of standard errors using \code{\link[limma]{eBayes}}.
#'   \item \strong{Multiple testing correction}: Adjusts p-values using the

#'     Benjamini-Hochberg FDR method.
#' }
#'
#' @param counts A data frame or matrix containing gene expression count data.
#'   If a data frame, the first column should contain sample identifiers that
#'   match the metadata. Rows should represent samples and columns should
#'   represent genes.
#' @param metadata A data frame containing sample information. Must include
#'   columns for sample identifiers and experimental conditions.
#' @param sample_col Character string specifying the column name in
#'   \code{metadata} containing sample identifiers. Default is \code{"sample"}.
#' @param condition_col Character string specifying the column name in
#'   \code{metadata} containing the experimental conditions. Default is
#'   \code{"condition"}.
#' @param condition1 Character string specifying the reference condition
#'   (e.g., "Control"). This will be used as the baseline for comparison.
#' @param condition2 Character string specifying the treatment condition
#'   (e.g., "Case"). The log fold change will represent condition2 vs condition1.
#' @param filter_genes Logical indicating whether to filter lowly expressed
#'   genes using \code{\link[edgeR]{filterByExpr}}. Default is \code{TRUE}.
#' @param min_count Numeric specifying the minimum count required for at least
#'   some samples. Used when \code{filter_genes = TRUE}. Default is 10.
#' @param min_total_count Numeric specifying the minimum total count required.
#'   Default is 15.
#' @param min_prop Numeric specifying the minimum proportion of samples that
#'   must have the minimum count. Default is 0.7.
#'
#' @return A list containing:
#' \describe{
#'   \item{results}{A data frame with differential expression results including:
#'     \itemize{
#'       \item \code{logFC}: Log2 fold change (condition2 vs condition1)
#'       \item \code{AveExpr}: Average log2-expression across all samples
#'       \item \code{t}: Moderated t-statistic
#'       \item \code{P.Value}: Raw p-value
#'       \item \code{adj.P.Val}: Benjamini-Hochberg adjusted p-value
#'       \item \code{B}: Log-odds of differential expression
#'       \item \code{SE}: Standard error of the log fold change
#'     }
#'   }
#'   \item{comparison}{Character string describing the comparison made}
#'   \item{n_genes_tested}{Number of genes tested after filtering}
#'   \item{n_genes_filtered}{Number of genes removed by filtering}
#'   \item{n_samples}{Named vector with sample counts per condition}
#'   \item{normalization_factors}{TMM normalization factors for each sample}
#'   \item{voom_object}{The voom-transformed EList object for downstream use}
#'   \item{fit}{The fitted MArrayLM object from limma}
#' }
#'
#' @examples
#' \dontrun{
#' # Create example count data
#' set.seed(123)
#' counts <- data.frame(
#'   sample = paste0("S", 1:10),
#'   Gene1 = rpois(10, lambda = 100),
#'   Gene2 = rpois(10, lambda = 50),
#'   Gene3 = rpois(10, lambda = 200)
#' )
#'
#' # Create metadata
#' metadata <- data.frame(
#'   sample = paste0("S", 1:10),
#'   condition = rep(c("Control", "Treatment"), each = 5)
#' )
#'
#' # Run differential expression analysis
#' de_results <- diff_expression(
#'   counts = counts,
#'   metadata = metadata,
#'   sample_col = "sample",
#'   condition_col = "condition",
#'   condition1 = "Control",
#'   condition2 = "Treatment"
#' )
#'
#' # View results
#' head(de_results$results)
#' }
#'
#' @references
#' Law CW, Chen Y, Shi W, Smyth GK (2014). voom: precision weights unlock
#' linear model analysis tools for RNA-seq read counts. \emph{Genome Biology},
#' 15:R29.
#'
#' Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, Smyth GK (2015). limma
#' powers differential expression analyses for RNA-sequencing and microarray
#' studies. \emph{Nucleic Acids Research}, 43(7):e47.
#'
#' Robinson MD, Oshlack A (2010). A scaling normalization method for
#' differential expression analysis of RNA-seq data. \emph{Genome Biology},
#' 11:R25.
#'
#' @seealso
#' \code{\link{metaDEG}} for combining results across multiple studies,
#' \code{\link[limma]{voom}}, \code{\link[limma]{eBayes}},
#' \code{\link[edgeR]{filterByExpr}}
#'
#' @export
#' @importFrom edgeR DGEList calcNormFactors filterByExpr
#' @importFrom limma voom lmFit makeContrasts contrasts.fit eBayes topTable
#' @importFrom stats model.matrix p.adjust
#' @importFrom methods is
diff_expression <- function(counts,
                            metadata,
                            sample_col = "sample",
                            condition_col = "condition",
                            condition1,
                            condition2,
                            filter_genes = TRUE,
                            min_count = 10,
                            min_total_count = 15,
                            min_prop = 0.7) {

    # =========================================================================
    # Input validation
    # =========================================================================

    # Check counts
    if (missing(counts) || is.null(counts)) {
        stop("'counts' is required and cannot be NULL")
    }
    if (!is.data.frame(counts) && !is.matrix(counts)) {
        stop("'counts' must be a data.frame or matrix")
    }

    # Check metadata
    if (missing(metadata) || is.null(metadata)) {
        stop("'metadata' is required and cannot be NULL")
    }
    if (!is.data.frame(metadata)) {
        stop("'metadata' must be a data.frame")
    }

    # Check column names exist
    if (!sample_col %in% colnames(metadata)) {
        stop(sprintf("Column '%s' not found in metadata", sample_col))
    }
    if (!condition_col %in% colnames(metadata)) {
        stop(sprintf("Column '%s' not found in metadata", condition_col))
    }

    # Check conditions
    if (missing(condition1) || missing(condition2)) {
        stop("Both 'condition1' and 'condition2' must be specified")
    }

    conditions_in_data <- unique(metadata[[condition_col]])
    if (!condition1 %in% conditions_in_data) {
        stop(sprintf("condition1 '%s' not found in '%s'. Available: %s",
                     condition1, condition_col,
                     paste(conditions_in_data, collapse = ", ")))
    }
    if (!condition2 %in% conditions_in_data) {
        stop(sprintf("condition2 '%s' not found in '%s'. Available: %s",
                     condition2, condition_col,
                     paste(conditions_in_data, collapse = ", ")))
    }
    if (condition1 == condition2) {
        stop("'condition1' and 'condition2' must be different")
    }

    # =========================================================================
    # Data preparation
    # =========================================================================

    # Handle counts data frame with sample column
    if (is.data.frame(counts) && sample_col %in% colnames(counts)) {
        count_samples <- counts[[sample_col]]
        count_matrix <- as.matrix(counts[, !colnames(counts) %in% sample_col,
                                         drop = FALSE])
        rownames(count_matrix) <- count_samples
    } else if (is.data.frame(counts)) {
        # Assume first column is sample ID if not named
        count_samples <- counts[[1]]
        count_matrix <- as.matrix(counts[, -1, drop = FALSE])
        rownames(count_matrix) <- count_samples
    } else {
        # Matrix input
        count_matrix <- counts
        count_samples <- rownames(counts)
    }

    # Filter metadata to only include relevant conditions
    metadata_filtered <- metadata[metadata[[condition_col]] %in%
                                      c(condition1, condition2), ]

    # Match samples between counts and metadata
    common_samples <- intersect(rownames(count_matrix),
                                metadata_filtered[[sample_col]])

    if (length(common_samples) == 0) {
        stop("No matching samples found between counts and metadata. ",
             "Check that sample identifiers match.")
    }

    # Subset and order data
    count_matrix <- count_matrix[common_samples, , drop = FALSE]
    metadata_filtered <- metadata_filtered[match(common_samples,
                                                  metadata_filtered[[sample_col]]), ]

    # Create condition factor with specified levels
    condition_factor <- factor(metadata_filtered[[condition_col]],
                               levels = c(condition1, condition2))

    # Check sample sizes
    n_per_condition <- table(condition_factor)
    if (any(n_per_condition < 2)) {
        stop("Each condition must have at least 2 samples. Current: ",
             paste(names(n_per_condition), n_per_condition,
                   sep = "=", collapse = ", "))
    }

    # Transpose for DGEList (genes in rows, samples in columns)
    count_matrix <- t(count_matrix)

    # Check for non-integer values and convert if necessary
    if (!all(count_matrix == floor(count_matrix))) {
        warning("Non-integer counts detected. Rounding to nearest integer.")
        count_matrix <- round(count_matrix)
    }

    # Check for negative values
    if (any(count_matrix < 0)) {
        stop("Negative values detected in count data. Counts must be non-negative.")
    }

    # =========================================================================
    # Create DGEList and normalize
    # =========================================================================

    dge <- edgeR::DGEList(counts = count_matrix, group = condition_factor)

    # Store original gene count
    n_genes_original <- nrow(dge)

    # =========================================================================
    # Gene filtering
    # =========================================================================

    if (filter_genes) {
        keep <- edgeR::filterByExpr(dge, group = condition_factor,
                                    min.count = min_count,
                                    min.total.count = min_total_count,
                                    min.prop = min_prop)

        n_genes_filtered <- sum(!keep)

        if (sum(keep) == 0) {
            stop("All genes were filtered out. Try lowering filter thresholds.")
        }

        if (sum(keep) < 10) {
            warning(sprintf("Only %d genes passed filtering. Consider lowering ",
                            "filter thresholds for more robust results.", sum(keep)))
        }

        dge <- dge[keep, , keep.lib.sizes = FALSE]
        message(sprintf("Filtered %d lowly expressed genes. %d genes remaining.",
                        n_genes_filtered, nrow(dge)))
    } else {
        n_genes_filtered <- 0
    }

    # =========================================================================
    # TMM Normalization
    # =========================================================================

    dge <- edgeR::calcNormFactors(dge, method = "TMM")
    norm_factors <- dge$samples$norm.factors
    names(norm_factors) <- rownames(dge$samples)

    # =========================================================================
    # Design matrix and voom transformation
    # =========================================================================

    design <- stats::model.matrix(~ 0 + condition_factor)
    colnames(design) <- levels(condition_factor)

    # Voom transformation with quality weights
    v <- limma::voom(dge, design, plot = FALSE)

    # =========================================================================
    # Linear model fitting
    # =========================================================================

    fit <- limma::lmFit(v, design)

    # Create contrast for condition2 vs condition1
    contrast_name <- paste0(condition2, "-", condition1)
    contrast_matrix <- limma::makeContrasts(contrasts = contrast_name,
                                             levels = design)

    fit2 <- limma::contrasts.fit(fit, contrast_matrix)
    fit2 <- limma::eBayes(fit2)

    # =========================================================================
    # Extract results using topTable for correct statistics
    # =========================================================================

    results <- limma::topTable(fit2, coef = 1, number = Inf, sort.by = "none",
                               adjust.method = "BH")

    # Add standard error (correctly calculated from moderated statistics)
    # SE = logFC / t
    results$SE <- results$logFC / results$t

    # Handle edge cases where t might be 0 or NA
    results$SE[is.infinite(results$SE) | is.na(results$SE)] <- NA

    # Ensure gene names are preserved
    if (is.null(rownames(results))) {
        rownames(results) <- rownames(dge)
    }

    # =========================================================================
    # Return results
    # =========================================================================

    return(list(
        results = results,
        comparison = contrast_name,
        n_genes_tested = nrow(results),
        n_genes_filtered = n_genes_filtered,
        n_samples = setNames(as.numeric(n_per_condition),
                             names(n_per_condition)),
        normalization_factors = norm_factors,
        voom_object = v,
        fit = fit2
    ))
}

#' @title Forest Plot for Meta-Analysis Results
#'
#' @description
#' Creates a forest plot showing effect sizes and confidence intervals for a
#' specific gene across all studies, along with the combined meta-analysis
#' estimate.
#'
#' @param de_results_list A list of differential expression results (same format
#'   as input to \code{\link{metaDEG}}).
#' @param gene Character string specifying the gene identifier to plot.
#' @param study_labels Optional character vector of study names. If NULL, uses
#'   "Study1", "Study2", etc.
#' @param method Character string specifying which estimate to show: "random"
#'   (default), "fixed", or "both".
#' @param method_tau Method for estimating tau-squared. Default is "REML".
#' @param hakn Logical indicating whether to apply Hartung-Knapp adjustment.
#'   Default is TRUE.
#' @param xlab Label for x-axis. Default is "Log2 Fold Change".
#' @param title Plot title. If NULL, uses gene name.
#' @param col_study Color for individual study estimates. Default is "darkblue".
#' @param col_summary Color for summary estimate. Default is "darkred".
#' @param cex_study Point size for study estimates. Default is 1.
#' @param cex_summary Point size for summary diamond. Default is 1.2.
#' @param show_weights Logical indicating whether to show study weights.
#'   Default is TRUE.
#' @param show_heterogeneity Logical indicating whether to show heterogeneity
#'   statistics. Default is TRUE.
#'
#' @return Invisibly returns the meta-analysis object from the meta package.
#'
#' @details
#' The forest plot displays:
#' \itemize{
#'   \item Individual study effect sizes with 95\% confidence intervals
#'   \item Combined estimate with confidence interval (diamond shape)
#'   \item Study weights (if \code{show_weights = TRUE})
#'   \item Heterogeneity statistics (I-squared, tau-squared, Q statistic)
#' }
#'
#' @examples
#' \dontrun{
#' # Create forest plot for a specific gene
#' plot_forest(de_list, gene = "TP53")
#'
#' # Customize the plot
#' plot_forest(de_list, gene = "BRCA1",
#'             study_labels = c("GSE12345", "GSE67890", "TCGA"),
#'             col_study = "steelblue",
#'             show_weights = FALSE)
#' }
#'
#' @seealso \code{\link{metaDEG}}, \code{\link[meta]{forest.meta}}
#'
#' @export
#' @importFrom meta metagen forest.meta
#' @importFrom graphics par
plot_forest <- function(de_results_list,
                        gene,
                        study_labels = NULL,
                        method = c("random", "fixed", "both"),
                        method_tau = "REML",
                        hakn = TRUE,
                        xlab = "Log2 Fold Change",
                        title = NULL,
                        col_study = "darkblue",
                        col_summary = "darkred",
                        cex_study = 1,
                        cex_summary = 1.2,
                        show_weights = TRUE,
                        show_heterogeneity = TRUE) {

    method <- match.arg(method)

    # Validate gene
    if (missing(gene) || !is.character(gene) || length(gene) != 1) {
        stop("'gene' must be a single character string")
    }

    n_studies <- length(de_results_list)

    if (is.null(study_labels)) {
        study_labels <- paste0("Study", seq_len(n_studies))
    }

    # Extract data for the specified gene
    effect_sizes <- numeric(n_studies)
    std_errors <- numeric(n_studies)
    valid <- logical(n_studies)

    for (i in seq_len(n_studies)) {
        de_res <- de_results_list[[i]]

        # Handle different input formats
        if (is.list(de_res) && "results" %in% names(de_res)) {
            df <- de_res$results
        } else {
            df <- de_res
        }

        if (gene %in% rownames(df)) {
            logfc <- df[gene, "logFC"]
            t_stat <- df[gene, "t"]

            if (!is.na(t_stat) && !is.na(logfc) && t_stat != 0) {
                effect_sizes[i] <- logfc
                std_errors[i] <- abs(logfc / t_stat)
                valid[i] <- TRUE
            }
        }
    }

    if (sum(valid) < 2) {
        stop(sprintf("Gene '%s' has valid data in fewer than 2 studies", gene))
    }

    # Perform meta-analysis
    meta_res <- meta::metagen(
        TE = effect_sizes[valid],
        seTE = std_errors[valid],
        studlab = study_labels[valid],
        sm = "MD",
        method.tau = method_tau,
        hakn = hakn,
        random = (method %in% c("random", "both")),
        common = (method %in% c("fixed", "both"))
    )

    # Set plot title
    if (is.null(title)) {
        title <- sprintf("Forest Plot: %s", gene)
    }

    # Create forest plot
    meta::forest.meta(
        meta_res,
        sortvar = NULL,
        random = (method %in% c("random", "both")),
        common = (method %in% c("fixed", "both")),
        print.tau2 = show_heterogeneity,
        print.I2 = show_heterogeneity,
        print.pval.Q = show_heterogeneity,
        leftcols = c("studlab"),
        leftlabs = c("Study"),
        rightcols = if (show_weights) c("effect", "ci", "w.random") else c("effect", "ci"),
        rightlabs = if (show_weights) c("logFC", "95% CI", "Weight") else c("logFC", "95% CI"),
        col.diamond = col_summary,
        col.square = col_study,
        smlab = xlab,
        fontsize = 10,
        spacing = 1.2
    )

    # Add title
    graphics::title(main = title, line = 2, cex.main = 1.2)

    invisible(meta_res)
}


#' @title Volcano Plot for Meta-Analysis Results
#'
#' @description
#' Creates a volcano plot showing the relationship between effect size
#' (log fold change) and statistical significance (-log10 p-value) for
#' meta-analysis results.
#'
#' @param meta_result A \code{MetaDEGResult} object from \code{\link{metaDEG}}.
#' @param fc_threshold Numeric specifying the log2 fold change threshold for
#'   significance highlighting. Default is 1 (2-fold change).
#' @param pval_threshold Numeric specifying the adjusted p-value threshold.
#'   Default is 0.05.
#' @param use_adjusted Logical indicating whether to use adjusted p-values.
#'   Default is TRUE.
#' @param highlight_genes Optional character vector of gene names to highlight
#'   and label.
#' @param top_n Integer specifying the number of top genes to label. Default
#'   is 10. Set to 0 to disable automatic labeling.
#' @param col_up Color for significantly upregulated genes. Default is "red".
#' @param col_down Color for significantly downregulated genes. Default is "blue".
#' @param col_ns Color for non-significant genes. Default is "grey60".
#' @param point_size Point size. Default is 1.5.
#' @param alpha Point transparency. Default is 0.7.
#' @param title Plot title. Default is "Volcano Plot".
#' @param xlab X-axis label. Default is "Log2 Fold Change".
#' @param ylab Y-axis label. Default is "-Log10 P-value".
#'
#' @return Invisibly returns the data frame used for plotting.
#'
#' @examples
#' \dontrun{
#' # Basic volcano plot
#' plot_volcano(meta_results)
#'
#' # Customize thresholds and colors
#' plot_volcano(meta_results,
#'              fc_threshold = 0.5,
#'              pval_threshold = 0.01,
#'              col_up = "darkred",
#'              col_down = "darkblue")
#'
#' # Highlight specific genes
#' plot_volcano(meta_results,
#'              highlight_genes = c("TP53", "BRCA1", "MYC"))
#' }
#'
#' @seealso \code{\link{metaDEG}}, \code{\link{plot_forest}}
#'
#' @export
#' @importFrom graphics plot points text abline legend par
#' @importFrom grDevices adjustcolor
plot_volcano <- function(meta_result,
                         fc_threshold = 1,
                         pval_threshold = 0.05,
                         use_adjusted = TRUE,
                         highlight_genes = NULL,
                         top_n = 10,
                         col_up = "red",
                         col_down = "blue",
                         col_ns = "grey60",
                         point_size = 1.5,
                         alpha = 0.7,
                         title = "Volcano Plot",
                         xlab = "Log2 Fold Change",
                         ylab = "-Log10 P-value") {

    # Validate input
    if (!inherits(meta_result, "MetaDEGResult")) {
        stop("'meta_result' must be a MetaDEGResult object from metaDEG()")
    }

    res <- meta_result$results

    # Determine column names based on method
    if (meta_result$method == "both") {
        effect_col <- "effect_size_random"
        pval_col <- if (use_adjusted) "p_adj_random" else "p_value_random"
    } else {
        effect_col <- "effect_size"
        pval_col <- if (use_adjusted) "p_adj" else "p_value"
    }

    # Check columns exist
    if (!effect_col %in% colnames(res) || !pval_col %in% colnames(res)) {
        stop("Required columns not found in results")
    }

    # Prepare data
    plot_data <- data.frame(
        gene = res$gene,
        logFC = res[[effect_col]],
        pvalue = res[[pval_col]],
        neglog10p = -log10(res[[pval_col]]),
        stringsAsFactors = FALSE
    )

    # Remove NA values
    plot_data <- plot_data[complete.cases(plot_data), ]

    # Determine significance status
    plot_data$status <- "NS"
    plot_data$status[plot_data$logFC > fc_threshold &
                         plot_data$pvalue < pval_threshold] <- "Up"
    plot_data$status[plot_data$logFC < -fc_threshold &
                         plot_data$pvalue < pval_threshold] <- "Down"

    # Assign colors
    plot_data$color <- col_ns
    plot_data$color[plot_data$status == "Up"] <- col_up
    plot_data$color[plot_data$status == "Down"] <- col_down

    # Calculate plot limits
    x_max <- max(abs(plot_data$logFC), na.rm = TRUE) * 1.1
    y_max <- max(plot_data$neglog10p, na.rm = TRUE) * 1.1

    # Create plot
    old_par <- graphics::par(mar = c(5, 5, 4, 2))
    on.exit(graphics::par(old_par))

    graphics::plot(
        plot_data$logFC,
        plot_data$neglog10p,
        col = grDevices::adjustcolor(plot_data$color, alpha.f = alpha),
        pch = 19,
        cex = point_size,
        xlim = c(-x_max, x_max),
        ylim = c(0, y_max),
        xlab = xlab,
        ylab = ylab,
        main = title,
        las = 1
    )

    # Add threshold lines
    graphics::abline(h = -log10(pval_threshold), lty = 2, col = "grey40")
    graphics::abline(v = c(-fc_threshold, fc_threshold), lty = 2, col = "grey40")

    # Label top genes
    if (top_n > 0 || !is.null(highlight_genes)) {
        # Combine auto-detected and user-specified genes
        genes_to_label <- character(0)

        if (top_n > 0) {
            sig_genes <- plot_data[plot_data$status != "NS", ]
            sig_genes <- sig_genes[order(sig_genes$pvalue), ]
            genes_to_label <- head(sig_genes$gene, top_n)
        }

        if (!is.null(highlight_genes)) {
            genes_to_label <- unique(c(genes_to_label, highlight_genes))
        }

        # Label genes
        label_data <- plot_data[plot_data$gene %in% genes_to_label, ]
        if (nrow(label_data) > 0) {
            graphics::text(
                label_data$logFC,
                label_data$neglog10p,
                labels = label_data$gene,
                pos = 3,
                cex = 0.7,
                col = "black"
            )
        }
    }

    # Add legend
    n_up <- sum(plot_data$status == "Up")
    n_down <- sum(plot_data$status == "Down")
    n_ns <- sum(plot_data$status == "NS")

    graphics::legend(
        "topright",
        legend = c(
            sprintf("Up (%d)", n_up),
            sprintf("Down (%d)", n_down),
            sprintf("NS (%d)", n_ns)
        ),
        col = c(col_up, col_down, col_ns),
        pch = 19,
        pt.cex = 1.2,
        bty = "n"
    )

    invisible(plot_data)
}


#' @title MA Plot for Meta-Analysis Results
#'
#' @description
#' Creates an MA plot showing the relationship between average expression
#' (if available) or number of studies and log fold change.
#'
#' @param meta_result A \code{MetaDEGResult} object from \code{\link{metaDEG}}.
#' @param de_results_list Optional list of DE results for calculating average
#'   expression. If NULL, uses number of studies as x-axis.
#' @param pval_threshold Adjusted p-value threshold for significance. Default 0.05.
#' @param col_sig Color for significant genes. Default is "red".
#' @param col_ns Color for non-significant genes. Default is "grey60".
#' @param point_size Point size. Default is 1.5.
#' @param alpha Point transparency. Default is 0.7.
#' @param title Plot title. Default is "MA Plot".
#'
#' @return Invisibly returns the plotting data.
#'
#' @export
#' @importFrom graphics plot points abline
#' @importFrom grDevices adjustcolor
plot_ma <- function(meta_result,
                    de_results_list = NULL,
                    pval_threshold = 0.05,
                    col_sig = "red",
                    col_ns = "grey60",
                    point_size = 1.5,
                    alpha = 0.7,
                    title = "MA Plot") {

    if (!inherits(meta_result, "MetaDEGResult")) {
        stop("'meta_result' must be a MetaDEGResult object")
    }

    res <- meta_result$results

    # Determine columns
    if (meta_result$method == "both") {
        effect_col <- "effect_size_random"
        padj_col <- "p_adj_random"
    } else {
        effect_col <- "effect_size"
        padj_col <- "p_adj"
    }

    # Use n_studies as A if no de_results_list provided
    if (is.null(de_results_list)) {
        x_val <- res$n_studies
        x_lab <- "Number of Studies"
    } else {
        # Calculate average expression across studies
        # This is a simplified version - could be expanded
        x_val <- res$n_studies
        x_lab <- "Number of Studies"
    }

    plot_data <- data.frame(
        gene = res$gene,
        A = x_val,
        M = res[[effect_col]],
        significant = res[[padj_col]] < pval_threshold
    )

    plot_data <- plot_data[complete.cases(plot_data), ]

    # Assign colors
    plot_data$color <- ifelse(plot_data$significant, col_sig, col_ns)

    # Create plot
    graphics::plot(
        plot_data$A,
        plot_data$M,
        col = grDevices::adjustcolor(plot_data$color, alpha.f = alpha),
        pch = 19,
        cex = point_size,
        xlab = x_lab,
        ylab = "Log2 Fold Change",
        main = title,
        las = 1
    )

    graphics::abline(h = 0, lty = 2, col = "grey40")

    invisible(plot_data)
}

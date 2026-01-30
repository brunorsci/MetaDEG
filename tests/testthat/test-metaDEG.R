# Tests for metaDEG function

# Helper function to create mock DE results
create_mock_de_results <- function(n_genes = 20, n_studies = 3) {
    set.seed(456)

    gene_names <- paste0("Gene", sprintf("%03d", 1:n_genes))

    # Create mock results for each study
    results_list <- lapply(1:n_studies, function(study_i) {
        # Generate logFC with some correlation across studies
        base_logfc <- rnorm(n_genes, 0, 1)
        logfc <- base_logfc + rnorm(n_genes, 0, 0.3)  # Study-specific noise

        # Generate t-statistics
        se <- runif(n_genes, 0.1, 0.5)
        t_stat <- logfc / se

        # Create results data frame
        results_df <- data.frame(
            logFC = logfc,
            AveExpr = runif(n_genes, 5, 15),
            t = t_stat,
            P.Value = 2 * pt(-abs(t_stat), df = 8),
            adj.P.Val = p.adjust(2 * pt(-abs(t_stat), df = 8), method = "BH"),
            B = rnorm(n_genes),
            SE = se,
            row.names = gene_names
        )

        # Return as diff_expression output format
        list(
            results = results_df,
            comparison = "Case-Control",
            n_genes_tested = n_genes
        )
    })

    return(results_list)
}


test_that("metaDEG returns correct structure", {
    skip_if_not_installed("meta")

    de_results <- create_mock_de_results()

    result <- metaDEG(
        de_results_list = de_results,
        method = "random",
        verbose = FALSE
    )

    # Check class
    expect_s3_class(result, "MetaDEGResult")

    # Check required elements
    expect_true("results" %in% names(result))
    expect_true("n_genes_analyzed" %in% names(result))
    expect_true("n_studies" %in% names(result))
    expect_true("method" %in% names(result))
    expect_true("method_tau" %in% names(result))

    # Check results data frame
    expect_s3_class(result$results, "data.frame")
    expect_true("gene" %in% colnames(result$results))
    expect_true("effect_size" %in% colnames(result$results))
    expect_true("p_value" %in% colnames(result$results))
    expect_true("p_adj" %in% colnames(result$results))
    expect_true("I2" %in% colnames(result$results))
})


test_that("metaDEG validates input correctly", {
    de_results <- create_mock_de_results()

    # Require at least 2 studies
    expect_error(
        metaDEG(list(de_results[[1]]), verbose = FALSE),
        "At least 2 studies"
    )

    # Invalid method
    expect_error(
        metaDEG(de_results, method = "invalid", verbose = FALSE),
        "'arg' should be one of"
    )

    # Non-list input
    expect_error(
        metaDEG("not a list", verbose = FALSE),
        "must be a list"
    )
})


test_that("metaDEG handles different methods", {
    skip_if_not_installed("meta")

    de_results <- create_mock_de_results()

    # Random effects
    result_random <- metaDEG(de_results, method = "random", verbose = FALSE)
    expect_true("effect_size" %in% colnames(result_random$results))

    # Fixed effects
    result_fixed <- metaDEG(de_results, method = "fixed", verbose = FALSE)
    expect_true("effect_size" %in% colnames(result_fixed$results))

    # Both methods
    result_both <- metaDEG(de_results, method = "both", verbose = FALSE)
    expect_true("effect_size_random" %in% colnames(result_both$results))
    expect_true("effect_size_fixed" %in% colnames(result_both$results))
})


test_that("metaDEG study labels work correctly", {
    skip_if_not_installed("meta")

    de_results <- create_mock_de_results(n_studies = 3)
    custom_labels <- c("GSE12345", "GSE67890", "TCGA")

    result <- metaDEG(
        de_results,
        study_labels = custom_labels,
        verbose = FALSE
    )

    expect_equal(result$study_labels, custom_labels)
    expect_equal(length(result$study_labels), 3)
})


test_that("metaDEG min_studies filtering works", {
    skip_if_not_installed("meta")

    # Create results where some genes are missing in some studies
    de_results <- create_mock_de_results(n_genes = 20, n_studies = 3)

    # Remove some genes from study 2 and 3
    de_results[[2]]$results <- de_results[[2]]$results[1:15, ]
    de_results[[3]]$results <- de_results[[3]]$results[1:10, ]

    # With min_studies = 2
    result_min2 <- metaDEG(de_results, min_studies = 2, verbose = FALSE)

    # With min_studies = 3
    result_min3 <- metaDEG(de_results, min_studies = 3, verbose = FALSE)

    # More genes should be included with lower min_studies
    expect_gte(result_min2$n_genes_analyzed, result_min3$n_genes_analyzed)
})


test_that("metaDEG p-value adjustment works", {
    skip_if_not_installed("meta")

    de_results <- create_mock_de_results()

    # BH adjustment
    result_bh <- metaDEG(de_results, adjust_method = "BH", verbose = FALSE)
    expect_true("p_adj" %in% colnames(result_bh$results))

    # All adjusted p-values should be >= raw p-values
    expect_true(all(result_bh$results$p_adj >= result_bh$results$p_value, na.rm = TRUE))

    # No adjustment
    result_none <- metaDEG(de_results, adjust_method = "none", verbose = FALSE)
    expect_false("p_adj" %in% colnames(result_none$results))
})


test_that("metaDEG heterogeneity metrics are calculated", {
    skip_if_not_installed("meta")

    de_results <- create_mock_de_results()

    result <- metaDEG(de_results, verbose = FALSE)

    # Check heterogeneity columns
    expect_true("I2" %in% colnames(result$results))
    expect_true("tau2" %in% colnames(result$results))
    expect_true("Q" %in% colnames(result$results))
    expect_true("Q_pvalue" %in% colnames(result$results))

    # I2 should be between 0 and 100
    expect_true(all(result$results$I2 >= 0, na.rm = TRUE))
    expect_true(all(result$results$I2 <= 100, na.rm = TRUE))

    # tau2 should be non-negative
    expect_true(all(result$results$tau2 >= 0, na.rm = TRUE))
})


test_that("print.MetaDEGResult works", {
    skip_if_not_installed("meta")

    de_results <- create_mock_de_results()
    result <- metaDEG(de_results, verbose = FALSE)

    # Should print without error
    expect_output(print(result), "MetaDEG Meta-Analysis Results")
})


test_that("summary.MetaDEGResult works", {
    skip_if_not_installed("meta")

    de_results <- create_mock_de_results()
    result <- metaDEG(de_results, verbose = FALSE)

    summary_result <- summary(result)

    expect_s3_class(summary_result, "summary.MetaDEGResult")
    expect_true("n_studies" %in% names(summary_result))
    expect_true("n_genes_analyzed" %in% names(summary_result))
    expect_true("n_significant_005" %in% names(summary_result))
})

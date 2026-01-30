# Tests for diff_expression function

# Helper function to create test data
create_test_data <- function(n_samples = 10, n_genes = 50) {
    set.seed(123)

    gene_names <- paste0("Gene", sprintf("%03d", 1:n_genes))
    sample_names <- paste0("S", 1:n_samples)

    # Generate counts
    counts <- matrix(
        rnbinom(n_genes * n_samples, mu = 100, size = 10),
        nrow = n_samples,
        ncol = n_genes
    )
    colnames(counts) <- gene_names

    counts_df <- data.frame(
        sample = sample_names,
        counts,
        check.names = FALSE
    )

    # Generate metadata
    metadata <- data.frame(
        sample = sample_names,
        condition = rep(c("Case", "Control"), each = n_samples / 2),
        stringsAsFactors = FALSE
    )

    list(counts = counts_df, metadata = metadata)
}


test_that("diff_expression returns correct structure", {
    skip_if_not_installed("limma")
    skip_if_not_installed("edgeR")

    test_data <- create_test_data()

    result <- diff_expression(
        counts = test_data$counts,
        metadata = test_data$metadata,
        sample_col = "sample",
        condition_col = "condition",
        condition1 = "Control",
        condition2 = "Case",
        filter_genes = FALSE
    )

    # Check return type
    expect_type(result, "list")

    # Check required elements
    expect_true("results" %in% names(result))
    expect_true("comparison" %in% names(result))
    expect_true("n_genes_tested" %in% names(result))
    expect_true("n_samples" %in% names(result))
    expect_true("normalization_factors" %in% names(result))
    expect_true("voom_object" %in% names(result))
    expect_true("fit" %in% names(result))

    # Check results data frame
    expect_s3_class(result$results, "data.frame")
    expect_true("logFC" %in% colnames(result$results))
    expect_true("t" %in% colnames(result$results))
    expect_true("P.Value" %in% colnames(result$results))
    expect_true("adj.P.Val" %in% colnames(result$results))
    expect_true("SE" %in% colnames(result$results))
})


test_that("diff_expression validates input correctly", {
    test_data <- create_test_data()

    # Missing counts
    expect_error(
        diff_expression(
            metadata = test_data$metadata,
            condition1 = "Control",
            condition2 = "Case"
        ),
        "counts.*required"
    )

    # Missing metadata
    expect_error(
        diff_expression(
            counts = test_data$counts,
            condition1 = "Control",
            condition2 = "Case"
        ),
        "metadata.*required"
    )

    # Invalid condition
    expect_error(
        diff_expression(
            counts = test_data$counts,
            metadata = test_data$metadata,
            condition1 = "InvalidCondition",
            condition2 = "Case"
        ),
        "not found"
    )

    # Same condition1 and condition2
    expect_error(
        diff_expression(
            counts = test_data$counts,
            metadata = test_data$metadata,
            condition1 = "Case",
            condition2 = "Case"
        ),
        "must be different"
    )
})


test_that("diff_expression handles gene filtering", {
    skip_if_not_installed("limma")
    skip_if_not_installed("edgeR")

    test_data <- create_test_data()

    # Without filtering
    result_no_filter <- diff_expression(
        counts = test_data$counts,
        metadata = test_data$metadata,
        sample_col = "sample",
        condition_col = "condition",
        condition1 = "Control",
        condition2 = "Case",
        filter_genes = FALSE
    )

    # With filtering
    result_filter <- diff_expression(
        counts = test_data$counts,
        metadata = test_data$metadata,
        sample_col = "sample",
        condition_col = "condition",
        condition1 = "Control",
        condition2 = "Case",
        filter_genes = TRUE,
        min_count = 10
    )

    # Filtered results should have same or fewer genes
    expect_lte(result_filter$n_genes_tested, result_no_filter$n_genes_tested)
    expect_gte(result_filter$n_genes_filtered, 0)
})


test_that("diff_expression calculates SE correctly", {
    skip_if_not_installed("limma")
    skip_if_not_installed("edgeR")

    test_data <- create_test_data()

    result <- diff_expression(
        counts = test_data$counts,
        metadata = test_data$metadata,
        sample_col = "sample",
        condition_col = "condition",
        condition1 = "Control",
        condition2 = "Case",
        filter_genes = FALSE
    )

    # SE should equal logFC / t (approximately, accounting for numerical precision)
    calculated_se <- result$results$logFC / result$results$t

    # Remove NA and Inf values for comparison
    valid_idx <- !is.na(calculated_se) & !is.infinite(calculated_se) &
                 !is.na(result$results$SE)

    expect_equal(
        abs(result$results$SE[valid_idx]),
        abs(calculated_se[valid_idx]),
        tolerance = 1e-10
    )
})


test_that("diff_expression comparison direction is correct", {
    skip_if_not_installed("limma")
    skip_if_not_installed("edgeR")

    test_data <- create_test_data()

    result <- diff_expression(
        counts = test_data$counts,
        metadata = test_data$metadata,
        sample_col = "sample",
        condition_col = "condition",
        condition1 = "Control",
        condition2 = "Case",
        filter_genes = FALSE
    )

    # Comparison should be "Case-Control"
    expect_equal(result$comparison, "Case-Control")
})

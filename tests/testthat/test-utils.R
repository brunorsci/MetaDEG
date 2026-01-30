# Tests for utility functions

# Helper to create mock MetaDEGResult
create_mock_metadeg_result <- function(n_genes = 50) {
    set.seed(789)

    results_df <- data.frame(
        gene = paste0("Gene", sprintf("%03d", 1:n_genes)),
        n_studies = sample(2:5, n_genes, replace = TRUE),
        effect_size = rnorm(n_genes, 0, 1),
        se = runif(n_genes, 0.1, 0.5),
        ci_lower = NA,
        ci_upper = NA,
        z = NA,
        p_value = runif(n_genes, 0, 1),
        p_adj = NA,
        I2 = runif(n_genes, 0, 100),
        tau2 = runif(n_genes, 0, 0.5),
        Q = rchisq(n_genes, df = 3),
        Q_pvalue = runif(n_genes, 0, 1),
        stringsAsFactors = FALSE
    )

    # Calculate derived values
    results_df$ci_lower <- results_df$effect_size - 1.96 * results_df$se
    results_df$ci_upper <- results_df$effect_size + 1.96 * results_df$se
    results_df$z <- results_df$effect_size / results_df$se
    results_df$p_adj <- p.adjust(results_df$p_value, method = "BH")

    rownames(results_df) <- results_df$gene

    result <- list(
        results = results_df,
        n_genes_analyzed = n_genes,
        n_genes_excluded = 5,
        n_studies = 3,
        study_labels = c("Study1", "Study2", "Study3"),
        method = "random",
        method_tau = "REML",
        hakn = TRUE,
        genes_per_study = c(Study1 = 50, Study2 = 48, Study3 = 50)
    )

    class(result) <- c("MetaDEGResult", "list")
    return(result)
}


test_that("filter_meta_results works with p-value threshold", {
    mock_result <- create_mock_metadeg_result()

    filtered <- filter_meta_results(mock_result, pval_threshold = 0.05)

    # All remaining genes should have p_adj < 0.05
    expect_true(all(filtered$results$p_adj < 0.05))
})


test_that("filter_meta_results works with fold change threshold", {
    mock_result <- create_mock_metadeg_result()

    filtered <- filter_meta_results(
        mock_result,
        pval_threshold = 1,  # Don't filter by p-value
        fc_threshold = 0.5
    )

    # All remaining genes should have |effect_size| >= 0.5
    expect_true(all(abs(filtered$results$effect_size) >= 0.5))
})


test_that("filter_meta_results works with direction filter", {
    mock_result <- create_mock_metadeg_result()

    # Filter upregulated
    filtered_up <- filter_meta_results(
        mock_result,
        pval_threshold = 1,
        direction = "up"
    )
    expect_true(all(filtered_up$results$effect_size > 0))

    # Filter downregulated
    filtered_down <- filter_meta_results(
        mock_result,
        pval_threshold = 1,
        direction = "down"
    )
    expect_true(all(filtered_down$results$effect_size < 0))
})


test_that("filter_meta_results works with heterogeneity filter", {
    mock_result <- create_mock_metadeg_result()

    filtered <- filter_meta_results(
        mock_result,
        pval_threshold = 1,
        max_I2 = 50
    )

    # All remaining genes should have I2 <= 50
    expect_true(all(filtered$results$I2 <= 50))
})


test_that("filter_meta_results validates input", {
    expect_error(
        filter_meta_results("not a MetaDEGResult"),
        "MetaDEGResult"
    )
})


test_that("get_top_genes returns correct number of genes", {
    mock_result <- create_mock_metadeg_result(n_genes = 100)

    top10 <- get_top_genes(mock_result, n = 10)
    expect_equal(nrow(top10), 10)

    top20 <- get_top_genes(mock_result, n = 20)
    expect_equal(nrow(top20), 20)
})


test_that("get_top_genes sorts correctly", {
    mock_result <- create_mock_metadeg_result()

    # By p-value (ascending)
    top_pval <- get_top_genes(mock_result, n = 10, by = "pvalue")
    expect_true(all(diff(top_pval$p_adj) >= 0))

    # By effect size (descending by absolute value)
    top_effect <- get_top_genes(mock_result, n = 10, by = "effect_size")
    abs_effects <- abs(top_effect$effect_size)
    expect_true(all(diff(abs_effects) <= 0))
})


test_that("heterogeneity_summary calculates correctly", {
    mock_result <- create_mock_metadeg_result()

    het_summary <- heterogeneity_summary(mock_result)

    expect_s3_class(het_summary, "HeterogeneitySummary")

    # Check all expected elements
    expect_true("I2_summary" %in% names(het_summary))
    expect_true("tau2_summary" %in% names(het_summary))
    expect_true("n_low_heterogeneity" %in% names(het_summary))
    expect_true("n_moderate_heterogeneity" %in% names(het_summary))
    expect_true("n_high_heterogeneity" %in% names(het_summary))

    # Check counts add up
    total <- het_summary$n_low_heterogeneity +
             het_summary$n_moderate_heterogeneity +
             het_summary$n_high_heterogeneity
    expect_equal(total, mock_result$n_genes_analyzed)
})


test_that("export_results works with different formats", {
    mock_result <- create_mock_metadeg_result()

    # Test CSV export
    csv_file <- tempfile(fileext = ".csv")
    export_results(mock_result, csv_file)
    expect_true(file.exists(csv_file))

    csv_data <- read.csv(csv_file)
    expect_equal(nrow(csv_data), mock_result$n_genes_analyzed)

    # Test TSV export
    tsv_file <- tempfile(fileext = ".tsv")
    export_results(mock_result, tsv_file)
    expect_true(file.exists(tsv_file))

    # Test RDS export
    rds_file <- tempfile(fileext = ".rds")
    export_results(mock_result, rds_file)
    expect_true(file.exists(rds_file))

    loaded_result <- readRDS(rds_file)
    expect_s3_class(loaded_result, "MetaDEGResult")

    # Clean up
    unlink(c(csv_file, tsv_file, rds_file))
})


test_that("combine_meta_results works", {
    mock1 <- create_mock_metadeg_result(n_genes = 30)
    mock2 <- create_mock_metadeg_result(n_genes = 30)

    combined <- combine_meta_results(mock1, mock2, names = c("Analysis1", "Analysis2"))

    expect_s3_class(combined, "data.frame")
    expect_true("gene" %in% colnames(combined))
    expect_true("Analysis1_logFC" %in% colnames(combined))
    expect_true("Analysis2_logFC" %in% colnames(combined))
})


test_that("combine_meta_results validates input", {
    mock_result <- create_mock_metadeg_result()

    # Need at least 2 results
    expect_error(
        combine_meta_results(mock_result),
        "At least 2"
    )
})


test_that("check_dependencies returns correct structure", {
    deps <- check_dependencies()

    expect_s3_class(deps, "data.frame")
    expect_true("package" %in% colnames(deps))
    expect_true("type" %in% colnames(deps))
    expect_true("installed" %in% colnames(deps))
    expect_true("version" %in% colnames(deps))

    # Should include required packages
    expect_true("limma" %in% deps$package)
    expect_true("edgeR" %in% deps$package)
    expect_true("meta" %in% deps$package)
})

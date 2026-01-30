## Script to generate example datasets for MetaDEG package
## This script creates simulated RNA-seq count data from three studies
## with known differentially expressed genes for package testing and examples

set.seed(42)

## =============================================================================
## Generate synthetic count data for three studies
## =============================================================================

# Define parameters
n_genes <- 100
n_samples_per_group <- 5
n_studies <- 3

# Gene names
gene_names <- paste0("Gene", sprintf("%03d", 1:n_genes))

# Define true differentially expressed genes
# 10 truly upregulated, 10 truly downregulated, 80 null
n_de_up <- 10
n_de_down <- 10

de_up_genes <- gene_names[1:n_de_up]
de_down_genes <- gene_names[(n_de_up + 1):(n_de_up + n_de_down)]
null_genes <- gene_names[(n_de_up + n_de_down + 1):n_genes]

# Base expression levels (varying by gene)
base_expr <- rep(c(50, 100, 200, 500, 1000), each = 20)

# Function to generate count data for one study
generate_study_data <- function(study_id, n_samples_per_group, gene_names,
                                 base_expr, de_up_genes, de_down_genes,
                                 effect_size_up = 2, effect_size_down = 0.5) {

    n_genes <- length(gene_names)
    n_samples <- n_samples_per_group * 2

    # Sample IDs
    sample_ids <- paste0("Study", study_id, "_S", 1:n_samples)

    # Generate base counts using negative binomial
    counts <- matrix(
        rnbinom(n_genes * n_samples, mu = base_expr, size = 10),
        nrow = n_samples,
        ncol = n_genes,
        byrow = TRUE
    )
    colnames(counts) <- gene_names
    rownames(counts) <- sample_ids

    # Apply differential expression to case samples (first n_samples_per_group)
    case_idx <- 1:n_samples_per_group

    # Upregulated genes - increase counts in cases
    for (gene in de_up_genes) {
        gene_idx <- which(gene_names == gene)
        # Add study-specific noise to effect size
        study_effect <- effect_size_up * runif(1, 0.8, 1.2)
        counts[case_idx, gene_idx] <- counts[case_idx, gene_idx] * study_effect
    }

    # Downregulated genes - decrease counts in cases
    for (gene in de_down_genes) {
        gene_idx <- which(gene_names == gene)
        study_effect <- effect_size_down * runif(1, 0.8, 1.2)
        counts[case_idx, gene_idx] <- counts[case_idx, gene_idx] * study_effect
    }

    # Round counts to integers
    counts <- round(counts)

    # Create count data frame with sample column
    counts_df <- data.frame(
        sample = sample_ids,
        counts,
        check.names = FALSE
    )

    # Create metadata
    metadata <- data.frame(
        sample = sample_ids,
        condition = rep(c("Case", "Control"), each = n_samples_per_group),
        study = paste0("Study", study_id),
        stringsAsFactors = FALSE
    )

    return(list(
        counts = counts_df,
        metadata = metadata
    ))
}

# Generate data for three studies
study1 <- generate_study_data(1, n_samples_per_group, gene_names, base_expr,
                               de_up_genes, de_down_genes)
study2 <- generate_study_data(2, n_samples_per_group, gene_names, base_expr,
                               de_up_genes, de_down_genes)
study3 <- generate_study_data(3, n_samples_per_group, gene_names, base_expr,
                               de_up_genes, de_down_genes)

## =============================================================================
## Create package data objects
## =============================================================================

# Individual study datasets
example_counts_study1 <- study1$counts
example_metadata_study1 <- study1$metadata

example_counts_study2 <- study2$counts
example_metadata_study2 <- study2$metadata

example_counts_study3 <- study3$counts
example_metadata_study3 <- study3$metadata

# Combined list for convenience
example_studies <- list(
    study1 = list(counts = example_counts_study1, metadata = example_metadata_study1),
    study2 = list(counts = example_counts_study2, metadata = example_metadata_study2),
    study3 = list(counts = example_counts_study3, metadata = example_metadata_study3)
)

# Ground truth for testing
example_ground_truth <- data.frame(
    gene = gene_names,
    true_status = c(
        rep("upregulated", n_de_up),
        rep("downregulated", n_de_down),
        rep("null", n_genes - n_de_up - n_de_down)
    ),
    stringsAsFactors = FALSE
)

## =============================================================================
## Save datasets
## =============================================================================

# Save to data directory
usethis::use_data(
    example_counts_study1,
    example_metadata_study1,
    example_counts_study2,
    example_metadata_study2,
    example_counts_study3,
    example_metadata_study3,
    example_studies,
    example_ground_truth,
    overwrite = TRUE
)

message("Example datasets created successfully!")

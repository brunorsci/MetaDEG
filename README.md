# MetaDEG

<!-- badges: start -->
[![R-CMD-check](https://github.com/brunorsci/MetaDEG/workflows/R-CMD-check/badge.svg)](https://github.com/brunorsci/MetaDEG/actions)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-release-brightgreen.svg)](https://bioconductor.org/packages/MetaDEG)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](https://www.gnu.org/licenses/gpl-3.0)
<!-- badges: end -->

## Meta-Analysis of RNA-Seq Differential Expression Studies

**MetaDEG** provides a complete workflow for performing meta-analysis of RNA-seq differential expression studies. The package combines robust individual study analysis using the limma-voom pipeline with proper inverse-variance weighted meta-analysis methods.

## Features

- **Individual Study Analysis**: TMM normalization, voom transformation, and empirical Bayes moderation using limma
- **Gene-Level Meta-Analysis**: Random and fixed effects models with multiple tau² estimation methods
- **Heterogeneity Assessment**: I², tau², Cochran's Q, and prediction intervals
- **Conservative Inference**: Hartung-Knapp adjustment for small number of studies
- **Visualizations**: Forest plots, volcano plots, and MA plots
- **Flexible Filtering**: By significance, effect size, direction, and heterogeneity

## Installation

### From Bioconductor (recommended)

```r
if (!require("BiocManager", quietly = TRUE))
    install.packages("BiocManager")

BiocManager::install("MetaDEG")
```

### From GitHub (development version)

```r
if (!require("devtools", quietly = TRUE))
    install.packages("devtools")

devtools::install_github("brunorsci/MetaDEG")
```

## Quick Start

```r
library(MetaDEG)

# Load example data
data(example_studies)

# Step 1: Run differential expression for each study
de_results <- lapply(example_studies, function(study) {
    diff_expression(
        counts = study$counts,
        metadata = study$metadata,
        sample_col = "sample",
        condition_col = "condition",
        condition1 = "Control",
        condition2 = "Case"
    )
})

# Step 2: Perform meta-analysis
meta_results <- metaDEG(
    de_results_list = de_results,
    study_labels = c("Study1", "Study2", "Study3"),
    method = "random"
)

# Step 3: View results
print(meta_results)

# Get significant genes
sig_genes <- filter_meta_results(meta_results, pval_threshold = 0.05, fc_threshold = 1)

# Create visualizations
plot_volcano(meta_results)
plot_forest(de_results, gene = "Gene001")
```

## Workflow Overview

```
Study 1              Study 2              Study 3
(counts + metadata)  (counts + metadata)  (counts + metadata)
        │                   │                   │
        ▼                   ▼                   ▼
   diff_expression()   diff_expression()   diff_expression()
        │                   │                   │
        └───────────────────┼───────────────────┘
                            │
                            ▼
                        metaDEG()
                            │
                            ▼
                  Meta-Analysis Results
              (combined effect sizes, p-values,
               heterogeneity statistics)
```

## Statistical Methods

### Individual Study Analysis
- **TMM Normalization**: Accounts for library size and RNA composition differences
- **Voom Transformation**: Converts counts to log-CPM with precision weights
- **Empirical Bayes Moderation**: Shrinks gene-wise variances for improved inference
- **Gene Filtering**: Removes lowly expressed genes using `filterByExpr()`

### Meta-Analysis
- **Effect Size**: Log2 fold change from each study
- **Standard Error**: Correctly derived from moderated t-statistics (SE = logFC/t)
- **Random Effects Model**: Accounts for between-study heterogeneity
- **Tau² Estimation**: REML (default), DerSimonian-Laird, Paule-Mandel, and others
- **Hartung-Knapp Adjustment**: More conservative CIs for few studies

## Key Functions

| Function | Description |
|----------|-------------|
| `diff_expression()` | Differential expression analysis for individual studies |
| `metaDEG()` | Gene-level meta-analysis combining multiple studies |
| `plot_forest()` | Forest plot for a specific gene |
| `plot_volcano()` | Volcano plot of meta-analysis results |
| `filter_meta_results()` | Filter results by various criteria |
| `get_top_genes()` | Extract top significant genes |
| `heterogeneity_summary()` | Summarize heterogeneity statistics |
| `export_results()` | Export results to CSV/TSV/RDS |

## Documentation

For detailed documentation and tutorials, see the package vignette:

```r
vignette("MetaDEG-intro", package = "MetaDEG")
```

## Citation

If you use MetaDEG in your research, please cite:

```
Assuncao, B.R. (2024). MetaDEG: Meta-Analysis of RNA-Seq Differential
Expression Studies. R package version 1.0.0.
https://github.com/brunorsci/MetaDEG
```

Please also cite the underlying methods:

- **limma-voom**: Law CW, et al. (2014). Genome Biology, 15:R29.
- **meta**: Balduzzi S, et al. (2019). Evidence-Based Mental Health, 22:153-160.

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request or open an Issue.

## License
GPL-3

## Author

Bruno Rodrigo Assuncao - [brunorodrigoassuncao@gmail.com](mailto:brunorodrigoassuncao@gmail.com)

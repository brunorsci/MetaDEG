# MetaDEG 1.0.0

## Major Changes

This is the first stable release of MetaDEG, a package for meta-analysis of
RNA-seq differential expression studies.

### New Features

* `diff_expression()`: Performs differential expression analysis using the
  limma-voom pipeline with:
  - TMM normalization
  - Automatic gene filtering using edgeR's `filterByExpr()`
  - Proper extraction of standard errors from moderated statistics
  - Comprehensive output including voom object and fitted model

* `metaDEG()`: Performs gene-level meta-analysis with:
  - Random and fixed effects models
  - Multiple tau-squared estimation methods (REML, DL, PM, ML, HS, SJ, HE, EB)
  - Hartung-Knapp adjustment for small number of studies
  - Comprehensive heterogeneity diagnostics (I², tau², Cochran's Q)
  - Prediction intervals

* Visualization functions:
  - `plot_forest()`: Forest plots for individual genes

  - `plot_volcano()`: Volcano plots for meta-analysis results
  - `plot_ma()`: MA plots

* Utility functions:
  - `filter_meta_results()`: Filter results by significance, effect size, and heterogeneity
  - `get_top_genes()`: Extract top significant genes
  - `export_results()`: Export to CSV, TSV, or RDS
  - `heterogeneity_summary()`: Summarize heterogeneity across genes
  - `combine_meta_results()`: Combine multiple meta-analyses
  - `check_dependencies()`: Verify package dependencies

### Methodological Improvements

* Correct calculation of standard errors from limma's moderated t-statistics
  (SE = logFC / t)
* Proper use of inverse-variance weighted meta-analysis
* Use of "MD" (mean difference) as the summary measure for logFC, not "SMD"
* REML as default tau-squared estimation method (less biased than DL for small
  number of studies)

### Documentation

* Comprehensive vignette with complete workflow examples
* Detailed function documentation with references
* Example datasets for testing and demonstration

## Bug Fixes

* Fixed incorrect variance calculation in meta-analysis (was using t² instead
  of SE²)
* Fixed standard error extraction from limma fit object (was using sigma
  instead of stdev.unscaled * sqrt(s2.post))
* Fixed inconsistency in data structures between `diff_expression()` and
  `metaDEG()`

---

# MetaDEG 0.0.0.1000 (Development)

* Initial development version
* Basic implementation of differential expression and meta-analysis functions

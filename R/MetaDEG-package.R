#' @title MetaDEG: Meta-Analysis of RNA-Seq Differential Expression Studies
#'
#' @description
#' MetaDEG provides a complete workflow for performing meta-analysis of RNA-seq
#' differential expression studies. The package implements individual study
#' analysis using the limma-voom pipeline and gene-level meta-analysis using
#' inverse-variance weighted random or fixed effects models.
#'
#' @details
#' The package provides two main analysis functions:
#'
#' \describe{
#'   \item{\code{\link{diff_expression}}}{Performs differential expression
#'     analysis on individual RNA-seq studies using TMM normalization and
#'     the limma-voom pipeline.}
#'   \item{\code{\link{metaDEG}}}{Combines differential expression results
#'     from multiple studies using meta-analysis with proper handling of
#'     heterogeneity.}
#' }
#'
#' Visualization functions include:
#' \describe{
#'   \item{\code{\link{plot_forest}}}{Creates forest plots for individual genes}
#'   \item{\code{\link{plot_volcano}}}{Creates volcano plots of meta-analysis results}
#'   \item{\code{\link{plot_ma}}}{Creates MA plots}
#' }
#'
#' Utility functions include:
#' \describe{
#'   \item{\code{\link{filter_meta_results}}}{Filters results by various criteria}
#'   \item{\code{\link{get_top_genes}}}{Returns top significant genes}
#'   \item{\code{\link{export_results}}}{Exports results to files}
#'   \item{\code{\link{heterogeneity_summary}}}{Summarizes heterogeneity metrics}
#' }
#'
#' @section Statistical Methods:
#' \strong{Individual Study Analysis:}
#' \itemize{
#'   \item TMM normalization (edgeR)
#'   \item Voom transformation with precision weights
#'   \item Linear modeling with empirical Bayes moderation (limma)
#'   \item Gene filtering using filterByExpr
#' }
#'
#' \strong{Meta-Analysis:}
#' \itemize{
#'   \item Random effects model (default) or fixed effects
#'   \item Multiple tau-squared estimation methods (REML, DL, etc.)
#'   \item Hartung-Knapp adjustment for small number of studies
#'   \item I-squared, tau-squared, and Cochran's Q heterogeneity statistics
#' }
#'
#' @section Bioconductor Installation:
#' \preformatted{
#' if (!require("BiocManager", quietly = TRUE))
#'     install.packages("BiocManager")
#' BiocManager::install("MetaDEG")
#' }
#'
#' @author Bruno Rodrigo Assuncao \email{brunorodrigoassuncao@@gmail.com}
#'
#' @references
#' Law CW, Chen Y, Shi W, Smyth GK (2014). voom: precision weights unlock
#' linear model analysis tools for RNA-seq read counts. \emph{Genome Biology},
#' 15:R29.
#'
#' Borenstein M, Hedges LV, Higgins JPT, Rothstein HR (2009). \emph{Introduction
#' to Meta-Analysis}. John Wiley & Sons.
#'
#' @seealso
#' Useful links:
#' \itemize{
#'   \item \url{https://github.com/brunorsci/MetaDEG}
#'   \item Report bugs at \url{https://github.com/brunorsci/MetaDEG/issues}
#' }
#'
#' @docType package
#' @name MetaDEG-package
#' @aliases MetaDEG
#'
#' @importFrom stats p.adjust model.matrix setNames median
#' @importFrom methods is
#' @importFrom utils head packageVersion
#' @importFrom graphics par plot points text abline legend title
#' @importFrom grDevices adjustcolor
#'
"_PACKAGE"

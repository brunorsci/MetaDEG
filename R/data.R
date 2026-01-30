#' @title Example RNA-Seq Count Data from Study 1
#'
#' @description
#' Simulated RNA-seq count data from the first of three example studies.
#' Contains expression counts for 100 genes across 10 samples (5 cases, 5 controls).
#' The data includes 10 truly upregulated genes, 10 truly downregulated genes,
#' and 80 null genes for testing purposes.
#'
#' @format A data frame with 10 rows (samples) and 101 columns:
#' \describe{
#'   \item{sample}{Sample identifier (character)}
#'   \item{Gene001-Gene100}{Gene expression counts (integer)}
#' }
#'
#' @details
#' This dataset was generated using negative binomial distributions with
#' varying base expression levels. Differential expression was simulated
#' by applying multiplicative factors to case samples for selected genes:
#' \itemize{
#'   \item Genes 1-10 (Gene001-Gene010): Upregulated in cases (~2-fold)
#'   \item Genes 11-20 (Gene011-Gene020): Downregulated in cases (~0.5-fold)
#'   \item Genes 21-100 (Gene021-Gene100): No differential expression
#' }
#'
#' @source Simulated data for package demonstration
#'
#' @examples
#' data(example_counts_study1)
#' head(example_counts_study1)
#'
#' @seealso
#' \code{\link{example_metadata_study1}},
#' \code{\link{example_studies}},
#' \code{\link{example_ground_truth}}
#'
"example_counts_study1"


#' @title Example Metadata from Study 1
#'
#' @description
#' Sample metadata for the first example study, containing sample identifiers
#' and experimental conditions.
#'
#' @format A data frame with 10 rows and 3 columns:
#' \describe{
#'   \item{sample}{Sample identifier matching count data (character)}
#'   \item{condition}{Experimental condition: "Case" or "Control" (character)}
#'   \item{study}{Study identifier: "Study1" (character)}
#' }
#'
#' @source Simulated data for package demonstration
#'
#' @examples
#' data(example_metadata_study1)
#' table(example_metadata_study1$condition)
#'
#' @seealso \code{\link{example_counts_study1}}
#'
"example_metadata_study1"


#' @title Example RNA-Seq Count Data from Study 2
#'
#' @description
#' Simulated RNA-seq count data from the second example study.
#' Same structure as Study 1 with independent sampling.
#'
#' @format A data frame with 10 rows (samples) and 101 columns.
#'   See \code{\link{example_counts_study1}} for column descriptions.
#'
#' @source Simulated data for package demonstration
#'
#' @seealso \code{\link{example_counts_study1}}, \code{\link{example_metadata_study2}}
#'
"example_counts_study2"


#' @title Example Metadata from Study 2
#'
#' @description
#' Sample metadata for the second example study.
#'
#' @format A data frame with 10 rows and 3 columns.
#'   See \code{\link{example_metadata_study1}} for column descriptions.
#'
#' @source Simulated data for package demonstration
#'
#' @seealso \code{\link{example_counts_study2}}
#'
"example_metadata_study2"


#' @title Example RNA-Seq Count Data from Study 3
#'
#' @description
#' Simulated RNA-seq count data from the third example study.
#' Same structure as Study 1 with independent sampling.
#'
#' @format A data frame with 10 rows (samples) and 101 columns.
#'   See \code{\link{example_counts_study1}} for column descriptions.
#'
#' @source Simulated data for package demonstration
#'
#' @seealso \code{\link{example_counts_study1}}, \code{\link{example_metadata_study3}}
#'
"example_counts_study3"


#' @title Example Metadata from Study 3
#'
#' @description
#' Sample metadata for the third example study.
#'
#' @format A data frame with 10 rows and 3 columns.
#'   See \code{\link{example_metadata_study1}} for column descriptions.
#'
#' @source Simulated data for package demonstration
#'
#' @seealso \code{\link{example_counts_study3}}
#'
"example_metadata_study3"


#' @title Combined Example Studies
#'
#' @description
#' A convenience list containing all three example studies with their
#' count data and metadata.
#'
#' @format A named list with 3 elements (study1, study2, study3), each containing:
#' \describe{
#'   \item{counts}{Data frame of gene expression counts}
#'   \item{metadata}{Data frame of sample metadata}
#' }
#'
#' @source Simulated data for package demonstration
#'
#' @examples
#' data(example_studies)
#' names(example_studies)
#' lapply(example_studies, function(x) dim(x$counts))
#'
#' @seealso \code{\link{example_counts_study1}}, \code{\link{diff_expression}}
#'
"example_studies"


#' @title Ground Truth for Example Data
#'
#' @description
#' Contains the true differential expression status of each gene in the
#' example datasets. Useful for validating analysis results and calculating
#' performance metrics.
#'
#' @format A data frame with 100 rows and 2 columns:
#' \describe{
#'   \item{gene}{Gene identifier (character)}
#'   \item{true_status}{True DE status: "upregulated", "downregulated", or "null" (character)}
#' }
#'
#' @details
#' The ground truth can be used to assess the sensitivity and specificity
#' of the meta-analysis pipeline by comparing detected significant genes
#' against this reference.
#'
#' @source Simulated data for package demonstration
#'
#' @examples
#' data(example_ground_truth)
#' table(example_ground_truth$true_status)
#'
#' @seealso \code{\link{example_studies}}
#'
"example_ground_truth"
